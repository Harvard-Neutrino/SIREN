"""Figures of plane sections through a GDML file or a SIREN ``DetectorModel``.

::

    from siren.visualization.figures import Geometry, save

    geometry = Geometry("detector.gdml", presets="views.json")
    view = geometry.plan(z=0, up="y", window=(-10, 30, -20, 12))
    fig, ax = view.figure("Beam plane")
    view.label("Target", (0, 0, 0), (-3, 5, 0))
    save(fig, "beam_plane")    # beam_plane.png and beam_plane.pdf

The cuts, materials and presets are those of :func:`siren.visualization.view`,
so a figure shows the section that the viewer shows. Lengths are meters in the
geometry frame. A point is (x, y, z) in that frame, projected on the plane, or
(right, up) in the plane's own axes, measured from its origin.

Needs the ``visualization-3d`` extras; this module is not imported with siren.
From a shell: ``python -m siren.visualization.figures detector.gdml --plan 0``.
"""
import argparse
from pathlib import Path
import re
import tempfile
import warnings

import numpy as np

from ._common import _GDML_MM_PER_M, _LOW_DENSITY, _MESH_SLICES
from ._display import Display
from ._gdml import to_gdml
from ._presets import (assign_layers, assign_volumes, clean_name, load_presets, material_row,
                       normalize_section, rgb)
from ._scene import prepare_scene, read_mesh
from ._section import SceneSections

INK, SOFT, EDGE, ACCENT = "#1c2a33", "#55646f", "#22303a", "#c81e3a"
STYLE = {"font.size": 10, "axes.linewidth": .6, "xtick.major.width": .6, "ytick.major.width": .6,
         "axes.edgecolor": "#5a6670", "xtick.color": "#5a6670", "ytick.color": "#5a6670",
         "axes.labelcolor": "#333d45"}
# Colors for materials without one: the first pattern found in the name, whatever its case.
FAMILIES = (("borated.?poly", "#5f9e3e"), ("magnetite", "#a08a78"), ("concrete|cement|shotcrete", "#cfccc4"),
            ("rock|dirt|soil|earth|tuff|sand|dolomite|gravel|clay", "#e6d9b4"), ("foam|insulation", "#f2e45c"),
            ("poly|plastic|ptfe|teflon|acrylic|scint|epoxy|fr4|g10|mylar", "#a9d477"),
            ("glass|quartz|sio2", "#2a9d8f"), ("steel|stainless|inconel|iron|_fe$|^fe$", "#6b86a6"),
            ("alumin|_al$|^al$", "#b9cbd6"), ("copper|brass|bronze|_cu$|^cu$", "#d9772b"),
            ("lead|_pb$|^pb$", "#343a46"), ("tungsten|tantalum|_w$|_ta$|^w$|^ta$", "#5b1a8c"),
            ("ber[iy]ll|_be$|^be$", "#f0c63c"), ("argon|^lar|_lar$", "#9fe0ec"), ("water|h2o|^ice", "#3d8fe0"),
            ("mercury|_hg$", "#b565c4"), ("graphite|carbon|_c$", "#5c5750"), ("oil", "#ddb75a"),
            ("wood", "#c69c6d"))
SPARE = ("#ff8fb1", "#7fb09a", "#8a5a44", "#c3a5e0", "#f3b27a", "#8fa84a")  # for all others
SECTION = "siren-section"  # marks what save() may store as an image
AXES = {"x": (1., 0., 0.), "y": (0., 1., 0.), "z": (0., 0., 1.)}


def automatic_colors(names):
    """Name -> color. The later members of a family are lighter shades."""
    out, used, others = {}, {}, 0
    for name in names:
        color = next((c for pattern, c in FAMILIES if re.search(pattern, name, re.I)), None)
        if color is None:
            color = SPARE[others % len(SPARE)]
            others += 1
        pale = .8 * (1 - .72 ** used.get(color, 0))
        used[color] = used.get(color, 0) + 1
        out[name] = tuple(c + (1 - c) * pale for c in rgb(color))
    return out


def _vector(value, name):
    v = np.asarray(value, dtype=float)
    if v.shape != (3,) or not np.isfinite(v).all():
        raise ValueError("%s must be three finite numbers" % name)
    return v


def _direction(value):
    """A vector from "x", "-y", ... or three numbers."""
    if not isinstance(value, str):
        return _vector(value, "a direction")
    if value.lstrip("-") not in AXES or value.count("-") > 1:
        raise ValueError("a direction is x, y, z, -x, -y, -z or three numbers, not %r" % value)
    return (-1. if value.startswith("-") else 1.) * np.array(AXES[value.lstrip("-")])


def _mesh(path, folder, slices, **options):
    """(scene, prototype -> mesh) of a GDML file."""
    events = []
    with tempfile.TemporaryDirectory(dir=folder) as out:
        prepare_scene(path, out, mesh_slices=slices, emit=events.append, **options)
        meshes = {e["prototype"]: read_mesh(e["path"]) for e in events if e["kind"] == "mesh"}
    for e in events:
        if e["kind"] == "warning":
            warnings.warn(e["message"], RuntimeWarning)
    return next(e["scene"] for e in events if e["kind"] == "structure"), meshes


class Geometry:
    """The display meshes of a GDML file or DetectorModel, ready to be cut.

    ``mesh_slices``, ``cache``, ``cache_dir`` and ``presets`` are as in
    :func:`siren.visualization.view`. ``refine`` maps globs of logical volume
    names to a finer number of slices, such as ``{"Pipe*": 144}``.
    ``axis_names`` adds words to the axis labels, such as ``{"x": "south"}``.
    ``show_hidden`` draws also what the presets hide in the viewer.
    """

    def __init__(self, model, presets=None, *, mesh_slices=_MESH_SLICES, refine=None,
                 axis_names=None, show_hidden=False, cache=True, cache_dir=None):
        self.presets = load_presets(presets)
        self.axis_names = dict(axis_names or {})
        # Gases and hidden volumes are meshed only where a section needs their openings.
        options = dict(cache=cache, cache_dir=cache_dir, overlapping=hasattr(model, "Sectors"),
                       hidden_volumes=() if show_hidden else self.presets["hidden_volumes"])
        with tempfile.TemporaryDirectory() as folder:
            sectors, path = None, model
            if hasattr(model, "Sectors"):
                from ._view import ModelSectors
                path = str(Path(folder) / "model.gdml")
                stats = to_gdml(model, path, skip_geo_types=("TriangularMesh",))
                if stats["n_mesh"]:
                    warnings.warn("%d TriangularMesh sectors are left out of the sections" % stats["n_mesh"],
                                  RuntimeWarning)
                sectors = ModelSectors(model, stats["bbox_sectors"])
            self.scene, meshes = _mesh(path, folder, mesh_slices, **options)
            finer = {}
            for glob, slices in (refine or {}).items():
                names = [n for n in meshes if material_row(n, [dict(match=[glob])])]
                if not names:
                    raise ValueError("refine: no volume matches %r" % glob)
                fixed = [n for n in names if sectors and sectors.index(dict(prototype=n)) in sectors.boxed]
                if fixed:
                    warnings.warn("refine does not change sectors cut in their exact shape: " + ", ".join(fixed),
                                  RuntimeWarning)
                finer.setdefault(slices, set()).update(names)
            options.update(show_gas=True, hidden_volumes=(), overlapping=False)
            for slices, names in finer.items():
                fine = _mesh(path, folder, slices, only=sorted(names), **options)[1]
                meshes.update({name: fine[name] for name in names})
        exact = None
        if sectors is not None:
            sectors.set_levels(self.scene)
            exact = sectors.exact_shapes(self.scene["instances"])
        self._cutter = SceneSections(self.scene["instances"], meshes, exact)
        self._choose_looks(show_hidden)

    def _choose_looks(self, show_hidden):
        """Per instance (legend label, color), or None for what is left white."""
        scene, rows, display = self.scene, self.presets["materials"], Display(self.presets)
        solid = sorted({(-p["density"], clean_name(p["material"])) for p in scene["prototypes"].values()
                        if p["density"] > _LOW_DENSITY})
        solid = list(dict.fromkeys(name for _, name in solid))
        # One automatic color per legend label, from the name of its densest material.
        plain = {}
        for name in solid:
            row = material_row(name, rows) or dict(label=name, color=None)
            if row["color"] is None:
                plain.setdefault(row["label"], name)
        automatic = automatic_colors(plain.values())
        automatic = {label: automatic[name] for label, name in plain.items()}
        selected = set(scene["selected"])
        self.looks = []
        for row, layer, volume in zip(scene["instances"], assign_layers(scene, self.presets["layers"]),
                                      assign_volumes(scene, self.presets["volumes"])):
            prototype = scene["prototypes"][row["prototype"]]
            name = clean_name(prototype["material"])
            material = (material_row(name, rows) or dict(label=name))["label"]
            chain = (("volume", volume), ("layer", layer), ("material", material))
            shown = row["prototype"] in selected and (
                show_hidden or all(display.shown(*choice) for choice in chain))
            # The legend names whatever gave the color.
            label, color = next(((key, display.choice(kind, key).color) for kind, key in chain
                                 if display.choice(kind, key).color is not None), (material, automatic.get(material)))
            self.looks.append((label, color) if shown else None)
        labels = [row["label"] for key in ("materials", "layers", "volumes") for row in self.presets[key]]
        self.order = list(dict.fromkeys(labels + solid))

    def section(self, origin, normal, up=None, window=None, xlabel=None, ylabel=None):
        """The cut through *origin*, seen from the side *normal* points to.

        Directions are three numbers or "x", "-y" and so on. ``window`` is
        (left, right, bottom, top) in the plane, measured from *origin*; without
        it all that is cut is shown. An axis along x, y or z has ticks in the
        geometry frame, others the distance from *origin*.
        """
        return View(self, _vector(origin, "origin"), _direction(normal),
                    _direction(self.presets["up"] if up is None else up), window, xlabel, ylabel)

    def plan(self, z=0., up="y", window=None, **labels):
        """A horizontal section seen from above."""
        return self.section((0, 0, z), "z", up, window, **labels)

    def along(self, start, end, window=None, vertical=True, **labels):
        """The section holding the line from *start* to *end*, which runs to the right.

        It is vertical, or with ``vertical=False`` seen from above. Distances
        are from *start*; the height is z.
        """
        start = _vector(start, "start")
        ahead = _vector(end, "end") - start
        if not np.hypot(ahead[0], ahead[1]) > 0:
            raise ValueError("along() needs a line that is not vertical; use section()")
        left = np.cross((0, 0, 1), ahead)
        if vertical:
            labels.setdefault("xlabel", "horizontal distance from the start (m)")
            view = self.section(start, -left, "z", window, **labels)
            view.frame_ticks = False, True
            return view
        labels.setdefault("xlabel", "distance along the line (m)")
        labels.setdefault("ylabel", "to the left of the line (m)")
        view = self.section(start, np.cross(ahead, left), left, window, **labels)
        view.frame_ticks = False, False
        return view

    def saved(self, section):
        """A section of the presets by its label, or a mapping like those there."""
        if isinstance(section, str):
            rows = {row["label"]: row for row in self.presets["sections"]}
            if section not in rows:
                raise ValueError("no section %r; the presets have: %s" % (section, ", ".join(rows) or "none"))
            row = rows[section]
        else:
            row = normalize_section(section)
        view = self.section(row["origin"], row["normal"], row["up"])
        # The viewer's framing: what is not given follows the extent of the cut.
        center, width, height = (row[key] for key in ("center", "width", "height"))
        if view.pieces:
            low, high = view._extent()
            x, y = (low + high) / 2 if center is None else view.point(center)
            width, height = width or 1.1 * (high[0] - low[0]), height or 1.1 * (high[1] - low[1])
        else:
            x, y = view.point(center or row["origin"])
        if width and height:
            view.window = x - width / 2, x + width / 2, y - height / 2, y + height / 2
        return view


def uncovered(segments, shapes):
    """The parts of (N, 2, 2) *segments* outside all *shapes*, closed outlines of the same form."""
    low, high = segments.min(axis=(0, 1)), segments.max(axis=(0, 1))
    shapes = [s for s in shapes if (s.min(axis=(0, 1)) < high).all() and (s.max(axis=(0, 1)) > low).all()]
    if not shapes:
        return segments
    edges = np.concatenate(shapes)
    owner = np.repeat(np.arange(len(shapes)), [len(s) for s in shapes])
    p, along = edges[:, 0], edges[:, 1] - edges[:, 0]
    out = []
    for a, b in segments:
        d = b - a
        cross = d[0] * along[:, 1] - d[1] * along[:, 0]
        with np.errstate(divide="ignore", invalid="ignore"):
            t = ((p - a)[:, 0] * along[:, 1] - (p - a)[:, 1] * along[:, 0]) / cross
            s = ((p - a)[:, 0] * d[1] - (p - a)[:, 1] * d[0]) / cross
        breaks = np.unique(np.r_[0., t[(t > 0) & (t < 1) & (s >= 0) & (s <= 1)], 1.])
        for t0, t1 in zip(breaks[:-1], breaks[1:]):
            x, y = a + .5 * (t0 + t1) * d
            # Even-odd rule: edges crossed on the way to the right, per shape.
            spans = (edges[:, 0, 1] > y) != (edges[:, 1, 1] > y)
            q, v = p[spans], along[spans]
            hit = q[:, 0] + (y - q[:, 1]) / v[:, 1] * v[:, 0] > x
            if not (np.bincount(owner[spans][hit], minlength=1) % 2).any():
                out.append((a + t0 * d, a + t1 * d))
    return np.array(out).reshape(-1, 2, 2)


def area_inside(quads, window, strips=32):
    """Area of fill()'s trapezoids within a window, summed over thin strips."""
    left, right, bottom, top = window
    y0, y1 = quads[:, 0, 1], quads[:, 2, 1]
    low, high = np.maximum(y0, bottom), np.minimum(y1, top)
    keep = high > low
    quads, y0, y1, low, high = quads[keep], y0[keep], y1[keep], low[keep], high[keep]
    total = 0.
    for k in range(strips):
        t = (low + (k + .5) / strips * (high - low) - y0) / (y1 - y0)
        x0 = quads[:, 0, 0] + t * (quads[:, 3, 0] - quads[:, 0, 0])
        x1 = quads[:, 1, 0] + t * (quads[:, 2, 0] - quads[:, 1, 0])
        width = np.minimum(x1, right) - np.maximum(x0, left)
        total += (np.maximum(width, 0.) * (high - low)).sum() / strips
    return float(total)


class View:
    """One section. Draw it with :meth:`figure` or :meth:`draw`, then add to it."""

    def __init__(self, geometry, origin, normal, up, window, xlabel, ylabel):
        self.geometry, self.origin, self.window = geometry, origin, window
        self.cut = geometry._cutter.cut(origin * _GDML_MM_PER_M, normal, up)
        self.right, self.up = self.cut.u, self.cut.w
        self.ax, self.materials = None, []    # (label, color) of the legend's entries
        self.names, self.frame_ticks = (xlabel, ylabel), (True, True)
        # (instance, filled pieces, outline) of all that has a color, in meters.
        self.pieces = [(i, quads / _GDML_MM_PER_M, self._outline(i) / _GDML_MM_PER_M)
                       for i, quads in self.cut.pieces.items() if geometry.looks[i] is not None]

    def _outline(self, index):
        """An instance's outline without the parts inside sectors that cover it."""
        own, levels = self.cut.outlines[index], self.geometry._cutter.levels
        if index not in levels:
            return own
        return uncovered(own, [shape for i, shape in self.cut.outlines.items()
                               if levels.get(i, levels[index]) > levels[index]])

    def _extent(self):
        corners = np.concatenate([quads.reshape(-1, 2) for _, quads, _ in self.pieces])
        return corners.min(axis=0), corners.max(axis=0)

    def point(self, p):
        """(right, up) of a point given in space or already in the plane."""
        p = np.asarray(p, dtype=float)
        if p.shape == (3,):
            return np.array(((p - self.origin) @ self.right, (p - self.origin) @ self.up))
        if p.shape != (2,):
            raise ValueError("a point needs two plane or three space coordinates")
        return p

    def at(self, p):
        """(volume, material) names at a point of the plane, or None in a gap."""
        index = self.cut.find(self.cut.to_world(self.point(p) * _GDML_MM_PER_M))
        if index is None:
            return None
        row = self.geometry.scene["instances"][index]
        prototype = self.geometry.scene["prototypes"][row["prototype"]]
        return clean_name(row["name"].rsplit("/", 1)[-1]), clean_name(prototype["material"])

    def draw(self, ax, edge=.3, legend_fraction=3e-5):
        """Fill the section on *ax*, with outlines *edge* points wide (0 for none).

        Materials that cover less than *legend_fraction* of the window stay out
        of the legend.
        """
        from matplotlib.collections import LineCollection, PolyCollection
        if self.window is None:
            if not self.pieces:
                raise ValueError("this plane cuts nothing that is shown")
            low, high = self._extent()
            pad = .03 * (high - low).max()
            self.window = low[0] - pad, high[0] + pad, low[1] - pad, high[1] + pad
        left, right, bottom, top = self.window
        if not (left < right and bottom < top):
            raise ValueError("window is (left, right, bottom, top) in meters")

        def inside(shapes):
            low, high = shapes.min(axis=1), shapes.max(axis=1)
            return shapes[(low[:, 0] < right) & (high[:, 0] > left) & (low[:, 1] < top) & (high[:, 1] > bottom)]
        fills, lines = {}, []
        for index, quads, outline in self.pieces:
            quads = inside(quads)
            if len(quads):
                fills.setdefault(self.geometry.looks[index], []).append(quads)
                lines.append(inside(outline))
        self.materials = []
        for (label, color), quads in fills.items():
            quads = np.concatenate(quads)
            # A thin edge in the same color hides the seams between the pieces.
            ax.add_collection(PolyCollection(quads, facecolors=[color], edgecolors=[color], linewidths=.5, zorder=.3,
                                             gid=SECTION))
            if area_inside(quads, self.window) > legend_fraction * (right - left) * (top - bottom):
                self.materials.append((label, color))
        if edge and lines:
            ax.add_collection(LineCollection(np.concatenate(lines), colors=EDGE, linewidths=edge, zorder=.4,
                                             capstyle="round", gid=SECTION))
        ax.set_facecolor("white")
        ax.set_xlim(left, right)
        ax.set_ylim(bottom, top)
        ax.set_aspect("equal")
        ax.tick_params(length=3, labelsize=8.5)
        self._label_axis(ax.xaxis, self.right, self.names[0], self.frame_ticks[0])
        self._label_axis(ax.yaxis, self.up, self.names[1], self.frame_ticks[1])
        self.ax = ax
        return ax

    def _label_axis(self, axis, vector, name, frame):
        """Ticks read in the geometry frame where the axis runs along x, y or z."""
        k = int(np.abs(vector).argmax())
        if frame and abs(vector[k]) > 1 - 1e-9:
            _frame_ticks(axis, np.sign(vector[k]), self.origin[k])
            word = self.geometry.axis_names.get("xyz"[k])
            name = name or "xyz"[k] + (", " + word if word else "") + " (m)"
        axis.set_label_text(name or "distance in the plane (m)")

    def figure(self, title=None, note=None, *, width=12., height=14., edge=.3, legend="right"):
        """This section as a figure of its own: (fig, ax).

        *width* is in inches; a tall section is made narrower, to stay within
        about *height*. ``legend`` is "right", "below" or None.
        """
        import matplotlib.pyplot as plt
        with plt.rc_context(STYLE):
            fig, ax = plt.subplots(layout="constrained")
            self.draw(ax, edge=edge)
            left, right, bottom, top = self.window
            shape = (top - bottom) / (right - left)
            beside, under = (2.8, 1.1) if legend == "right" else (.9, 1.9)
            across = min(width - beside, height / shape)
            fig.set_size_inches(across + beside, across * shape + under)
            if title:
                add_title(ax, title, note)
            if legend:
                add_legend(fig, [self], legend)
        return fig, ax

    def _drawn(self):
        if self.ax is None:
            raise ValueError("draw the view, or call figure(), before adding to it")
        return self.ax

    def label(self, text, at, text_at=None, **options):
        """Text at a point, or at *text_at* with a line to the point.

        *options* go to :meth:`matplotlib.axes.Axes.annotate`.
        """
        from matplotlib.cbook import normalize_kwargs
        from matplotlib.text import Text
        ax, place = self._drawn(), self.point(at)
        left, right, bottom, top = self.window
        if not (left <= place[0] <= right and bottom <= place[1] <= top):
            warnings.warn("the label %r points outside the window and is not drawn" % text, RuntimeWarning)
        options = {**dict(color=INK, fontsize=9, zorder=10, horizontalalignment="center",
                          verticalalignment="center", path_effects=_halo()), **normalize_kwargs(options, Text)}
        if text_at is not None:
            options.setdefault("arrowprops", dict(arrowstyle="-", color=options["color"], lw=.8, shrinkA=1,
                                                  shrinkB=0))
        return ax.annotate(text, place, place if text_at is None else self.point(text_at), **options)

    def line(self, start, end, text=None, **options):
        """A dashed line, for a beam or an axis, with *text* just past its end.

        Where the line leaves the window the text stays inside. *options* go to
        :meth:`matplotlib.axes.Axes.plot`.
        """
        from matplotlib.cbook import normalize_kwargs
        from matplotlib.lines import Line2D
        a, b = self.point(start), self.point(end)
        options = {**dict(color=ACCENT, linewidth=.9, linestyle=(0, (6, 3)), zorder=8),
                   **normalize_kwargs(options, Line2D)}
        self._drawn().plot(*zip(a, b), **options)
        length = np.linalg.norm(b - a)
        if text and length > 0:
            margin = .02 * (self.window[1] - self.window[0])
            low = np.array(self.window[::2]) + margin
            high = np.array(self.window[1::2]) - margin
            place = np.clip(b + margin * (b - a) / length, low, high)
            self.label(text, place, color=options["color"], fontsize=8.5, fontweight="bold")

    def arrow(self, toward, text, corner=(.04, .9), color=INK):
        """A small arrow along a direction of the frame, such as "-x" for north.

        *corner* is its center, as fractions of the axes.
        """
        ax, v = self._drawn(), _direction(toward)
        v = np.array((v @ self.right, v @ self.up))
        if np.linalg.norm(v) < 1e-6:
            raise ValueError("this direction is square to the plane")
        v = v / np.linalg.norm(v)
        from matplotlib.text import OffsetFrom
        place = OffsetFrom(ax.annotate("", corner, xycoords="axes fraction"), (0, 0), "points")
        ax.annotate("", 14 * v, -14 * v, xycoords=place, textcoords=place, zorder=11,
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=1))
        ax.annotate(text, corner, -24 * v, xycoords="axes fraction", textcoords="offset points", ha="center",
                    va="center", fontsize=9, color=color, zorder=11, path_effects=_halo())


def _frame_ticks(axis, sign, start):
    """Ticks at round values of start + sign * (position along the axis)."""
    from matplotlib.ticker import AutoLocator

    class FrameLocator(AutoLocator):
        def tick_values(self, low, high):
            ends = sorted((start + sign * low, start + sign * high))
            return np.sort(sign * (np.asarray(super().tick_values(*ends)) - start))
    axis.set_major_locator(FrameLocator())
    # Enough digits for a detector placed at the Earth's radius.
    axis.set_major_formatter(lambda v, _: "%.12g" % (round(start + sign * v, 6) + 0.))


def _halo():
    from matplotlib.patheffects import withStroke
    return [withStroke(linewidth=2.6, foreground="white")]


def add_title(ax, title, note=None):
    """A left-aligned title, with a smaller line under it."""
    ax.set_title(title, loc="left", fontsize=13, weight="bold", color=INK, pad=22 if note else 8)
    if note:
        ax.annotate(note, (0, 1), (0, 6), xycoords="axes fraction", textcoords="offset points", fontsize=9,
                    color=SOFT, va="bottom")


def add_legend(fig, views, where="right"):
    """One legend for all the drawn *views* of a figure with constrained layout."""
    from matplotlib.patches import Patch
    if where not in ("right", "below"):
        raise ValueError("a legend goes 'right' or 'below', not %r" % (where,))
    order = list(dict.fromkeys(label for view in views for label in view.geometry.order))
    entries = dict.fromkeys(entry for view in views for entry in view.materials)
    handles = [Patch(facecolor=color, edgecolor=EDGE, lw=.4, label=label)
               for label, color in sorted(entries, key=lambda entry: order.index(entry[0]))]
    place = (dict(loc="outside right center") if where == "right" else
             dict(loc="outside lower center", ncol=max(1, int(fig.get_figwidth() // 2))))
    return fig.legend(handles=handles, frameon=False, fontsize=8.5, handlelength=1.3, handleheight=1.,
                      labelcolor=INK, **place)


def save(figures, path, *, dpi=220, vector=False):
    """Write one figure to *path*.png and *path*.pdf, or a list as pages of one PDF.

    A path ending in .png, .pdf or .svg gives that file only. PDF and SVG files
    hold the filled section as an image of 300 dpi and the text as text;
    ``vector=True`` keeps the section as shapes too, in a much larger file.
    Returns the paths written.
    """
    from matplotlib.backends.backend_pdf import PdfPages
    path, many = Path(path), isinstance(figures, (list, tuple))
    figures = list(figures) if many else [figures]
    if path.suffix in (".png", ".pdf", ".svg"):
        paths = [path]
    else:
        paths = [path.with_name(path.name + end) for end in ((".pdf",) if many else (".png", ".pdf"))]
    if many and paths[0].suffix != ".pdf":
        raise ValueError("several figures go into one PDF")
    path.parent.mkdir(parents=True, exist_ok=True)
    options = dict(facecolor="white", bbox_inches="tight", pad_inches=.15)
    for fig in figures:
        for ax in fig.axes:
            for shapes in ax.collections:
                if shapes.get_gid() == SECTION:
                    shapes.set_rasterized(not vector)
    for out in paths:
        if out.suffix == ".pdf":
            with PdfPages(out) as pdf:
                for fig in figures:
                    pdf.savefig(fig, dpi=300, **options)
        else:
            figures[0].savefig(out, dpi=300 if out.suffix == ".svg" else dpi, **options)
    return paths


def main(arguments=None):
    parser = argparse.ArgumentParser(prog="python -m siren.visualization.figures",
                                     description="Draw a plane section of a GDML geometry (lengths in meters).")
    parser.add_argument("gdml")
    parser.add_argument("--presets", help="JSON file with materials, colors and sections, as for the viewer")
    which = parser.add_mutually_exclusive_group(required=True)
    which.add_argument("--plan", type=float, metavar="Z", help="horizontal section at this z")
    which.add_argument("--along", type=float, nargs=6, metavar=("X0", "Y0", "Z0", "X1", "Y1", "Z1"),
                       help="vertical section through two points")
    which.add_argument("--section", metavar="LABEL", help="a section of the presets")
    which.add_argument("--list", action="store_true", help="list the sections of the presets")
    parser.add_argument("--up", default="y", help="upward direction for --plan, such as y or --up=-x")
    parser.add_argument("--window", type=float, nargs=4, metavar=("LEFT", "RIGHT", "BOTTOM", "TOP"))
    parser.add_argument("--mesh-slices", type=int, default=_MESH_SLICES)
    parser.add_argument("--title")
    parser.add_argument("--output", default="section", help="NAME.png, NAME.pdf, or NAME for both")
    a = parser.parse_args(arguments)
    if a.list:
        print("\n".join(row["label"] for row in load_presets(a.presets)["sections"]))
        return
    import matplotlib
    matplotlib.use("Agg")
    geometry = Geometry(a.gdml, a.presets, mesh_slices=a.mesh_slices)
    if a.section is not None:
        view = geometry.saved(a.section)
    elif a.along is not None:
        view = geometry.along(a.along[:3], a.along[3:])
    else:
        view = geometry.plan(a.plan, a.up)
    if a.window is not None:
        view.window = tuple(a.window)
    fig, _ = view.figure(a.title or a.section)
    for path in save(fig, a.output):
        print(path)


if __name__ == "__main__":
    main()
