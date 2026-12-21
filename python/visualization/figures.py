"""Figures of plane sections through a GDML file or a SIREN ``DetectorModel``.

::

    from siren.visualization.figures import SectionScene, save

    scene = SectionScene("detector.gdml", presets="views.json")
    view = scene.plan(height=0, span={"x": (-10, 30), "y": (-20, 12)})
    fig, ax = view.figure("Beam plane")
    view.label("Target", (0, 0, 0), (-3, 5, 0))
    save(fig, "beam_plane")    # beam_plane.png and beam_plane.pdf

The cuts, materials and presets are those of :func:`siren.visualization.view`,
so a figure shows the section that the viewer shows. Lengths are meters. A
point is (x, y, z) in the scene's frame, projected on the plane, or (right, up)
in the plane's own axes, measured from its origin. The frame is the geometry
frame, or the detector frame of a ``DetectorModel`` with ``frame="detector"``.

:func:`siren.visualization.plot_cross_sections` is the lighter tool: it needs
only matplotlib, and colors a grid of density samples of a ``DetectorModel``.

Needs the ``visualization-3d`` extras; this module is not imported with siren.
From a shell: ``python -m siren.visualization.figures detector.gdml --plan 0``.
"""
import argparse
import fnmatch
from pathlib import Path
import re
import tempfile
from typing import NamedTuple
import warnings

import numpy as np

from ._common import _GDML_MM_PER_M, _LOW_DENSITY, _MESH_SLICES, density_color
from ._display import Display
from ._presets import assign_layers, assign_volumes, clean_name, load_presets, material_row, normalize_section, rgb
from ._scene import prepare_scene, read_mesh
from ._section import SceneSections, area_inside, framing, uncovered

# Colors of text, quiet text, outlines and beam lines.
INK = "#1c2a33"
SOFT = "#55646f"
EDGE = "#22303a"
ACCENT = "#c81e3a"
STYLE = {"font.size": 10, "axes.linewidth": .6, "xtick.major.width": .6, "ytick.major.width": .6,
         "axes.edgecolor": "#5a6670", "xtick.color": "#5a6670", "ytick.color": "#5a6670",
         "axes.labelcolor": "#333d45"}

# Room in inches that figure() leaves beside and under the axes, by the legend's place.
ROOM_BESIDE = {"right": 2.8, "below": .9, None: .9}
ROOM_UNDER = {"right": 1.1, "below": 1.9, None: 1.1}

# colors="names": the color of the first family with a word in the material's
# name. A name is split into words at capitals and underscores, and a word also
# counts without the digits at its end, so "Al_foil" has the words "al" and
# "foil" and is aluminum, not oil, and "Steel304" is steel.
NAME_COLORS = (
    ("#5f9e3e", "borated boratedpoly bpoly"),
    ("#a08a78", "magnetite"),
    ("#cfccc4", "concrete cement shotcrete"),
    ("#e6d9b4", "rock dirt soil earth tuff sand dolomite gravel clay"),
    ("#f2e45c", "foam insulation"),
    ("#a9d477", "poly polyethylene plastic ptfe teflon acrylic scintillator epoxy fr4 g10 mylar"),
    ("#2a9d8f", "glass quartz sio2"),
    ("#6b86a6", "steel stainless inconel iron fe"),
    ("#b9cbd6", "aluminum aluminium al"),
    ("#d9772b", "copper brass bronze cu"),
    ("#343a46", "lead pb"),
    ("#5b1a8c", "tungsten tantalum w ta"),
    ("#f0c63c", "beryllium be"),
    ("#9fe0ec", "argon lar"),
    ("#3d8fe0", "water h2o ice"),
    ("#b565c4", "mercury hg"),
    ("#5c5750", "graphite carbon c"),
    ("#ddb75a", "oil"),
    ("#c69c6d", "wood"),
)
SPARE_COLORS = ("#ff8fb1", "#7fb09a", "#8a5a44", "#c3a5e0", "#f3b27a", "#8fa84a")  # names of no family

DRAWN = "siren-section"  # the gid of what save() may store as an image
AXES = {"x": (1., 0., 0.), "y": (0., 1., 0.), "z": (0., 0., 1.)}
# The direction up the page in plan(), by the axis nearest to the vertical.
PLAN_UP = {"x": "z", "y": "x", "z": "y"}
IMAGE_SUFFIXES = (".png", ".pdf", ".svg")
OTHER_SUFFIXES = (".jpg", ".jpeg", ".tif", ".tiff", ".eps", ".ps", ".gif", ".bmp", ".webp")


class Look(NamedTuple):
    """How one placed volume is drawn."""
    label: str     # its entry in the legend
    color: tuple   # (r, g, b), each 0 to 1


class Piece(NamedTuple):
    """The part of a section that one placed volume fills, in meters in the plane."""
    instance: int         # index in scene["instances"]
    quads: np.ndarray     # (K, 4, 2) corners of the filled trapezoids
    outline: np.ndarray   # (N, 2, 2) end points of the outline's segments


def name_colors(names):
    """Name -> (r, g, b) from NAME_COLORS. The later members of a family are lighter shades."""
    colors, times_used, spares_used = {}, {}, 0
    for name in names:
        words = set(re.sub(r"([a-z])([A-Z])", r"\1 \2", name).lower().replace("_", " ").split())
        words |= {word.rstrip("0123456789") for word in words} | {name.lower()}
        base = next((color for color, family in NAME_COLORS if words & set(family.split())), None)
        if base is None:
            base = SPARE_COLORS[spares_used % len(SPARE_COLORS)]
            spares_used += 1
        shade = .8 * (1 - .72 ** times_used.get(base, 0))  # 0 for the first, toward white after
        times_used[base] = times_used.get(base, 0) + 1
        colors[name] = tuple(c + (1 - c) * shade for c in rgb(base))
    return colors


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


def _aligned_axis(vector):
    """(index, sign) of the frame axis that a unit vector runs along, or None."""
    k = int(np.abs(vector).argmax())
    return (k, float(np.sign(vector[k]))) if abs(vector[k]) > 1 - 1e-9 else None


def _mesh(path, folder, slices, **options):
    """(scene, prototype -> (vertices, faces)) of a GDML file, meshed by the viewer's prepare_scene."""
    events = []
    with tempfile.TemporaryDirectory(dir=folder) as out:
        prepare_scene(path, out, mesh_slices=slices, emit=events.append, **options)
        meshes = {e["prototype"]: read_mesh(e["path"]) for e in events if e["kind"] == "mesh"}
    for e in events:
        if e["kind"] == "warning":
            warnings.warn(e["message"], RuntimeWarning)
    return next(e["scene"] for e in events if e["kind"] == "structure"), meshes


class SectionScene:
    """The display meshes of a GDML file or DetectorModel, ready to be cut.

    ``mesh_slices``, ``cache``, ``cache_dir``, ``show_gas`` and ``presets`` are
    as in :func:`siren.visualization.view`.

    ``frame`` is "geometry", or "detector" for the detector frame of a
    DetectorModel: points, directions and axis ticks are then in that frame.
    ``up`` is the vertical of plan() and along(), in the frame; without it the
    presets' ``up`` is used, which is z unless they say otherwise.
    ``colors`` chooses the color of a material that the presets give none:
    "density" as in the viewer, or "names" from NAME_COLORS (steel blue,
    concrete gray).
    ``show_gas`` draws also the materials of 0.05 g/cm^3 or less.
    ``show_hidden`` draws also what the presets hide in the viewer.
    ``refine`` maps globs of logical volume names to a finer number of slices,
    such as ``{"Pipe*": 144}``.
    ``axis_names`` adds words to the axis labels, such as ``{"x": "south"}``.

    Of a DetectorModel, TriangularMesh sectors are left out with a warning, and
    so is a sector without a finite size, such as a surrounding universe.
    """

    def __init__(self, model, presets=None, *, frame="geometry", up=None, colors="density", show_gas=False,
                 show_hidden=False, mesh_slices=_MESH_SLICES, refine=None, axis_names=None, cache=True,
                 cache_dir=None):
        if colors not in ("density", "names"):
            raise ValueError("colors is 'density' or 'names', not %r" % (colors,))
        self.presets = load_presets(presets)
        self.axis_names = dict(axis_names or {})
        self._set_frame(model, frame)
        up = self.rotation.T @ np.array(self.presets["up"]) if up is None else _direction(up)
        self.vertical = up / np.linalg.norm(up)

        hidden = () if show_hidden else self.presets["hidden_volumes"]
        with tempfile.TemporaryDirectory() as folder:
            path, sectors = self._gdml_file(model, folder)
            # Gases and hidden volumes are meshed only where a section needs their openings.
            options = dict(cache=cache, cache_dir=cache_dir)
            self.scene, meshes = _mesh(path, folder, mesh_slices, show_gas=show_gas, hidden_volumes=hidden,
                                       overlapping=sectors is not None, **options)
            for slices, names in self._volumes_to_refine(refine or {}, meshes, sectors).items():
                finer = _mesh(path, folder, slices, only=sorted(names), show_gas=True, **options)[1]
                meshes.update({name: finer[name] for name in names})
        exact = None
        if sectors is not None:
            sectors.set_levels(self.scene)
            exact = sectors.exact_shapes(self.scene["instances"])
        self._cutter = SceneSections(self.scene["instances"], meshes, exact)
        self._choose_looks(colors, show_gas, show_hidden)

    def _set_frame(self, model, frame):
        """The frame of the caller's coordinates: geometry point = offset + rotation @ point."""
        self.rotation, self.offset = np.eye(3), np.zeros(3)
        if frame == "geometry":
            return
        if frame != "detector" or not hasattr(model, "Sectors"):
            raise ValueError("frame is 'geometry', or 'detector' for a DetectorModel, not %r" % (frame,))
        from siren.detector import DetectorDirection, DetectorPosition
        from siren.math import Vector3D

        def numbers(wrapped):
            v = wrapped.get()
            return v.GetX(), v.GetY(), v.GetZ()
        self.offset = np.array(numbers(model.DetPositionToGeoPosition(DetectorPosition(Vector3D(0, 0, 0)))))
        self.rotation = np.array([numbers(model.DetDirectionToGeoDirection(DetectorDirection(Vector3D(*axis))))
                                  for axis in AXES.values()]).T

    @staticmethod
    def _gdml_file(model, folder):
        """(path of a GDML file, the link to the sectors of a DetectorModel or None)."""
        if not hasattr(model, "Sectors"):
            return model, None
        from ._view import ModelSectors
        path = str(Path(folder) / "model.gdml")
        sectors, counts = ModelSectors.export(model, path)
        if counts["n_mesh"]:
            warnings.warn("%d TriangularMesh sectors are left out of the sections" % counts["n_mesh"],
                          RuntimeWarning)
        return path, sectors

    def _volumes_to_refine(self, refine, meshes, sectors):
        """Number of slices -> names of the meshed logical volumes that the globs of *refine* choose."""
        chosen = {}
        for glob, slices in refine.items():
            names = [name for name in meshes
                     if fnmatch.fnmatchcase(clean_name(self.scene["prototypes"][name]["name"]), glob)]
            if not names:
                raise ValueError("refine: no volume matches %r" % glob)
            if sectors is not None:
                boxed = [name for name in names if sectors.index(dict(prototype=name)) in sectors.boxed]
                if boxed:
                    warnings.warn("refine does not change sectors cut in their exact shape: " + ", ".join(boxed),
                                  RuntimeWarning)
            chosen.setdefault(slices, set()).update(names)
        return chosen

    def _choose_looks(self, colors, show_gas, show_hidden):
        """Set ``looks``, a Look per placed volume or None for what is not drawn, and the legend's ``order``."""
        scene, display = self.scene, Display(self.presets)
        custom = display.color_mode == "custom"

        def label_of(material):
            row = material_row(material, self.presets["materials"])
            return row["label"] if row else clean_name(material)

        # The drawn materials, densest first, and the density that colors each legend label.
        density = {p["material"]: p["density"] for p in scene["prototypes"].values()
                   if show_gas or p["density"] > _LOW_DENSITY}
        materials = sorted(density, key=lambda name: (-density[name], clean_name(name)))
        densest = {}
        for name in materials:
            densest.setdefault(label_of(name), name)
        if colors == "names":
            by_name = name_colors([clean_name(name) for name in densest.values()])
            automatic = {label: by_name[clean_name(name)] for label, name in densest.items()}
        else:
            highest = max((p["density"] for p in scene["prototypes"].values()), default=1.)
            automatic = {label: density_color(density[name], highest) for label, name in densest.items()}

        meshed_to_draw = set(scene["selected"])
        self.looks = []
        for instance, layer, volume in zip(scene["instances"], assign_layers(scene, self.presets["layers"]),
                                           assign_volumes(scene, self.presets["volumes"])):
            material = label_of(scene["prototypes"][instance["prototype"]]["material"])
            shown = show_hidden or display.all_shown(material, layer, volume)
            if instance["prototype"] not in meshed_to_draw or not shown:
                self.looks.append(None)
                continue
            # The legend names whatever gave the color: a volume, a layer or the material.
            source = display.color_source(material, layer, volume) if custom else None
            if source is None:
                self.looks.append(Look(material, automatic[material]))
            else:
                self.looks.append(Look(source[1], display.choice(*source).color))
        preset_labels = [row["label"] for key in ("materials", "layers", "volumes") for row in self.presets[key]]
        self.order = list(dict.fromkeys(preset_labels + list(densest)))

    def section(self, origin, normal, up=None, window=None, span=None, xlabel=None, ylabel=None):
        """The cut through *origin*, seen from the side *normal* points to.

        Directions are three numbers or "x", "-y" and so on; *up* is the
        direction up the page, by default the scene's vertical. What is shown
        is ``window``, (left, right, bottom, top) in the plane measured from
        *origin*, or ``span``, ranges in the frame for the axes of the page such
        as ``{"x": (-10, 30), "y": (-20, 12)}``; without either, all that is cut.
        An axis along x, y or z has ticks in the frame, others the distance
        from *origin*.
        """
        return SectionView(self, _vector(origin, "origin"), _direction(normal),
                           self.vertical if up is None else _direction(up), window=window, span=span,
                           xlabel=xlabel, ylabel=ylabel)

    def plan(self, height=0., up=None, window=None, span=None, **labels):
        """A horizontal section at *height* along the scene's vertical, seen from above.

        *up* is the direction up the page: without it y for a vertical along z,
        x for one along y, and z for one along x.
        """
        if up is None:
            up = PLAN_UP["xyz"[int(np.abs(self.vertical).argmax())]]
        return self.section(height * self.vertical, self.vertical, up, window, span, **labels)

    def along(self, start, end, window=None, vertical=True, **labels):
        """The section holding the line from *start* to *end*, which runs to the right.

        It is vertical, or with ``vertical=False`` seen from above. Distances
        are from *start*.
        """
        start = _vector(start, "start")
        ahead = _vector(end, "end") - start
        left = np.cross(self.vertical, ahead)
        if not np.linalg.norm(left) > 0:
            raise ValueError("along() needs a line that is not vertical; use section()")
        if vertical:
            labels.setdefault("xlabel", "horizontal distance from the start (m)")
            if _aligned_axis(self.vertical) is None:
                labels.setdefault("ylabel", "height above the start (m)")
            return SectionView(self, start, -left, self.vertical, window=window, frame_ticks=(False, True), **labels)
        labels.setdefault("xlabel", "distance along the line (m)")
        labels.setdefault("ylabel", "to the left of the line (m)")
        return SectionView(self, start, np.cross(ahead, left), left, window=window, frame_ticks=(False, False),
                           **labels)

    def saved(self, section):
        """A section of the presets by its label, or a mapping like those there.

        It is framed as in the viewer: what the section does not give follows
        the extent of the cut. The presets are in the geometry frame.
        """
        if isinstance(section, str):
            rows = {row["label"]: row for row in self.presets["sections"]}
            if section not in rows:
                raise ValueError("no section %r; the presets have: %s" % (section, ", ".join(rows) or "none"))
            row = rows[section]
        else:
            row = normalize_section(section)

        def in_frame(point):
            return self.rotation.T @ (np.array(point) - self.offset)
        up = None if row["up"] is None else self.rotation.T @ np.array(row["up"])
        view = self.section(in_frame(row["origin"]), self.rotation.T @ np.array(row["normal"]), up)
        center = None if row["center"] is None else view.point(in_frame(row["center"]))
        center, width, height = framing([piece.quads for piece in view.pieces], center, row["width"], row["height"])
        if width and height:
            x, y = (0., 0.) if center is None else center
            view.window = x - width / 2, x + width / 2, y - height / 2, y + height / 2
        return view


class SectionView:
    """One section. Draw it with :meth:`figure` or :meth:`draw`, then add to it.

    After drawing, ``window`` is what the axes show, ``ax`` the axes drawn on
    last, and ``legend_entries`` the (label, color) of the materials in the
    window, which :func:`add_legend` lists.
    """

    def __init__(self, scene, origin, normal, up, *, window=None, span=None, xlabel=None, ylabel=None,
                 frame_ticks=(True, True)):
        if np.linalg.norm(np.cross(normal, up)) < 1e-6 * np.linalg.norm(normal) * np.linalg.norm(up):
            raise ValueError("the direction up the page is along the normal of the section; give another 'up'")
        self.scene, self.origin = scene, origin
        self.cut = scene._cutter.cut((scene.offset + scene.rotation @ origin) * _GDML_MM_PER_M,
                                     scene.rotation @ normal, scene.rotation @ up)
        # The page's axes as unit vectors in the scene's frame.
        self.right, self.up = scene.rotation.T @ self.cut.u, scene.rotation.T @ self.cut.w
        self.axis_labels = xlabel, ylabel
        self.frame_ticks = frame_ticks   # per page axis: ticks in the frame where it runs along x, y or z
        self.pieces = [Piece(i, quads / _GDML_MM_PER_M, self._outline(i) / _GDML_MM_PER_M)
                       for i, quads in self.cut.pieces.items() if scene.looks[i] is not None]
        if window is not None and span is not None:
            raise ValueError("give window or span, not both")
        self.window = self._window_of(span) if span is not None else window
        self.ax, self.legend_entries = None, []

    def _outline(self, index):
        """An instance's outline without the parts inside sectors that cover it."""
        own, levels = self.cut.outlines[index], self.scene._cutter.levels
        if index not in levels:
            return own
        return uncovered(own, [shape for i, shape in self.cut.outlines.items()
                               if levels.get(i, levels[index]) > levels[index]])

    def _window_of(self, span):
        """(left, right, bottom, top) in the plane from ranges in the frame, axis name -> (low, high)."""
        limits = []
        for page_axis in (self.right, self.up):
            aligned = _aligned_axis(page_axis)
            if aligned is None:
                raise ValueError("span needs page axes along x, y or z; use window for this section")
            k, sign = aligned
            if "xyz"[k] not in span:
                raise ValueError("span needs a range for %s" % "xyz"[k])
            limits += sorted(sign * (value - self.origin[k]) for value in span["xyz"[k]])
        if len(span) != 2:
            raise ValueError("span has a range for each of the two axes of the page")
        return tuple(limits)

    def _extent(self):
        corners = np.concatenate([piece.quads.reshape(-1, 2) for piece in self.pieces])
        return corners.min(axis=0), corners.max(axis=0)

    def point(self, p):
        """(right, up) of points given in the frame or already in the plane.

        *p* is one point or an array of them, with three or two numbers each.
        """
        p = np.asarray(p, dtype=float)
        if p.shape[-1:] == (3,):
            return np.stack(((p - self.origin) @ self.right, (p - self.origin) @ self.up), axis=-1)
        if p.shape[-1:] != (2,):
            raise ValueError("a point needs two plane or three space coordinates")
        return p

    def at(self, p):
        """(volume, material) names at a point of the plane, or None where nothing is meshed."""
        index = self.cut.find(self.cut.to_world(self.point(p) * _GDML_MM_PER_M))
        if index is None:
            return None
        instance = self.scene.scene["instances"][index]
        prototype = self.scene.scene["prototypes"][instance["prototype"]]
        return clean_name(instance["name"].rsplit("/", 1)[-1]), clean_name(prototype["material"])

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
        if len(self.window) != 4 or not (self.window[0] < self.window[1] and self.window[2] < self.window[3]):
            raise ValueError("window is (left, right, bottom, top) in meters")
        left, right, bottom, top = self.window

        def touching_window(shapes):
            low, high = shapes.min(axis=1), shapes.max(axis=1)
            return shapes[(low[:, 0] < right) & (high[:, 0] > left) & (low[:, 1] < top) & (high[:, 1] > bottom)]
        quads_of_look, outlines = {}, []
        for piece in self.pieces:
            quads = touching_window(piece.quads)
            if len(quads):
                quads_of_look.setdefault(self.scene.looks[piece.instance], []).append(quads)
                outlines.append(touching_window(piece.outline))
        self.legend_entries = []
        for look, quads in quads_of_look.items():
            quads = np.concatenate(quads)
            # A thin edge in the same color hides the seams between the trapezoids.
            ax.add_collection(PolyCollection(quads, facecolors=[look.color], edgecolors=[look.color], linewidths=.5,
                                             zorder=.3, gid=DRAWN))
            if area_inside(quads, self.window) > legend_fraction * (right - left) * (top - bottom):
                self.legend_entries.append(look)
        if edge and outlines:
            ax.add_collection(LineCollection(np.concatenate(outlines), colors=EDGE, linewidths=edge, zorder=.4,
                                             capstyle="round", gid=DRAWN))
        ax.set_facecolor("white")
        ax.set_xlim(left, right)
        ax.set_ylim(bottom, top)
        ax.set_aspect("equal")
        ax.tick_params(length=3, labelsize=8.5)
        for axis, page_axis, label, in_frame in zip((ax.xaxis, ax.yaxis), (self.right, self.up), self.axis_labels,
                                                    self.frame_ticks):
            aligned = _aligned_axis(page_axis) if in_frame else None
            if aligned is not None:
                k, sign = aligned
                _frame_ticks(axis, sign, self.origin[k])
                word = self.scene.axis_names.get("xyz"[k])
                label = label or "xyz"[k] + (", " + word if word else "") + " (m)"
            axis.set_label_text(label or "distance in the plane (m)")
        self.ax = ax
        return ax

    def figure(self, title=None, note=None, *, width=12., height=14., edge=.3, legend="right"):
        """This section as a figure of its own: (fig, ax).

        *width* is in inches; a tall section is made narrower, to stay within
        about *height*. ``legend`` is "right", "below" or None. The figure is
        not one of pyplot's: it opens no window and needs no closing.
        """
        import matplotlib
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure
        if legend not in ROOM_BESIDE:
            raise ValueError("a legend goes 'right' or 'below', not %r" % (legend,))
        with matplotlib.rc_context(STYLE):
            fig = Figure(layout="constrained")
            FigureCanvasAgg(fig)
            ax = fig.add_subplot()
            self.draw(ax, edge=edge)
            left, right, bottom, top = self.window
            shape = (top - bottom) / (right - left)
            across = min(width - ROOM_BESIDE[legend], height / shape)
            fig.set_size_inches(across + ROOM_BESIDE[legend], across * shape + ROOM_UNDER[legend])
            if title:
                add_title(ax, title, note)
            if legend:
                add_legend(fig, [self], legend)
        return fig, ax

    def _axes(self, ax):
        if ax is None and self.ax is None:
            raise ValueError("draw the view, or call figure(), before adding to it")
        return self.ax if ax is None else ax

    def label(self, text, at, text_at=None, ax=None, **options):
        """Text at a point, or at *text_at* with a line to the point.

        It goes on the axes drawn on last, or on *ax*. *options* go to
        :meth:`matplotlib.axes.Axes.annotate`.
        """
        from matplotlib.cbook import normalize_kwargs
        from matplotlib.text import Text
        ax, place = self._axes(ax), self.point(at)
        left, right, bottom, top = self.window
        if not (left <= place[0] <= right and bottom <= place[1] <= top):
            warnings.warn("the label %r points outside the window and is not drawn" % text, RuntimeWarning)
        options = {**dict(color=INK, fontsize=9, zorder=10, horizontalalignment="center",
                          verticalalignment="center", path_effects=_halo()), **normalize_kwargs(options, Text)}
        if text_at is not None:
            options.setdefault("arrowprops", dict(arrowstyle="-", color=options["color"], lw=.8, shrinkA=1,
                                                  shrinkB=0))
        return ax.annotate(text, place, place if text_at is None else self.point(text_at), **options)

    def line(self, start, end, text=None, ax=None, **options):
        """A dashed line, for a beam or an axis, with *text* just past its end.

        Where the line leaves the window the text stays inside. *options* go to
        :meth:`matplotlib.axes.Axes.plot`.
        """
        from matplotlib.cbook import normalize_kwargs
        from matplotlib.lines import Line2D
        ax, a, b = self._axes(ax), self.point(start), self.point(end)
        options = {**dict(color=ACCENT, linewidth=.9, linestyle=(0, (6, 3)), zorder=8),
                   **normalize_kwargs(options, Line2D)}
        ax.plot(*zip(a, b), **options)
        length = np.linalg.norm(b - a)
        if text and length > 0:
            left, right, bottom, top = self.window
            margin = .02 * (right - left)
            place = np.clip(b + margin * (b - a) / length, (left + margin, bottom + margin),
                            (right - margin, top - margin))
            self.label(text, place, ax=ax, color=options["color"], fontsize=8.5, fontweight="bold")

    def arrow(self, toward, text, tip=(.04, .93), color=INK, ax=None):
        """A small arrow along a direction of the frame, such as "-x" for north.

        *tip* is where it points to, as fractions of the axes; *text* is at its tail.
        """
        ax, v = self._axes(ax), _direction(toward)
        v = np.array((v @ self.right, v @ self.up))
        if np.linalg.norm(v) < 1e-6:
            raise ValueError("this direction is square to the plane")
        v = v / np.linalg.norm(v)
        length, gap = 28, 10  # of the arrow, and from its tail to the text, in points
        ax.annotate("", tip, -length * v, xycoords="axes fraction", textcoords="offset points", zorder=11,
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=1, shrinkA=0, shrinkB=0))
        ax.annotate(text, tip, -(length + gap) * v, xycoords="axes fraction", textcoords="offset points",
                    ha="center", va="center", fontsize=9, color=color, zorder=11, path_effects=_halo())


def _frame_ticks(axis, sign, start):
    """Ticks at round values of the frame coordinate start + sign * (position along the axis)."""
    import matplotlib
    from matplotlib.ticker import AutoLocator

    class FrameLocator(AutoLocator):
        def tick_values(self, low, high):
            ends = sorted((start + sign * low, start + sign * high))
            return np.sort(sign * (np.asarray(super().tick_values(*ends)) - start))

    def text(position, _):
        # Twelve digits tell meters apart for a detector placed at the Earth's radius.
        number = "%.12g" % (round(start + sign * position, 6) + 0.)
        return number.replace("-", "\N{MINUS SIGN}") if matplotlib.rcParams["axes.unicode_minus"] else number
    axis.set_major_locator(FrameLocator())
    axis.set_major_formatter(text)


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
    order = list(dict.fromkeys(label for view in views for label in view.scene.order))
    entries = dict.fromkeys(entry for view in views for entry in view.legend_entries)
    handles = [Patch(facecolor=look.color, edgecolor=EDGE, lw=.4, label=look.label)
               for look in sorted(entries, key=lambda look: order.index(look.label))]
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
    suffix = path.suffix.lower()
    if suffix in OTHER_SUFFIXES:
        raise ValueError("save() writes %s, not %s" % (", ".join(IMAGE_SUFFIXES), suffix))
    if suffix in IMAGE_SUFFIXES:
        paths = [path]
    else:  # a name without a suffix, such as "plots/v1.2"
        paths = [path.with_name(path.name + end) for end in ((".pdf",) if many else (".png", ".pdf"))]
    if many and paths[0].suffix.lower() != ".pdf":
        raise ValueError("several figures go into one PDF")
    path.parent.mkdir(parents=True, exist_ok=True)
    options = dict(facecolor="white", bbox_inches="tight", pad_inches=.15)
    for fig in figures:
        for ax in fig.axes:
            for shapes in ax.collections:
                if shapes.get_gid() == DRAWN:
                    shapes.set_rasterized(not vector)
    for out in paths:
        if out.suffix.lower() == ".pdf":
            with PdfPages(out) as pdf:
                for fig in figures:
                    pdf.savefig(fig, dpi=300, **options)
        else:
            figures[0].savefig(out, dpi=300 if out.suffix.lower() == ".svg" else dpi, **options)
    return paths


def main(arguments=None):
    parser = argparse.ArgumentParser(prog="python -m siren.visualization.figures",
                                     description="Draw a plane section of a GDML geometry (lengths in meters).")
    parser.add_argument("gdml", nargs="?", help="the GDML file; not needed for --list")
    parser.add_argument("--presets", help="JSON file with materials, colors and sections, as for the viewer")
    which = parser.add_mutually_exclusive_group(required=True)
    which.add_argument("--plan", type=float, metavar="HEIGHT", help="horizontal section at this height")
    which.add_argument("--along", type=float, nargs=6, metavar=("X0", "Y0", "Z0", "X1", "Y1", "Z1"),
                       help="section through two points, vertical unless --from-above")
    which.add_argument("--normal", type=float, nargs=3, metavar=("NX", "NY", "NZ"),
                       help="section with this normal through --origin")
    which.add_argument("--section", metavar="LABEL", help="a section of the presets")
    which.add_argument("--list", action="store_true", help="list the sections of the presets")
    parser.add_argument("--origin", type=float, nargs=3, default=(0., 0., 0.), metavar=("X", "Y", "Z"))
    parser.add_argument("--from-above", action="store_true", help="with --along: the plane seen from above")
    parser.add_argument("--up", help="direction up the page for --plan and --normal, such as y or --up=-x")
    parser.add_argument("--vertical", help="the vertical of the geometry, such as y; default: the presets' up, or z")
    parser.add_argument("--window", type=float, nargs=4, metavar=("LEFT", "RIGHT", "BOTTOM", "TOP"))
    parser.add_argument("--colors", choices=("density", "names"), default="density")
    parser.add_argument("--show-gas", action="store_true")
    parser.add_argument("--mesh-slices", type=int, default=_MESH_SLICES)
    parser.add_argument("--title")
    parser.add_argument("--output", default="section", help="NAME.png, NAME.pdf, NAME.svg, or NAME for PNG and PDF")
    a = parser.parse_args(arguments)
    if a.list:
        print("\n".join(row["label"] for row in load_presets(a.presets)["sections"]))
        return
    if a.gdml is None:
        parser.error("a GDML file is needed")
    scene = SectionScene(a.gdml, a.presets, up=a.vertical, colors=a.colors, show_gas=a.show_gas,
                         mesh_slices=a.mesh_slices)
    if a.section is not None:
        view = scene.saved(a.section)
    elif a.along is not None:
        view = scene.along(a.along[:3], a.along[3:], vertical=not a.from_above)
    elif a.normal is not None:
        view = scene.section(a.origin, a.normal, a.up)
    else:
        view = scene.plan(a.plan, a.up)
    if a.window is not None:
        view.window = tuple(a.window)
    fig, _ = view.figure(a.title or a.section)
    for path in save(fig, a.output):
        print(path)


if __name__ == "__main__":
    main()
