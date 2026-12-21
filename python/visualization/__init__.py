"""Rudimentary geometry visualization for SIREN ``DetectorModel`` objects.

Entry points (all with deferred heavy imports so ``import siren`` stays light):

* :func:`plot_cross_sections` -- matplotlib material-colored 2-D slices through
  the geometry (samples ``GetMassDensity``; needs only matplotlib).
* :func:`to_gdml` -- export the sectors to a single, self-contained, *standard*
  GDML file viewable in ROOT (``TGeoManager::Import``), pyg4ometry, Geant4, or a
  browser (jsroot). Identical solid shapes are de-duplicated; every volume is
  named after its sector and every material carries its name + density, so a
  picking-capable viewer shows what you click on.
* :func:`view` -- interactive 3-D (or off-screen PNG) render via pyg4ometry,
  colored by material, with a SIREN-backed right-click picker (robust where
  pyg4ometry's own picker segfaults) and keyboard controls for fly/pan
  navigation, the legend, bounding box, section outlines, per-material
  visibility, and opacity.
* :func:`view_pv` (or ``view(backend="pyvista")``) -- pure-pyvista render with
  no pyg4ometry dependency. Every SIREN solid type -- including hollow/phi-cut
  solids and (nested) BooleanGeometry -- is tessellated parametrically; see
  the builders in ``_pyvista``.
* :mod:`siren.visualization.figures` -- publication figures of the viewer's
  filled plane sections of a GDML file or a model, with labels, lines and a
  legend. Import it by itself: it needs matplotlib and pyg4ometry.
* :func:`describe` -- print a material summary (name, density, sector count) for
  headless inspection.

Units/conventions: SIREN geometry is in meters; ``Cylinder``/``Cone`` store the
*full* z-extent, so the exported GDML uses the standard convention
(``<tube>`` z = full length) and renders correctly in external tools -- unlike
SIREN's own hand-written sub-GDMLs, whose parser treats ``<tube>`` z as a half.
"""

from ._common import _MESH_SLICES, _NEAR_DIST_FRAC
from ._gdml import to_gdml
from ._inspect import at, describe, list_volumes
from ._pyvista import view_pv
from ._slices import plot_cross_sections

__all__ = ["plot_cross_sections", "to_gdml", "view", "view_pv",
           "describe", "at", "list_volumes"]


def view(model, gdml_path=None, screenshot=None, grayscale=False, axes=True,
         cutter=False, clipper=False, clip_origin=(0.0, 0.0, 0.0),
         clip_normal=(1.0, 0.0, 0.0), legend=True, bounding_box=False,
         picker=True, interactive=True, mesh_slices=_MESH_SLICES,
         near_frac=_NEAR_DIST_FRAC, backend="pyg4ometry", *,
         cache=True, cache_dir=None, progressive=True, preview_slices=12,
         instancing=True, display="full", regions=None, show_gas=False,
         hidden_volumes=(), timings=None, progress=True, presets=None,
         section=None, panel=True, edges=True, save_to=None):
    """Open a responsive detector viewer with reusable display meshes.

    ``model`` is a DetectorModel or a GDML path. The pyg4ometry backend opens a
    loading window, displays a coarse preview, then refines to ``mesh_slices``.
    Set ``progressive=False`` for synchronous loading. Screenshots and
    ``interactive=False`` always wait for full detail. Return the GDML path
    (or screenshot path), as before.

    ``cache`` enables a content-validated numeric mesh cache under
    ``~/.cache/siren/meshes`` (or XDG_CACHE_HOME). ``cache_dir`` overrides that
    location; ``cache=False`` disables persistent reads and writes. Effective
    meshing defaults are restored after each load, including failed loads.

    ``show_gas=False`` defers low-density volumes; press 'g' to load/show them.
    ``hidden_volumes`` contains logical-volume name glob patterns to defer;
    'v' restores them. Hidden parents' children retain their placements.
    Replicas/divisions/parameterised placements use eager meshing compatibility.

    ``instancing=True`` shares GPU prototypes for repeated placements. Sheared
    or reflected placements use exact matrix actors.

    A plane section removes everything on the positive side of the plane and
    fills each volume it cuts in its material's color. Start with one using
    ``section``, the label of a preset section or a mapping with ``origin`` and
    ``normal`` (meters), or with ``clipper``, ``clip_origin`` and ``clip_normal``
    (millimeters). The side panel (``panel``) has buttons for the preset
    sections, a movable cut along each axis, and the layers and materials to
    show. ``presets`` is a mapping or JSON file with material colors, named
    layers, sections and the opening view; see docs/visualization.md. ``edges``
    draws the sharp edges of solids. ``cutter`` draws x, y and z outlines. The
    panel's "Save settings" writes the presets with the choices made in the
    window to ``save_to``, by default the presets file or ./siren-view.json.

    ``display='exterior'`` shows only the outer faces of annotated region shells
    and needs ``regions``: a mapping with ``auxtype`` (the GDML auxiliary key
    naming a volume's region), ``styles`` (region -> ``label``/``color``/``alpha``
    for shells of revolution about local z) and optional ``hidden`` regions.
    Detector-specific region names are supplied by the caller. These open
    display surfaces never alter GDML; sections/clipping select ``display='full'``.

    Supply a dictionary as ``timings`` to receive phase times, actual first-frame
    times, cache counts and prototype/placement statistics; True prints them.
    ``progress`` controls the loading overlay. ``preview_slices`` sets preview
    resolution (None disables the preview). ``grayscale`` draws every volume in
    one half-transparent gray, without the panel, legend or edge lines. ``axes``, ``legend``,
    ``bounding_box``, ``picker`` and ``near_frac`` control the usual display.
    Right-click identifies placed GDML volumes or queries a supplied SIREN
    model; shift-right-click hides that material. 'h' shows keyboard controls.

    These loading/rendering options apply to the pyg4ometry backend. The
    existing ``backend='pyvista'`` path uses view_pv's own meshing and controls.
    """
    if backend == "pyvista":
        return view_pv(model, screenshot=screenshot, axes=axes, legend=legend, picker=picker)
    if backend != "pyg4ometry":
        raise ValueError("unknown viewer backend: %s" % backend)
    from ._view import ViewSession
    return ViewSession(model, gdml_path, screenshot=screenshot, grayscale=grayscale,
        axes=axes, cutter=cutter, clipper=clipper, clip_origin=clip_origin,
        clip_normal=clip_normal, legend=legend, bounding_box=bounding_box,
        picker=picker, interactive=interactive, mesh_slices=mesh_slices,
        near_frac=near_frac, cache=cache, cache_dir=cache_dir, progressive=progressive,
        preview_slices=preview_slices, instancing=instancing, display=display,
        regions=regions, show_gas=show_gas, hidden_volumes=hidden_volumes,
        timings=timings, progress=progress, presets=presets, section=section,
        panel=panel, edges=edges, save_to=save_to).run()
