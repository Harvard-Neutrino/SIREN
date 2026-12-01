"""Overlays and mouse and keyboard handling of the interactive window."""

import math

from ._common import _GDML_MM_PER_M, _NEAR_DIST_FRAC, _NEAR_FLOOR_MM, _material_name, _scene_bounds


_HELP_TEXT = (
    "Controls\n"
    "  left-drag         orbit;  scroll = zoom\n"
    "  arrow keys        pan L/R; fly in/out (up/down)\n"
    "  shift+up/down     pan up / down\n"
    "  right-click       identify volume (name / material / density)\n"
    "  shift+right-click hide the clicked volume (all copies)\n"
    "  v                 show everything hidden; undo n / m\n"
    "  g                 toggle gas / low-density volumes\n"
    "  n / m             less / more opacity (see inside)\n"
    "  c                 toggle x/y/z section outlines\n"
    "  p                 toggle the side panel\n"
    "  b                 toggle world bounding box\n"
    "  l                 toggle material legend\n"
    "  o                 toggle orientation cube\n"
    "  k                 cut with a plane you can drag and turn\n"
    "  w / s             wireframe / surface\n"
    "  r                 reset camera\n"
    "  e / q             quit\n"
    "  h                 toggle this help")


def _text_actor(vtk, text, nx, ny, size=14, color=(0.0, 0.0, 0.0), anchor="bl"):
    """A monospaced 2-D overlay ``vtkTextActor`` anchored to a window corner.

    *nx*/*ny* are normalized-viewport coordinates; *anchor* picks the corner the
    text grows from ("tl"/"tr"/"bl"/"br") so it stays put on window resize.
    """
    a = vtk.vtkTextActor()
    a.SetInput(text)
    tp = a.GetTextProperty()
    tp.SetFontFamilyToCourier()
    tp.SetFontSize(size)
    tp.SetColor(*color)
    tp.SetVerticalJustificationToTop() if "t" in anchor else tp.SetVerticalJustificationToBottom()
    tp.SetJustificationToRight() if "r" in anchor else tp.SetJustificationToLeft()
    pc = a.GetPositionCoordinate()
    pc.SetCoordinateSystemToNormalizedViewport()
    pc.SetValue(nx, ny)
    return a


def _legend_actor(vtk, reg, mvo, max_entries=18):
    """A ``vtkLegendBoxActor`` of material -> color swatch, densest first, or None.

    Materials of one color share an entry under the name of the densest.
    """
    from ._presets import INK, PANEL, RULE, clean_name
    items, seen = [], set()
    for name, vo in mvo.items():
        if name == "WORLD_VAC":
            continue
        try:
            d = float(reg.materialDict[name].density)
        except Exception:
            d = 0.0
        items.append((clean_name(name), d, list(vo.getColour())))
    items.sort(key=lambda t: -t[1])
    items = [t for t in items if not (tuple(t[2]) in seen or seen.add(tuple(t[2])))][:max_entries]
    if not items:
        return None
    cube = vtk.vtkCubeSource()
    cube.Update()
    sym = cube.GetOutput()
    leg = vtk.vtkLegendBoxActor()
    leg.SetNumberOfEntries(len(items))
    for i, (name, d, col) in enumerate(items):
        leg.SetEntryString(i, "%-.20s %.3g" % (name, d))
        leg.SetEntryColor(i, *INK)
        # Colored symbols with dark text, readable on the light panel.
        swatch = vtk.vtkPolyData()
        swatch.DeepCopy(sym)
        colors = vtk.vtkUnsignedCharArray()
        colors.SetNumberOfComponents(3)
        for _ in range(swatch.GetNumberOfCells()):
            colors.InsertNextTuple3(*(int(round(255 * c)) for c in col))
        swatch.GetCellData().SetScalars(colors)
        leg.SetEntrySymbol(i, swatch)
    leg.ScalarVisibilityOn()
    leg.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport()
    leg.GetPositionCoordinate().SetValue(0.8, 0.05)
    leg.GetPosition2Coordinate().SetCoordinateSystemToNormalizedViewport()
    leg.GetPosition2Coordinate().SetValue(0.19, min(0.8, 0.03 + 0.035 * len(items)))
    leg.UseBackgroundOn()
    leg.SetBackgroundColor(*PANEL)
    leg.SetBackgroundOpacity(0.9)
    leg.GetBoxProperty().SetColor(*RULE)
    leg.BorderOn()
    return leg


def _bbox_actor(vtk, bounds, color=(0.0, 0.0, 0.0)):
    """A wireframe ``vtkOutlineSource`` actor for the scene AABB *bounds*."""
    src = vtk.vtkOutlineSource()
    src.SetBounds(*bounds)
    m = vtk.vtkPolyDataMapper()
    m.SetInputConnection(src.GetOutputPort())
    a = vtk.vtkActor()
    a.SetMapper(m)
    a.GetProperty().SetColor(*color)
    a.GetProperty().SetLineWidth(1.0)
    a.PickableOff()
    return a


def _world_to_sector(model, wx_mm, wy_mm, wz_mm, inward=None):
    """Map a VTK world point (mm) to SIREN's (xyz [m], name, material, density).

    Converts mm->m and queries SIREN's own geometry -- robust for *every* volume,
    including the huge outer site-geology blocks the pyg4ometry VTK picker
    segfaults on.

    A cell-picker hit lands exactly *on* a surface. The point-only
    ``GetContainingSector`` (BVH + ``IsInside``) is ambiguous there -- it can
    return the clicked volume or the one just outside it. When *inward* (a
    geometry-frame direction pointing into the clicked volume, i.e. camera->point)
    is given we instead build the ray's intersection list and let SIREN's
    direction-aware ``GetContainingSector(intersections, p0)`` select the sector
    the ray is *entering* -- the front (clicked) volume, unambiguously and with no
    geometric fudge. Density is read straight off that sector
    (``sector.density.Evaluate`` at the point), NOT via
    ``GetMassDensity(intersections, p0)``: that overload tie-breaks the boundary
    the other way (it picks the sector the ray is *exiting* at p0, often the outer
    vacuum/air -- DetectorModel.cxx:845 vs :1372), so it would report a density
    inconsistent with the volume above. Without *inward* it falls back to the
    point-only query (as :func:`at` does).
    """
    from siren.detector import GeometryPosition, GeometryDirection
    from siren.math import Vector3D
    g = (wx_mm / _GDML_MM_PER_M, wy_mm / _GDML_MM_PER_M, wz_mm / _GDML_MM_PER_M)
    dp = model.GeoPositionToDetPosition(GeometryPosition(Vector3D(*g)))
    if inward is not None:
        n = (inward[0] ** 2 + inward[1] ** 2 + inward[2] ** 2) ** 0.5
        if n > 0:
            u = (inward[0] / n, inward[1] / n, inward[2] / n)
            ddir = model.GeoDirectionToDetDirection(GeometryDirection(Vector3D(*u)))
            inter = model.GetIntersections(dp, ddir)
            sec = model.GetContainingSector(inter, dp)
            try:
                density = sec.density.Evaluate(Vector3D(*g))
            except Exception:
                density = model.GetMassDensity(dp)
            return g, sec.name, _material_name(model, sec.material_id), density
    sec = model.GetContainingSector(dp)
    return g, sec.name, _material_name(model, sec.material_id), model.GetMassDensity(dp)


def _install_controls(vtk, session, model, bounds, legend=True, bounding_box=False,
                      near_frac=_NEAR_DIST_FRAC):
    """Attach overlays and the mouse and keyboard handling to *session*'s window.

    Installs a ``vtkInteractorStyleTrackballCamera`` that (a) replaces
    pyg4ometry's segfault-prone right-click picker with the renderer's pick and,
    for a SIREN *model*, a SIREN geometry query (see :func:`_world_to_sector`),
    (b) adds keyboard toggles (see ``_HELP_TEXT``) and (c) lets the side panel
    see the mouse first. Returns a dict of the overlays and ``refresh``, which
    brings them and the renderer up to date.
    """
    from ._presets import INK as _INK
    viewer, renderer = session.viewer, session.renderer
    display = renderer.display
    ren, iren = viewer.ren, viewer.iren

    # ---- distance-based near/far clipping -------------------------------
    # Drive the clip planes off the camera's distance to its focal point (see
    # _NEAR_DIST_FRAC) so small features stay visible as you zoom in, even inside
    # an Earth-sized model where the scene-extent-based default would clip
    # everything near the camera. Re-applied on every camera move by a
    # ModifiedEvent observer (added with the style below); the style's
    # AutoAdjustCameraClippingRange is turned off so it cannot fight this.
    _span = (max(bounds[1] - bounds[0], bounds[3] - bounds[2], bounds[5] - bounds[4])
             if bounds is not None else 1000.0)
    _scene_R = 0.5 * _span
    _clip_busy = [False]
    state = dict(bbox_bounds=bounds)

    def _update_clip(obj=None, event=None):
        if _clip_busy[0] or not near_frac or near_frac <= 0:
            return
        cam = ren.GetActiveCamera()
        d = cam.GetDistance()
        if not math.isfinite(d) or d <= 0:
            d = max(_scene_R, 1.0)
        near = max(d * near_frac, _NEAR_FLOOR_MM)
        if state["bbox_bounds"] is not None:
            # From outside the scene nothing is nearer than its box, and a
            # later near plane resolves depth much better.
            b, p = state["bbox_bounds"], cam.GetPosition()
            forward = cam.GetDirectionOfProjection()
            nearest = sum(min((b[2 * i] - p[i]) * forward[i], (b[2 * i + 1] - p[i]) * forward[i])
                          for i in range(3))
            near = max(near, .95 * nearest)
        far = d + 2.0 * _scene_R + near    # always reaches the far side of the scene
        cur = cam.GetClippingRange()
        if abs(cur[0] - near) <= 1e-6 * near and abs(cur[1] - far) <= 1e-6 * far:
            return                          # unchanged -> skip (avoids set storms)
        _clip_busy[0] = True                # guard: SetClippingRange re-fires ModifiedEvent
        try:
            cam.SetClippingRange(near, far)
        finally:
            _clip_busy[0] = False

    # ---- overlay actors -------------------------------------------------
    pick_txt = _text_actor(vtk, "right-click a volume to identify it",
                           0.01, 0.01, size=13, color=_INK, anchor="bl")
    help_txt = _text_actor(vtk, _HELP_TEXT, 0.01, 0.99, size=14, anchor="tl")
    help_txt.SetVisibility(False)
    hint_txt = _text_actor(vtk, "h: help   right-click: identify",
                           0.99, 0.99, size=12, color=_INK, anchor="tr")
    for a in (pick_txt, hint_txt):
        a.GetTextProperty().SetFontFamilyToArial()
    for a in (pick_txt, help_txt, hint_txt):
        ren.AddViewProp(a)

    # x/y/z section outlines (cutter=True); their keys end in _yz/_xz/_xy
    cutter_actors = [a for k, a in viewer.actors.items()
                     if k.endswith(("_yz", "_xz", "_xy"))]

    legend_actor = None
    if legend and not session.grayscale:
        legend_actor = _legend_actor(vtk, renderer.legend_registry, renderer.legend_options)
        if legend_actor is not None:
            ren.AddViewProp(legend_actor)

    bbox_actor = None
    if bounds is not None:
        bbox_actor = _bbox_actor(vtk, bounds)
        bbox_actor.SetVisibility(bool(bounding_box))
        ren.AddViewProp(bbox_actor)

    state.update(pick=pick_txt, help=help_txt, hint=hint_txt, legend=legend_actor,
                 bbox=bbox_actor, cutters=cutter_actors, cutters_visible=True)

    def refresh():
        """Bring the renderer, the overlays and the clipping up to date."""
        nonlocal _scene_R
        current = _scene_bounds(viewer)
        if current is not None:
            _scene_R = max(current[1] - current[0], current[3] - current[2],
                           current[5] - current[4]) * 0.5
            if current != state["bbox_bounds"]:
                # Deferred/refined geometry changes the extent: rebuild the box.
                visible = (state["bbox"].GetVisibility() if state["bbox"] is not None
                           else bool(bounding_box))
                if state["bbox"] is not None:
                    ren.RemoveViewProp(state["bbox"])
                state["bbox"] = _bbox_actor(vtk, current)
                state["bbox"].SetVisibility(visible)
                ren.AddViewProp(state["bbox"])
                state["bbox_bounds"] = current
        renderer.refresh()
        cutter_actors[:] = [a for k, a in viewer.actors.items()
                            if k.endswith(("_yz", "_xz", "_xy"))]
        for actor in cutter_actors:
            actor.SetVisibility(state["cutters_visible"])
        _update_clip()

    state["refresh"] = refresh

    def render():
        ren.GetRenderWindow().Render()

    # ---- fly / pan keyboard navigation ----------------------------------
    # (_span / _scene_R are computed above for the clipping helper.)
    def _norm(v):
        n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) ** 0.5
        return (v[0] / n, v[1] / n, v[2] / n) if n > 1e-12 else (0.0, 0.0, 0.0)

    def _cross(a, b):
        return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0])

    def navigate(key, shift):
        """Translate the camera: arrows pan left/right and fly forward/back
        (up/down); shift+up/down pans vertically. The step scales with the view
        distance so it feels the same zoomed in or out. Both the camera and its
        focal point move together (true fly/pan, not a dolly toward the center),
        so orientation is preserved. Returns True if the camera moved."""
        cam = ren.GetActiveCamera()
        pos, fp = cam.GetPosition(), cam.GetFocalPoint()
        fwd = _norm(cam.GetDirectionOfProjection())   # camera -> focal point
        right = _norm(_cross(fwd, cam.GetViewUp()))
        vup = _norm(_cross(right, fwd))
        dist = cam.GetDistance()
        if not math.isfinite(dist) or dist <= 0:
            dist = 0.5 * _span
        step = 0.12 * dist
        if key == "up":
            d = vup if shift else fwd
        elif key == "down":
            d = tuple(-c for c in (vup if shift else fwd))
        elif key == "left":
            d = tuple(-c for c in right)
        elif key == "right":
            d = right
        else:
            return False
        cam.SetPosition(*(pos[i] + d[i] * step for i in range(3)))
        cam.SetFocalPoint(*(fp[i] + d[i] * step for i in range(3)))
        session.camera_moved()
        _update_clip()
        return True

    def hide(picked, material):
        """Shift+right-click: hide the clicked volume, or its material if the volume is unknown."""
        if picked and "prototype" in picked:
            session.hide_volume(picked["prototype"])
            if session.panel is not None and session.panel.visible:
                return "\nhidden: tick it under Volumes in the panel to show it again"
        elif material in renderer.material_actors:
            session.hide_material(material)
        else:
            return ""
        return "\nhidden: press v to show it again"

    def on_right(obj, event):
        x, y = iren.GetEventPosition()
        if session.panel is not None and session.panel.contains(x):
            return  # the panel has nothing to identify
        # The renderer's own pick sees instanced copies, cut faces and through
        # see-through surfaces, which VTK's pickers do not.
        picked = renderer.pick(x, y)
        if picked is None:
            pick_txt.SetInput("(nothing under cursor)")
            render()
            return
        wx, wy, wz = picked["position"]
        point = "point  (%.2f, %.2f, %.2f) m" % (wx / _GDML_MM_PER_M, wy / _GDML_MM_PER_M, wz / _GDML_MM_PER_M)
        if not session.picker:
            pick_txt.SetInput(point)  # picker=False: the point only
            render()
            return
        if "prototype" in picked:
            session.note_pick(picked)
        if model is None:
            label = point
            if "name" in picked:
                label += "\n%s\n%s" % (picked["name"], picked["material"])
                if iren.GetShiftKey():
                    label += hide(picked, picked["material"])
            else:
                label += "\n(no model: identify unavailable)"
            pick_txt.SetInput(label)
            render()
            return
        # The pick lands exactly on a surface (a sector boundary). Pass the view
        # ray (camera->point, which continues into the front-most volume) so the
        # direction-aware GetContainingSector returns the clicked volume, not the
        # one just outside that surface.
        cam = ren.GetActiveCamera()
        cpx, cpy, cpz = cam.GetPosition()
        inward = (wx - cpx, wy - cpy, wz - cpz)
        try:
            (gx, gy, gz), name, material, density = _world_to_sector(
                model, wx, wy, wz, inward=inward)
        except Exception as e:
            pick_txt.SetInput("query failed: %s" % e)
            render()
            return
        print("[siren.view] (%.2f, %.2f, %.2f) m -> %s  [%s, rho=%.4g g/cm^3]"
              % (gx, gy, gz, name, material, density))
        pick_txt.SetInput("picked  (%.2f, %.2f, %.2f) m\nvolume    %s\nmaterial  %s\n"
                          "density   %.4g g/cm^3" % (gx, gy, gz, name, material, density))
        if iren.GetShiftKey():
            pick_txt.SetInput(pick_txt.GetInput() + hide(picked, material))
        render()

    def on_key(obj, event):
        key = (iren.GetKeySym() or "").lower()
        changed = True
        if key == "h":
            help_txt.SetVisibility(not help_txt.GetVisibility())
        elif key == "b" and state["bbox"] is not None:
            state["bbox"].SetVisibility(not state["bbox"].GetVisibility())
        elif key == "l" and legend_actor is not None:
            legend_actor.SetVisibility(not legend_actor.GetVisibility())
        elif key == "c" and cutter_actors:
            state["cutters_visible"] = not state["cutters_visible"]
            for a in cutter_actors:
                a.SetVisibility(state["cutters_visible"])
        elif key == "g":
            display.gas_visible = not display.gas_visible
            if display.gas_visible:
                session.request_geometry("gas")
            refresh()
        elif key in ("n", "m"):
            display.step_alpha(0.15 if key == "m" else -0.15)
            refresh()
        elif key == "v":
            session.request_geometry("all")
            display.alpha_override, display.gas_visible = None, True
            session.show_everything()
        elif key == "o":
            w = getattr(viewer, "axesWidget", None)
            if w is not None:
                w.EnabledOff() if w.GetEnabled() else w.EnabledOn()
        elif key == "k":
            session.toggle_plane_widget()
        elif key == "p":
            session.toggle_panel()
        elif key in ("up", "down", "left", "right"):
            changed = navigate(key, bool(iren.GetShiftKey()))
        else:
            changed = False
        if changed:
            render()

    class _SirenInteractorStyle(vtk.vtkInteractorStyleTrackballCamera):
        # Observing RightButtonPressEvent (instead of pyg4ometry's broken
        # MouseInteractorNamePhysicalVolume) both fixes the picker and frees us
        # from its vtkImplicitPolyDataDistance loop; left-drag still orbits.
        def __init__(self):
            self.AddObserver("RightButtonPressEvent", on_right)
            self.AddObserver("KeyPressEvent", on_key)
            if session.panel is not None:
                self.AddObserver("LeftButtonPressEvent", self.left_down)
                self.AddObserver("LeftButtonReleaseEvent", self.left_up)
                self.AddObserver("MouseMoveEvent", self.moved)
                self.AddObserver("MouseWheelForwardEvent", self.wheel_forward)
                self.AddObserver("MouseWheelBackwardEvent", self.wheel_backward)

        # The panel sees the mouse first; the camera gets what it leaves.
        def left_down(self, obj, event):
            if not session.panel.press(*iren.GetEventPosition()):
                self.OnLeftButtonDown()

        def left_up(self, obj, event):
            if not session.panel.release(iren.GetEventPosition()[0]):
                self.OnLeftButtonUp()
                session.view_moved()

        def moved(self, obj, event):
            if not session.panel.move(iren.GetEventPosition()[0]):
                self.OnMouseMove()

        def wheel_forward(self, obj, event):
            if session.panel.wheel(iren.GetEventPosition()[0], 1):
                render()
            else:
                self.OnMouseWheelForward()
                session.view_moved()

        def wheel_backward(self, obj, event):
            if session.panel.wheel(iren.GetEventPosition()[0], -1):
                render()
            else:
                self.OnMouseWheelBackward()
                session.view_moved()

    style = _SirenInteractorStyle()
    style.SetDefaultRenderer(ren)
    iren.SetInteractorStyle(style)
    viewer.interactorStyle = style  # keep a reference so VTK does not GC it
    # Manage clipping ourselves: stop the style's scene-extent reset from
    # overriding the distance-based range, then re-apply it on every camera
    # change (orbit, zoom, fly/pan, reset) and once now for the initial view.
    if near_frac and near_frac > 0:
        style.AutoAdjustCameraClippingRangeOff()
        ren.GetActiveCamera().AddObserver("ModifiedEvent", _update_clip)
        _update_clip()
    state["style"] = style
    return state
