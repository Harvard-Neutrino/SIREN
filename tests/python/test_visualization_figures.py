"""Figures of plane sections: siren.visualization.figures."""
import subprocess
import sys

import numpy as np
import pytest

pytest.importorskip('pyg4ometry')
matplotlib = pytest.importorskip('matplotlib', minversion='3.7')
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

from siren.visualization import figures  # noqa: E402
from siren.visualization._section import area  # noqa: E402

MINUS = '\N{MINUS SIGN}'

GDML = """<?xml version="1.0"?>
<gdml><define/>
<materials>
 <material name="Air" Z="7"><D value="0.0012" unit="g/cm3"/><atom value="14"/></material>
 <material name="Iron0x10b3eff30" Z="26"><D value="7.87" unit="g/cm3"/><atom value="55.85"/></material>
 <material name="Water" Z="8"><D value="1.0" unit="g/cm3"/><atom value="16"/></material>
</materials>
<solids>
 <box name="WorldBox" x="20" y="20" z="20" lunit="m"/>
 <box name="BlockBox" x="4" y="6" z="2" lunit="m"/>
 <box name="CoreBox" x="1" y="2" z="1" lunit="m"/>
</solids>
<structure>
 <volume name="Core"><materialref ref="Water"/><solidref ref="CoreBox"/></volume>
 <volume name="Block"><materialref ref="Iron0x10b3eff30"/><solidref ref="BlockBox"/>
  <physvol name="CorePlaced"><volumeref ref="Core"/></physvol></volume>
 <volume name="World"><materialref ref="Air"/><solidref ref="WorldBox"/>
  <physvol name="BlockPlaced"><volumeref ref="Block"/><position name="p" x="5" y="1" z="0" unit="m"/></physvol></volume>
</structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>
"""
TUBE = '<tube name="CoreBox" rmax="1" z="1" deltaphi="360" aunit="deg" lunit="m"/>'


@pytest.fixture(scope='module')
def gdml(tmp_path_factory):
    path = tmp_path_factory.mktemp('figures') / 'box.gdml'
    path.write_text(GDML)
    return path


@pytest.fixture(scope='module')
def box(gdml):
    return figures.SectionScene(gdml, cache=False, axis_names={'x': 'south'})


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close('all')


def areas(view):
    out = {}
    for piece in view.pieces:
        label = view.scene.looks[piece.instance].label
        out[label] = out.get(label, 0) + area(piece.quads)
    return out


def test_solids_are_filled_and_gas_is_not(box):
    assert areas(box.plan(.1)) == pytest.approx({'Iron': 4 * 6 - 2, 'Water': 2})


def test_points_and_what_is_there(box):
    view = box.plan(.1, up='-x')
    assert view.point((5, 1, .1)) == pytest.approx((1, -5))
    assert view.at((5, 1, .1)) == ('CorePlaced', 'Water')
    assert view.at((6.9, 3.9, .1)) == ('BlockPlaced', 'Iron')
    with pytest.raises(ValueError):
        view.point((1, 2, 3, 4))
    many = view.point([(5, 1, .1), (6, 1, .1), (5, 3, 0)])
    assert many == pytest.approx(np.array([(1, -5), (1, -6), (3, -5)]))
    assert view.point(many).shape == (3, 2)


def test_along_runs_to_the_right(box):
    for vertical in (True, False):
        view = box.along((0, 1, .1), (5, 1, .1), vertical=vertical)
        assert view.point((5, 1, .1)) == pytest.approx((5, 0))
        assert view.at((5, 0))[1] == 'Water'
    assert view.point((0, 2, .1)) == pytest.approx((0, 1))  # seen from above
    assert box.along((0, 0, 0), (3, 4, 0)).point((3, 4, 2)) == pytest.approx((5, 2))
    with pytest.raises(ValueError):
        box.along((0, 0, 0), (0, 0, 1))


def test_ticks_read_in_the_geometry_frame(box):
    _, ax = box.plan(.1, up='-x', window=(-3, 5, -8, -2)).figure()
    assert (ax.get_xlabel(), ax.get_ylabel()) == ('y (m)', 'x, south (m)')
    assert ax.yaxis.get_major_formatter()(-5, None) == '5'
    assert ax.yaxis.get_major_formatter()(5, None) == MINUS + '5'
    view = box.section((5, 1.03, 0), 'x', 'z', window=(-3, 3, -2, 2))
    fig, ax = view.figure()
    fig.canvas.draw()
    assert [t.get_text() for t in ax.get_xticklabels()][1:-1] == [MINUS + '1', '0', '1', '2', '3', '4']
    assert np.abs(ax.get_xticks() - view.point((5, 2, 0))[0]).min() < 1e-9


def test_ticks_tell_meters_apart_at_the_earths_radius():
    fig, ax = plt.subplots()
    ax.set_xlim(-5, 5)
    figures._frame_ticks(ax.xaxis, -1., 6371324.)
    fig.canvas.draw()
    texts = [t.get_text() for t in ax.get_xticklabels()]
    assert len(set(texts)) == len(texts) and '6371324' in texts


def test_presets_choose_colors_sections_and_what_is_shown(gdml):
    def geometry(**presets):
        presets.setdefault('materials', [dict(label='Steel', match=['Iron'], color='#112233')])
        return figures.SectionScene(gdml, presets, cache=False)
    section = dict(label='Mid', origin=[5, 1, .1], normal=[0, 0, 1], up=[0, 1, 0], width=2, height=4)
    g = geometry(hidden_volumes=['Core'], sections=[section])
    assert g.saved('Mid').window == pytest.approx((-1, 1, -2, 2))
    assert g.saved(section).window == g.saved('Mid').window
    assert areas(g.saved('Mid')) == pytest.approx({'Steel': 22})  # an opening, not steel
    with pytest.raises(ValueError, match='Mid'):
        g.saved('Nope')
    g = geometry(volumes=[dict(label='Target', match=['Core'], color='#ff0000')])
    assert set(filter(None, g.looks)) == {('Target', (1, 0, 0)), ('Steel', figures.rgb('#112233'))}
    # In the viewer's density mode the presets' colors are not used.
    g = geometry(volumes=[dict(label='Target', match=['Core'], color='#ff0000')], color_mode='density')
    assert {look.label for look in filter(None, g.looks)} == {'Steel', 'Water'}
    g = geometry(layers=[dict(label='Inside', match=['Core'], shown=False)])
    assert list(areas(g.plan(.1))) == ['Steel']
    g = figures.SectionScene(gdml, dict(hidden_volumes=['Core'], layers=[dict(label='Inside', match=['Core'], shown=False)]),
                         show_hidden=True, cache=False)
    assert areas(g.plan(.1)) == pytest.approx({'Iron': 22, 'Water': 2})


def test_legend_lists_what_the_window_shows(box):
    view = box.plan(.1, window=(6, 7, 3, 4))
    fig, _ = view.figure()
    assert [t.get_text() for t in fig.legends[0].get_texts()] == ['Iron']


def test_colors_by_density_as_in_the_viewer(box):
    from siren.visualization._common import density_color
    looks = {look.label: look.color for look in filter(None, box.looks)}
    assert looks == {'Iron': density_color(7.87, 7.87), 'Water': density_color(1., 7.87)}
    assert looks['Iron'] == pytest.approx((.95, .1425, .1425))  # the densest is red


def test_colors_by_name(gdml):
    colors = figures.name_colors(['Concrete', 'LosAlamosConcrete', 'STEEL', 'Unobtainium', 'Al_foil', 'Steel304',
                                  'Rocket', 'G4_Fe'])
    assert len(set(colors.values())) == 8
    assert colors['Concrete'] == figures.rgb('#cfccc4') and colors['STEEL'] == figures.rgb('#6b86a6')
    assert colors['Al_foil'] == figures.rgb('#b9cbd6')        # aluminum, not oil
    assert colors['Unobtainium'] == figures.rgb('#ff8fb1')    # no family: the first spare color
    assert colors['Rocket'] == figures.rgb('#7fb09a')         # not rock: the second spare color
    assert all(colors[name][2] > colors[name][0] for name in ('Steel304', 'G4_Fe'))  # shades of steel blue
    g = figures.SectionScene(gdml, colors='names', cache=False)
    assert {look.label: look.color for look in filter(None, g.looks)} == {
        'Iron': figures.rgb('#6b86a6'), 'Water': figures.rgb('#3d8fe0')}
    with pytest.raises(ValueError, match='colors'):
        figures.SectionScene(gdml, colors='rainbow', cache=False)


def test_refine(tmp_path):
    path = tmp_path / 'tube.gdml'
    path.write_text(GDML.replace('<box name="CoreBox" x="1" y="2" z="1" lunit="m"/>', TUBE))
    rough = figures.SectionScene(path, mesh_slices=12, cache=False)
    fine = figures.SectionScene(path, mesh_slices=12, refine={'Core': 200}, cache=False)
    assert abs(areas(fine.plan(.1))['Water'] - np.pi) < .002 < abs(areas(rough.plan(.1))['Water'] - np.pi)
    with pytest.raises(ValueError, match='Nope'):
        figures.SectionScene(path, refine={'Nope*': 100}, cache=False)


def test_annotations_and_files(box, tmp_path):
    view = box.plan(.1)
    with pytest.raises(ValueError, match='draw'):
        view.label('Core', (5, 1, 0))
    fig, _ = view.figure('Title', 'note', legend='below')
    view.label('Core', (5, 1, 0), (8, 3, 0))
    view.line((0, 0, 0), (5, 1, 0), 'beam')
    view.arrow('y', 'N')
    with pytest.raises(ValueError):
        view.arrow('z', 'up')
    assert figures.save(fig, tmp_path / 'v1.2') == [tmp_path / 'v1.2.png', tmp_path / 'v1.2.pdf']
    assert figures.save([fig, fig], tmp_path / 'all') == [tmp_path / 'all.pdf']
    assert all((tmp_path / name).stat().st_size > 5000 for name in ('v1.2.png', 'v1.2.pdf', 'all.pdf'))
    assert figures.save(fig, tmp_path / 'upper.PDF') == [tmp_path / 'upper.PDF']
    with pytest.raises(ValueError):
        figures.save([fig, fig], tmp_path / 'all.png')
    with pytest.raises(ValueError, match='jpg'):
        figures.save(fig, tmp_path / 'plot.jpg')
    assert not list(tmp_path.glob('plot*'))


def test_tall_section_stays_on_a_page(box):
    fig, _ = box.plan(.1, window=(4, 6, -50, 50)).figure()
    assert fig.get_figheight() < 16


def test_misuse(box):
    with pytest.raises(ValueError, match='nothing'):
        box.plan(8).figure()
    for up in ('north', '--x', (1, 2)):
        with pytest.raises(ValueError):
            box.plan(.1, up=up)
    for normal, up in (('z', 'z'), ('z', '-z'), ((1, 1, 0), (2, 2, 0))):
        with pytest.raises(ValueError, match='along the normal'):
            box.section((0, 0, .1), normal, up)
    with pytest.raises(ValueError, match='window'):
        box.plan(.1, window=(0, 1, 2)).figure()
    with pytest.raises(ValueError, match='window'):
        box.plan(.1, window=(1, -1, 0, 1)).figure()


def test_covered_outlines_and_clipped_areas():
    def square(x0, y0, x1, y1):
        c = np.array([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], dtype=float)
        return np.stack((c, np.roll(c, -1, axis=0)), axis=1)

    def length(s):
        return np.linalg.norm(s[:, 1] - s[:, 0], axis=1).sum()
    wall = square(0, 0, 4, 2)
    assert length(figures.uncovered(wall, [square(1, -1, 2, 1)])) == pytest.approx(11)
    assert length(figures.uncovered(wall, [square(1, -1, 2, 1), square(1.5, -1, 3, 1)])) == pytest.approx(10)
    assert len(figures.uncovered(wall, [square(-1, -1, 5, 3)])) == 0
    assert length(figures.uncovered(wall, [square(9, 9, 10, 10)])) == pytest.approx(12)
    # A line that leaves a cover through its top is cut there.
    upright = np.array([[(1.5, 0.), (1.5, 3.)]])
    assert length(figures.uncovered(upright, [square(1, -1, 2, 1)])) == pytest.approx(2)
    # A slanted strip whose bounding box covers the window that it misses.
    strip = np.array([[(0., 0.), (1., 0.), (11., 10.), (10., 10.)]])
    assert figures.area_inside(strip, (0, 2, 7, 9)) == 0
    assert figures.area_inside(strip, (-1, 12, 0, 5)) == pytest.approx(5)


def test_one_automatic_color_per_label(gdml):
    g = figures.SectionScene(gdml, dict(materials=[dict(label='Metal', match=['Iron', 'Water'])]), cache=False)
    view = g.plan(.1)
    fig, _ = view.figure()
    assert len(set(filter(None, g.looks))) == 1 and len(fig.legends[0].get_texts()) == 1


def test_legend_of_two_geometries(box, gdml):
    other = figures.SectionScene(gdml, dict(materials=[dict(label='New', match=['Water'], color='#ff0000')]), cache=False)
    fig, axes = plt.subplots(1, 2, layout='constrained')
    views = [box.plan(.1), other.plan(.1)]
    for view, ax in zip(views, axes):
        view.draw(ax)
    names = [t.get_text() for t in figures.add_legend(fig, views).get_texts()]
    assert sorted(names) == ['Iron', 'New', 'Water']
    # One view on two axes: what is added goes on the last, or on the axes named.
    views[0].draw(axes[1])
    assert views[0].label('late', (5, 1, 0)).axes is axes[1]
    assert views[0].label('early', (5, 1, 0), ax=axes[0]).axes is axes[0]


def test_own_axis_names_keep_the_frame_ticks(box):
    _, ax = box.plan(.1, up='-x', ylabel='south (m)').figure()
    assert ax.get_ylabel() == 'south (m)' and ax.yaxis.get_major_formatter()(-5, None) == '5'
    _, ax = box.along((5, -5, .1), (5, 5, .1)).figure()
    assert ax.xaxis.get_major_formatter()(2, None) != '-3' and ax.get_ylabel() == 'z (m)'


def test_saved_sections_are_framed_as_in_the_viewer(box):
    row = dict(label='A', origin=[0, 0, .1], normal=[0, 0, 1], up=[0, 1, 0])
    assert box.saved(dict(row, width=10, height=8)).window == pytest.approx((0, 10, -3, 5))
    assert box.saved(dict(row, width=2)).window == pytest.approx((4, 6, 1 - 3.3, 1 + 3.3))


def test_hidden_volumes_match_the_raw_name_as_in_the_viewer(tmp_path):
    path = tmp_path / 'raw.gdml'
    path.write_text(GDML.replace('"Core"', '"Core0x10b3eff30"'))
    def drawn(pattern):
        return areas(figures.SectionScene(path, dict(hidden_volumes=[pattern]), cache=False).plan(.1))
    assert set(drawn('Core0x10b3eff30')) == {'Iron'} and set(drawn('Core')) == {'Iron', 'Water'}


def test_text_stays_in_the_window_and_options_override(box):
    view = box.plan(.1, window=(-9, 9, -9, 9))
    fig, ax = view.figure()
    view.line((-9, 0, 0), (9, 0, 0), 'Beam', lw=2, linestyle='-')
    text = ax.texts[-1]
    assert text.get_text() == 'Beam' and -9 < text.xy[0] < 9
    assert ax.lines[-1].get_linewidth() == 2
    assert view.label('A', (5, 1, 0), size=12, zorder=20, ha='left').get_fontsize() == 12
    with pytest.warns(RuntimeWarning, match='outside'):
        view.label('B', (50, 0, 0))


def test_files_keep_text_as_text(box, tmp_path):
    with plt.rc_context({'svg.fonttype': 'none'}):
        fig, _ = box.plan(.1).figure('My title', 'My note')
        figures.save(fig, tmp_path / 'a.svg')
        figures.save(fig, tmp_path / 'b.svg', vector=True)
    a, b = ((tmp_path / name).read_text() for name in ('a.svg', 'b.svg'))
    assert all(word in a for word in ('My title', 'My note', 'y (m)', 'Iron'))
    assert '<image' in a and '<image' not in b


def test_detector_model(detectors_dir):
    """Overlapping sectors: the one SIREN finds at a point is the one drawn."""
    pytest.importorskip('pyvista')
    from siren.detector import DetectorModel, GeometryPosition
    from siren.math import Vector3D
    model = DetectorModel()
    model.LoadMaterialModel(str(detectors_dir / 'CCM/CCM-v1/materials.dat'))
    model.LoadDetectorModel(str(detectors_dir / 'CCM/CCM-v1/densities.dat'))
    origin = model.DetectorOrigin.get()
    center = np.array((origin.GetX(), origin.GetY(), origin.GetZ())) + (.007, .011, .013)
    view = figures.SectionScene(model, cache=False).section(center, 'z', 'y', window=(-15, 15, -15, 15))
    view.figure()
    in_detector_frame = figures.SectionScene(model, frame='detector', cache=False).section(
        (.007, .011, .013), 'z', 'y', window=(-15, 15, -15, 15))
    differ = 0
    for p in (np.random.default_rng(1).random((200, 2)) - .5) * 30:
        where = GeometryPosition(Vector3D(*(center + (p[0], p[1], 0))))
        sector = model.GetContainingSector(model.GeoPositionToDetPosition(where))
        found = view.at(p)
        differ += found is None or not found[0].startswith(sector.name)
        assert in_detector_frame.at(p) == found
    assert differ <= 4  # facets of round surfaces
    # The detector frame: its origin is at the detector, and the ticks read in it.
    assert in_detector_frame.point((1.007, 2.011, 5)) == pytest.approx((1, 2))
    _, ax = in_detector_frame.figure()
    assert ax.get_xlabel() == 'x (m)' and ax.xaxis.get_major_formatter()(1, None) == '1.007'
    with pytest.raises(ValueError, match='frame'):
        figures.SectionScene(model, frame='lab', cache=False)


def test_exact_sectors_and_covered_outlines_of_a_model(detectors_dir):
    """MINERvA has sectors that GDML holds as boxes, and overlapping levels."""
    pytest.importorskip('pyvista')
    from siren.detector import DetectorModel
    model = DetectorModel()
    model.LoadMaterialModel(str(detectors_dir / 'MINERvA/MINERvA-v1/materials.dat'))
    model.LoadDetectorModel(str(detectors_dir / 'MINERvA/MINERvA-v1/densities.dat'))
    with pytest.warns(RuntimeWarning, match='refine does not change'):
        g = figures.SectionScene(model, refine={'*': 50}, cache=False)
    origin = model.DetectorOrigin.get()
    center = np.array((origin.GetX(), origin.GetY(), origin.GetZ())) + (.0007, .0011, .0013)
    view = g.section(center, 'z', 'y')
    level = {i: row.get('level') for i, row in enumerate(g.scene['instances'])}
    checked = 0
    for index, _, outline in view.pieces:
        for middle in outline.mean(axis=1)[::7]:
            found = view.cut.find(view.cut.to_world(middle * 1000))
            assert found is None or level[found] <= level[index]
            checked += 1
    assert checked > 5
    # A sector cut in its exact shape has a closed outline: every end point joins two segments.
    # Seen from the side these sectors are rectangles, with level tops and bottoms.
    for view in (view, g.section(center, 'x', 'z')):
        exact = [i for i in g._cutter.exact if i in view.cut.outlines]
        assert exact
        for index in exact:
            outline = view.cut.outlines[index]
            _, counts = np.unique(np.round(outline.reshape(-1, 2), 3), axis=0, return_counts=True)
            assert (counts % 2 == 0).all()
    level_segments = [(outline[:, 0, 1] == outline[:, 1, 1]).sum() for outline in map(view.cut.outlines.get, exact)]
    assert min(level_segments) >= 2


def test_command_line(gdml, tmp_path, capsys):
    out = tmp_path / 'cut.png'
    subprocess.run([sys.executable, '-m', 'siren.visualization.figures', str(gdml), '--plan', '.1', '--up=-x',
                    '--output', str(out)], check=True)
    assert out.stat().st_size > 5000
    figures.main([str(gdml), '--normal', '1', '0', '0', '--origin', '5', '1.03', '0', '--up', 'z',
                  '--colors', 'names', '--output', str(tmp_path / 'side.svg')])
    figures.main([str(gdml), '--along', '0', '1', '.1', '9', '1', '.1', '--from-above',
                  '--output', str(tmp_path / 'above.png')])
    assert (tmp_path / 'side.svg').exists() and (tmp_path / 'above.png').exists()
    presets = tmp_path / 'views.json'
    presets.write_text('{"sections": [{"label": "Mid", "origin": [5, 1, 0.1], "normal": [0, 0, 1]}]}')
    capsys.readouterr()
    figures.main(['--presets', str(presets), '--list'])     # needs no GDML file
    assert capsys.readouterr().out == 'Mid\n'
    with pytest.raises(SystemExit):
        figures.main(['--plan', '0'])


def test_vertical_along_y(gdml):
    """A geometry read with y up, as LArSoft writes them: the block is then 6 m high and 2 m long in z."""
    for scene in (figures.SectionScene(gdml, up='y', cache=False),
                  figures.SectionScene(gdml, dict(up=[0, 1, 0]), cache=False)):
        plan = scene.plan(3.5)                      # horizontal: normal to y, above the core
        assert areas(plan) == pytest.approx({'Iron': 4 * 2})
        assert plan.point((5, 9, .5)) == pytest.approx((.5, 5))     # z to the right, x up the page
        _, ax = plan.figure()
        assert (ax.get_xlabel(), ax.get_ylabel()) == ('z (m)', 'x (m)')
        side = scene.along((0, 1, 0), (9, 1, 0))    # vertical: holds y
        assert areas(side) == pytest.approx({'Iron': 4 * 6 - 2, 'Water': 2})
        assert side.point((5, 3, 0)) == pytest.approx((5, 2))
        _, ax = side.figure()
        assert ax.get_ylabel() == 'y (m)' and ax.yaxis.get_major_formatter()(2, None) == '3'
        with pytest.raises(ValueError, match='not vertical'):
            scene.along((0, 0, 0), (0, 5, 0))


def test_span_gives_the_window_in_the_frame(box):
    view = box.plan(.1, up='-x', span={'x': (-2, 8), 'y': (-3, 5)})
    assert view.window == pytest.approx((-3, 5, -8, 2))
    _, ax = view.figure()
    shown = [ax.yaxis.get_major_formatter()(v, None) for v in ax.get_ylim()]
    assert shown == ['8', MINUS + '2']
    assert box.section((5, 1.03, 0), 'x', 'z', span={'z': (-2, 2), 'y': (0, 4)}).window == pytest.approx(
        (-1.03, 2.97, -2, 2))
    for bad in ({'x': (0, 1)}, {'x': (0, 1), 'z': (0, 1)}, {'x': (0, 1), 'y': (0, 1), 'z': (0, 1)}):
        with pytest.raises(ValueError, match='span'):
            box.plan(.1, span=bad)
    with pytest.raises(ValueError, match='span'):
        box.section((0, 0, 0), (1, 1, 0), 'z', span={'x': (0, 1), 'z': (0, 1)})
    with pytest.raises(ValueError, match='not both'):
        box.plan(.1, window=(0, 1, 0, 1), span={'x': (0, 1), 'y': (0, 1)})


def test_gases_are_drawn_on_request(gdml):
    scene = figures.SectionScene(gdml, show_gas=True, cache=False)
    view = scene.plan(.1)
    assert areas(view) == pytest.approx({'Air': 400 - 24, 'Iron': 22, 'Water': 2})
    fig, _ = view.figure()
    assert [t.get_text() for t in fig.legends[0].get_texts()] == ['Iron', 'Water', 'Air']


def test_figures_are_not_pyplots(box):
    before = plt.get_fignums()
    fig, ax = box.plan(.1).figure('Title')
    assert plt.get_fignums() == before
    fig.canvas.draw()
    assert [t.get_text() for t in ax.get_xticklabels()]
