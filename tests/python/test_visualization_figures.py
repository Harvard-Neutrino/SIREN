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
    return figures.Geometry(gdml, cache=False, axis_names={'x': 'south'})


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close('all')


def areas(view):
    out = {}
    for index, quads, _ in view.pieces:
        label = view.geometry.looks[index][0]
        out[label] = out.get(label, 0) + area(quads)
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
    view = box.section((5, 1.03, 0), 'x', 'z', window=(-3, 3, -2, 2))
    fig, ax = view.figure()
    fig.canvas.draw()
    assert [t.get_text() for t in ax.get_xticklabels()][1:-1] == ['-1', '0', '1', '2', '3', '4']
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
        return figures.Geometry(gdml, presets, cache=False)
    section = dict(label='Mid', origin=[5, 1, .1], normal=[0, 0, 1], up=[0, 1, 0], width=2, height=4)
    g = geometry(hidden_volumes=['Core'], sections=[section])
    assert g.saved('Mid').window == pytest.approx((-1, 1, -2, 2))
    assert g.saved(section).window == g.saved('Mid').window
    assert areas(g.saved('Mid')) == pytest.approx({'Steel': 22})  # an opening, not steel
    with pytest.raises(ValueError, match='Mid'):
        g.saved('Nope')
    g = geometry(volumes=[dict(label='Target', match=['Core'], color='#ff0000')])
    assert set(filter(None, g.looks)) == {('Target', (1, 0, 0)), ('Steel', figures.rgb('#112233'))}
    g = geometry(layers=[dict(label='Inside', match=['Core'], shown=False)])
    assert list(areas(g.plan(.1))) == ['Steel']
    g = figures.Geometry(gdml, dict(hidden_volumes=['Core'], layers=[dict(label='Inside', match=['Core'], shown=False)]),
                         show_hidden=True, cache=False)
    assert areas(g.plan(.1)) == pytest.approx({'Iron': 22, 'Water': 2})


def test_legend_lists_what_the_window_shows(box):
    view = box.plan(.1, window=(6, 7, 3, 4))
    fig, _ = view.figure()
    assert [t.get_text() for t in fig.legends[0].get_texts()] == ['Iron']


def test_automatic_colors():
    colors = figures.automatic_colors(['Concrete', 'LosAlamosConcrete', 'STEEL', 'Unobtainium'])
    assert len(set(colors.values())) == 4
    assert colors['Concrete'] == figures.rgb('#cfccc4') and colors['STEEL'] == figures.rgb('#6b86a6')


def test_refine(tmp_path):
    path = tmp_path / 'tube.gdml'
    path.write_text(GDML.replace('<box name="CoreBox" x="1" y="2" z="1" lunit="m"/>', TUBE))
    rough = figures.Geometry(path, mesh_slices=12, cache=False)
    fine = figures.Geometry(path, mesh_slices=12, refine={'Core': 200}, cache=False)
    assert abs(areas(fine.plan(.1))['Water'] - np.pi) < .002 < abs(areas(rough.plan(.1))['Water'] - np.pi)
    with pytest.raises(ValueError, match='Nope'):
        figures.Geometry(path, refine={'Nope*': 100}, cache=False)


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
    with pytest.raises(ValueError):
        figures.save([fig, fig], tmp_path / 'all.png')


def test_tall_section_stays_on_a_page(box):
    fig, _ = box.plan(.1, window=(4, 6, -50, 50)).figure()
    assert fig.get_figheight() < 16


def test_misuse(box):
    with pytest.raises(ValueError, match='nothing'):
        box.plan(8).figure()
    for up in ('north', '--x', (1, 2)):
        with pytest.raises(ValueError):
            box.plan(.1, up=up)
    with pytest.raises(ValueError, match='window'):
        box.plan(.1, window=(1, -1, 0, 1)).figure()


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
    view = figures.Geometry(model, cache=False).section(center, 'z', 'y', window=(-15, 15, -15, 15))
    view.figure()
    differ = 0
    for p in (np.random.default_rng(1).random((200, 2)) - .5) * 30:
        where = GeometryPosition(Vector3D(*(center + (p[0], p[1], 0))))
        sector = model.GetContainingSector(model.GeoPositionToDetPosition(where))
        found = view.at(p)
        differ += found is None or not found[0].startswith(sector.name)
    assert differ <= 4  # facets of round surfaces


def test_command_line(gdml, tmp_path):
    out = tmp_path / 'cut.png'
    subprocess.run([sys.executable, '-m', 'siren.visualization.figures', str(gdml), '--plan', '.1', '--up=-x',
                    '--output', str(out)], check=True)
    assert out.stat().st_size > 5000
