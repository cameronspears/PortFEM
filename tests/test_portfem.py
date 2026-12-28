import warnings
import numpy as np
import pytest
import portfem as P

warnings.filterwarnings('ignore')

@pytest.mark.parametrize('flanged', [True, False])
def test_tube_matches_exact(flanged):
    r = P.tube_case(flanged)
    assert abs(r['err_pct']) < 0.2, r

def test_straight_port_end_correction_is_textbook():
    # flanged outer end (0.82 a) + unflanged inner end (0.61 a) = 1.43 a for a plain tube
    r = P.tune(P.Port(50, 150), P.Box(20, panel_mm=18))
    assert abs(r['end_correction_per_radius']/1.435-1) < 0.03, r

def test_length_for_hits_target():
    r = P.length_for(45.0, P.Port(40, 250, flare_mm=10), P.Box(10))
    assert abs(r['fb_hz']-45.0) < 0.01, r

def test_existing_cabinet_matches_straight_tube_volume():
    cabinet = P.Cabinet(8, depth_mm=250, min_gap_mm=60, panel_mm=15)
    r = P.length_for(50, P.Port(40, 150), cabinet)
    # A 40 mm bore with 2 mm walls displaces a cylinder of radius 22 mm inside the panel.
    inside = r['length_mm'] - 15
    displaced = np.pi * 22**2 * inside / 1e6
    assert r['port_volume_l'] == pytest.approx(displaced, abs=0.0001)
    assert r['net_volume_l'] == pytest.approx(8-displaced, abs=0.0001)
    assert r['gap_mm'] == pytest.approx(250-inside)
    box = P.Box(8-displaced, panel_mm=15, clearance_mm=250-inside)
    assert P.tune(P.Port(40, r['length_mm']), box)['fb_hz'] == pytest.approx(50, abs=0.01)

def test_fit_rejects_a_cut_that_would_leave_too_little_room(capsys):
    from portfem.__main__ import main
    with pytest.raises(SystemExit) as err:
        main('fit --before-port 8 --depth 204 --min-gap 60 --panel 15 -d 40 --fb 50 --json'.split())
    assert err.value.code == 2
    output = capsys.readouterr()
    assert not output.out
    assert '159 mm' in output.err and '60 mm gap' in output.err

def test_fit_keeps_the_cabinet_fixed_when_the_flares_change():
    cabinet = P.Cabinet(8, depth_mm=250, min_gap_mm=60, panel_mm=15)
    straight = P.geometry(P.Port(40, 150), cabinet)
    flare = P.geometry(P.Port(40, 150, flare_in_mm=10), cabinet)
    assert straight['Rb'] == flare['Rb']
    assert straight['piston_x'] == flare['piston_x']
    assert straight['vnet_m3'] > flare['vnet_m3']
    with pytest.raises(ValueError, match='shortest port'):
        P.length_for(50, P.Port(40, 150, flare_mm=15), P.Cabinet(8, 70, 60))
