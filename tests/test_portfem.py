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
