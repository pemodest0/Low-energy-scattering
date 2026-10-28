"""Checks for accordion.py. Run it with either

    python test_accordion.py     (prints a report)
    pytest test_accordion.py     (when pytest is available)

Every check compares against something not computed here: Mathieu
characteristic values (scipy.special, an independent algorithm), a closed form
of Gaussian optics, or a geometric identity. Tolerances sit about twenty times
above what is measured.
"""
import math

import numpy as np
from scipy.special import mathieu_a, mathieu_b

import accordion as acc


# =============================================================================
#  1. Bands: V = s E_R sin^2(kz) is the Mathieu equation with q = s/4
# =============================================================================
def test_bands_at_zero_quasimomentum_match_mathieu():
    """pi-periodic solutions: a_0, b_2, a_2, each shifted by s/2."""
    for s in (2.0, 10.0, 30.0, 80.0):
        q = s / 4
        exact = np.array([mathieu_a(0, q), mathieu_b(2, q), mathieu_a(2, q)]) + s / 2
        assert np.max(np.abs(acc.band_energies(s, 0.0) - exact)) < 5e-12, s


def test_bands_at_the_zone_edge_match_mathieu():
    """2 pi-periodic solutions: the lowest three of a_1, b_1, a_3, b_3."""
    for s in (2.0, 10.0, 30.0, 80.0):
        q = s / 4
        exact = np.sort([mathieu_a(1, q), mathieu_b(1, q), mathieu_a(3, q), mathieu_b(3, q)])[:3] + s / 2
        assert np.max(np.abs(acc.band_energies(s, 1.0) - exact)) < 5e-12, s


def test_single_site_lands_on_the_band_bottom_in_a_deep_lattice():
    """Two different methods (walls and finite differences against plane
    waves) agree once tunnelling is negligible; measured 3e-6 at s = 100."""
    E, R, I4, z, u = acc.single_site(100.0)
    assert abs(E - acc.band_energies(100.0, 0.0, how_many=1)[0]) < 6e-5
    assert 0.0 < R < 1.0


# =============================================================================
#  2. Light: the sign of the polarizability is the sign of the detuning
# =============================================================================
def test_polarizability_sign_follows_detuning():
    assert acc.polarizability(1064e-9) > 0       # red of both D lines
    assert acc.polarizability(532e-9) < 0        # blue of both D lines


def test_blue_lattice_gives_no_envelope_confinement():
    env, zp = acc.plane_omega2(1e-29, 100e-6, 2 * math.pi * 5e3, red=False)
    assert env == 0.0 and zp < 0.0


# =============================================================================
#  3. Gaussian beam: ABCD propagation against the thin-lens closed form
# =============================================================================
def test_abcd_matches_thin_lens_closed_form():
    lam = 1064e-9
    for w0, d1, f in ((1e-3, 0.3, 0.1), (0.5e-3, 0.05, 0.2), (2e-3, 1.0, 0.3)):
        path = acc.propagate(acc.gaussian_q(w0, lam), [("space", d1), ("lens", f)], lam)
        lens = path["lenses"][0]
        w_new, z_new = acc.thin_lens_waist(w0, lam, d1, f)
        assert abs(lens["waist"] / w_new - 1) < 1e-12
        assert abs((lens["waist_at"] - d1) / z_new - 1) < 1e-12


def test_free_space_radius_matches_w_of_z():
    """w(z) = w0 sqrt(1 + (z/z_R)^2) along a plain stretch."""
    lam, w0 = 532e-9, 40e-6
    path = acc.propagate(acc.gaussian_q(w0, lam), [("space", 0.05)], lam)
    zR = math.pi * w0 ** 2 / lam
    exact = w0 * np.sqrt(1 + (path["z"] / zR) ** 2)
    assert np.max(np.abs(path["w"] / exact - 1)) < 1e-12


# =============================================================================
#  4. Geometry: separation at the lens -> angle -> period
# =============================================================================
def test_accordion_period_from_separation():
    """d = lam sqrt(sep^2 + 4 f^2) / (2 sep), from sin(theta/2) = sep / sqrt(sep^2 + 4 f^2)."""
    lam, f = 532e-9, 0.1
    for sep in (2e-3, 5e-3, 20e-3):
        d, _, _ = acc.lattice(lam, acc.accordion_angle(sep, f))
        assert abs(d / (lam * math.sqrt(sep ** 2 + 4 * f ** 2) / (2 * sep)) - 1) < 1e-12


# =============================================================================
#  Plain runner, so no extra tool is needed
# =============================================================================
if __name__ == "__main__":
    checks = [(k, globals()[k]) for k in sorted(dir()) if k.startswith("test_")]
    failed = 0
    for name, check in checks:
        try:
            check()
            print("  ok    ", name)
        except AssertionError as problem:
            failed += 1
            print("  FAILED", name, "->", problem)
    print()
    print(len(checks) - failed, "of", len(checks), "checks passed")
