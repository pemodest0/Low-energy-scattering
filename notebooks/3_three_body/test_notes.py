"""Every checkable statement of L. Madeira's notes "From the Three-Body Schrodinger Equation to an Efimov
Trimer Solver" (22 November 2026), recomputed. One line per statement: where it is in the notes, what it
says, the value printed there, ours, the tolerance, and ok/FAILED.

Tolerances: a printed number is checked to half a unit of its last digit. Energies found by a bisection of
width 1e-10 in t = ln(kappa) carry a relative uncertainty of about 1e-10 (Eq. 6.4), so for those the
tolerance is the larger of the two.
Units: hbar = m = kappa_* = 1, so B = kappa^2 and B_* = 1.

    python test_notes.py
"""
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import bisect
import stm

ROWS = []


def check(where, claim, notes, ours, tol):
    ok = bool(abs(ours - notes) <= tol)
    ROWS.append(dict(where=where, claim=claim, notes=notes, ours=float(ours), tol=tol, ok=ok))
    print(f"{'ok    ' if ok else 'FAILED'} {where:14s} {claim:62s} notes {notes:<16.10g} ours {ours:<18.12g}")


def holds(where, claim, value, bound):
    """A statement of the form 'value is below bound' (or a difference that must vanish)."""
    ok = bool(value <= bound)
    ROWS.append(dict(where=where, claim=claim, notes=None, ours=float(value), tol=bound, ok=ok))
    print(f"{'ok    ' if ok else 'FAILED'} {where:14s} {claim:62s} {value:.2e} <= {bound:.1e}")


def half_digit(x, digits):
    """Half a unit of the last of `digits` significant digits of x."""
    return 0.5 * 10.0 ** (math.floor(math.log10(abs(x))) - digits + 1)


def energy_tol(x, digits):
    return max(half_digit(x, digits), 2e-10 * abs(x))


# ---- Section 2: the derivation -------------------------------------------------------------------------
D, r = 1.7, 0.35
G = quad(lambda k: k / (k**2 + D**2), 0, np.inf, weight="sin", wvar=r)[0] / (2 * math.pi**2 * r)   # Eq. (2.20)
holds("Eq. (2.28)", "Green function: int d3k e^{ikr}/(k^2+D^2) = e^{-Dr}/(4 pi r)",
      abs(G / (math.exp(-D * r) / (4 * math.pi * r)) - 1), 1e-10)
A, pq = 3.0, 1.2
holds("Eq. (2.48)", "angular integral int dx/(A+pqx) = ln[(A+pq)/(A-pq)]/(pq)",
      abs(quad(lambda x: 1 / (A + pq * x), -1, 1)[0] - math.log((A + pq) / (A - pq)) / pq), 1e-13)
p, q, B = 0.2, 0.1, 1.0
A = p**2 + q**2 + B
holds("Eq. (2.55)", "kernel series 1/A (1 + p^2q^2/3A^2 + p^4q^4/5A^4) at small pq/A",
      abs(stm.kernel(p, q, B) / ((1 + p**2 * q**2 / (3 * A**2) + p**4 * q**4 / (5 * A**4)) / A) - 1), 1e-10)
holds("Eqs. (2.56-57)", "K_ex(0,q) = 1/(q^2+B), K_ex(p,0) = 1/(p^2+B), K_ex(0,0) = 1/B",
      max(abs(stm.kernel(0.0, 2.0, B) * 5.0 - 1), abs(stm.kernel(3.0, 0.0, 0.5) * 9.5 - 1),
          abs(stm.kernel(0.0, 0.0, 0.25) * 0.25 - 1)), 1e-15)
holds("Sec. 2.5", "K_ex(p,q) = K_ex(q,p)",
      max(abs(stm.kernel(x, y, b) - stm.kernel(y, x, b)) for x, y, b in [(0.3, 2.0, 1.0), (1e-6, 50.0, 1.0), (7.0, 7.5, 0.01)]), 0.0)

# ---- Section 3: why a three-body input is needed --------------------------------------------------------
lr = lambda x: math.log((1 + x + x * x) / (1 - x + x * x))
holds("Eqs. (3.12), (3.16)", "ln[(1+x+x^2)/(1-x+x^2)] -> 2x at small x and 2/x at large x",
      max(abs(lr(1e-4) / 2e-4 - 1), abs(lr(1e4) / 2e-4 - 1)), 1e-7)
Q = lambda s, th: quad(lambda x: x**s / (x * x + 2 * x * math.cos(th) + 1), 0, np.inf, limit=200)[0]
holds("Eq. (3.33)", "Q(s,theta) = pi sin(s theta)/(sin theta sin(pi s)), s = 0.4, theta = 1.1",
      abs(Q(0.4, 1.1) / (math.pi * math.sin(0.44) / (math.sin(1.1) * math.sin(0.4 * math.pi))) - 1), 1e-8)
holds("Eq. (3.33)", "Q(0,theta) = theta/sin(theta), theta = 1.1", abs(Q(0.0, 1.1) / (1.1 / math.sin(1.1)) - 1), 1e-8)
J = lambda s: quad(lambda x: x**(s - 1) * lr(x), 0, np.inf, limit=200)[0]
holds("Eq. (3.36)", "J(s) = 2 pi sin(pi s/6)/(s cos(pi s/2)), s = 0.5",
      abs(J(0.5) / (2 * math.pi * math.sin(math.pi / 12) / (0.5 * math.cos(math.pi / 4))) - 1), 1e-8)
check("Sec. 3.2", "J(0) = pi^2/3", math.pi**2 / 3, J(0.0), 1e-8)
g = lambda y: y * math.cosh(math.pi * y / 2) - 8 / math.sqrt(3) * math.sinh(math.pi * y / 6)       # Eq. (3.40)
s0 = bisect(g, 0.5, 1.5, xtol=1e-15)
check("Eq. (3.39)", "s0, bisection of g(y) on [0.5, 1.5]", 1.006237825103, s0, half_digit(1.006237825103, 13))
Js0 = quad(lambda x: math.cos(s0 * math.log(x)) / x * lr(x), 0, np.inf, limit=400)[0]
check("Eq. (3.7)", "4 J(i s0) / (sqrt 3 pi) = 1", 1.0, 4 * Js0 / (math.sqrt(3) * math.pi), 1e-8)
lam0 = math.exp(math.pi / s0)
check("Eq. (3.52)", "lambda_0 = exp(pi/s0)", 22.694382595, lam0, half_digit(22.694382595, 11))
check("Eq. (3.52)", "lambda_0^2", 515.035001385, lam0**2, half_digit(515.035001385, 12))


# ---- Section 4: the numerical method --------------------------------------------------------------------
def legendre_pair(N, z):
    """P_N(z), P_{N-1}(z) by the recurrence (4.10), Listing 1."""
    cur, prev = 1.0, 0.0
    for j in range(1, N + 1):
        cur, prev = ((2 * j - 1) * z * cur - (j - 1) * prev) / j, cur
    return cur, prev


def gauss_legendre(N):
    """Nodes and weights by Newton's method from the start (4.13), Eqs. (4.8), (4.11), (4.12)."""
    z = np.cos(math.pi * (np.arange(1, N + 1) - 0.25) / (N + 0.5))
    for _ in range(100):
        P, P1 = legendre_pair(N, z)
        dz = P / (N * (z * P - P1) / (z * z - 1))
        z = z - dz
        if np.max(np.abs(dz)) < 1e-15:
            break
    P, P1 = legendre_pair(N, z)
    return z[::-1], (2 / ((1 - z * z) * (N * (z * P - P1) / (z * z - 1)) ** 2))[::-1]


z2, W2 = gauss_legendre(2)
holds("Eq. (4.9)", "N = 2: nodes -+1/sqrt 3, weights 1", max(np.max(np.abs(z2 - [-3**-0.5, 3**-0.5])), np.max(np.abs(W2 - 1))), 1e-15)
holds("Eq. (4.10)", "recurrence gives P_3 = (5z^3 - 3z)/2", abs(legendre_pair(3, 0.3)[0] - (5 * 0.027 - 0.9) / 2), 1e-16)
zN, WN = gauss_legendre(240)
check("Eq. (4.14)", "N = 240: sum of weights", 2.0, WN.sum(), 1e-13)
holds("Sec. 4.2", "N = 240: all weights positive (minus the smallest weight)", -WN.min(), 0.0)
zl, Wl = np.polynomial.legendre.leggauss(240)
holds("Sec. 4.2", "hand-written rule = library rule, N = 240", max(np.max(np.abs(zN - zl)), np.max(np.abs(WN - Wl))), 1e-13)
z5, W5 = gauss_legendre(5)
holds("Sec. 4.2", "odd N: central node 0, nodes and weights symmetric", max(abs(z5[2]), np.max(np.abs(z5 + z5[::-1])), np.max(np.abs(W5 - W5[::-1]))), 1e-15)
holds("Sec. 4.2", "exact for degree 2N-1 = 9 (N = 5): int z^8 dz = 2/9", abs(W5 @ z5**8 - 2 / 9), 1e-15)
holds("Sec. 4.2", "not exact for degree 2N = 10 (1e-6 minus the error of int z^10)", -abs(W5 @ z5**10 - 2 / 11) + 1e-6, 0.0)

p, w = stm.grid(240, 1e-9, 100.0)
holds("Eq. (5.1)", "sum w_i / p_i = ln(Lambda/p_min) (exact in t)", abs((w / p).sum() / math.log(1e11) - 1), 1e-13)
holds("Eq. (5.1)", "sum w_i = Lambda - p_min", abs(w.sum() / (100 - 1e-9) - 1), 1e-12)
holds("Eq. (5.1)", "sum w_i p_i^2 = (Lambda^3 - p_min^3)/3", abs((w * p**2).sum() / (1e6 / 3) - 1), 1e-12)
holds("Eq. (5.2)", "K_ex(p,p) = ln[(3p^2+B)/(p^2+B)]/(2p^2)",
      max(abs(stm.kernel(x, x, 2.0) / (math.log1p(2 * x * x / (x * x + 2.0)) / (2 * x * x)) - 1) for x in (1e-2, 0.3, 1.0, 25.0)), 1e-13)

S, v = stm.matrix(p, w, 0.37, 100.0, 0.5)
holds("Eq. (4.21)", "S is symmetric", float(np.max(np.abs(S - S.T))), 0.0)
pp, ww = stm.grid(30, 1e-3, 20.0)
Dp = np.sqrt(0.75 * pp**2 + 0.37)
K = stm.kernel(pp[:, None], pp[None, :], 0.37) + 0.5 / 400
M = 4 / math.pi * K * (ww * pp**2)[None, :] / Dp[:, None]                                    # Eq. (4.18)
eM = np.sort(np.linalg.eigvals(M).real)[::-1]
eS = stm.eigenvalues(pp, ww, 0.37, 20.0, 0.5)
holds("Eq. (4.23)", "M (not symmetric) and S = R M R^-1 have the same eigenvalues", float(np.max(np.abs(eM - eS))), 1e-12)
Amat = 4 / math.pi * np.sqrt(ww * pp**2)[:, None] * K * np.sqrt(ww * pp**2)[None, :]          # Eq. (4.24)
holds("Eq. (4.25)", "S = D^-1/2 A D^-1/2", float(np.max(np.abs(Amat / np.sqrt(np.outer(Dp, Dp)) - stm.matrix(pp, ww, 0.37, 20.0, 0.5)[0]))), 1e-14)

S0m, v = stm.matrix(p, w, 1.0, 100.0, 0.0)
x = np.linalg.solve(np.eye(240) - S0m, v)
H = math.pi * 100.0**2 / (4 * (v @ x))
SH = stm.matrix(p, w, 1.0, 100.0, H)[0]
holds("Eq. (4.46)", "S(H) x = x after calibration (relative)", float(np.linalg.norm(SH @ x - x) / np.linalg.norm(x)), 1e-12)
check("Eq. (4.52)", "series remainder bound z^8/(9(1-z^2)) at z = 1e-3", 1.11e-25, 1e-24 / (9 * (1 - 1e-6)), half_digit(1.11e-25, 3))
zz = 1e-3
holds("Sec. 4.7", "series and logarithm agree at the switch z = 1e-3 (relative)",
      abs((1 + zz**2 / 3 + zz**4 / 5 + zz**6 / 7) / (0.5 * math.log1p(2 * zz / (1 - zz)) / zz) - 1), 1e-15)
# Eq. (4.54): the part 0 < q < p_min of the integral, for a regular chi (chi = 1), is p_min^3/3 K(p, 0)
pm = 1e-3
omitted = quad(lambda y: y * y * stm.kernel(0.5, y, 1.0), 0, pm)[0]
holds("Eq. (4.54)", "omitted interval = p_min^3/3 K_ex(p,0) + o(p_min^3), p_min = 1e-3",
      abs(omitted / (pm**3 / 3 * stm.kernel(0.5, 0.0, 1.0)) - 1), 1e-5)

# ---- Section 5: the program -----------------------------------------------------------------------------
check("Sec. 5.6", "kappa_1/kappa_* = exp(-pi/s0)", 0.0441, math.exp(-math.pi / s0), half_digit(0.0441, 3))
check("Sec. 5.6", "kappa_2/kappa_*", 0.00194, math.exp(-2 * math.pi / s0), half_digit(0.00194, 3))
holds("Sec. 5.6", "kappa_3 lies below the window 1e-3 (kappa_3 - 1e-3)", math.exp(-3 * math.pi / s0) - 1e-3, 0.0)


def spectrum(N, p_min, cutoff, kappa_min, kappa_max=2.0):
    p, w = stm.grid(N, p_min, cutoff)
    H, res = stm.calibrate(p, w, cutoff)
    return H, res, stm.bound_states(p, w, cutoff, H, kappa_min, kappa_max, xtol=1e-10)


H0, res0, B = spectrum(240, 1e-9, 100.0, 1e-3)
check("Sec. 5.6", "states in the window 1e-3 < kappa < 2 (reference + 2)", 3, len(B), 0)
# ---- Section 6: the benchmarks --------------------------------------------------------------------------
check("Table 1", "B_0/B_* (fitted, comes back from the search)", 1.0, B[0], energy_tol(1.0, 10))
check("Table 1", "B_1/B_*", 1.941416635e-3, B[1], energy_tol(1.941416635e-3, 10))
check("Table 1", "B_2/B_*", 3.769484100e-6, B[2], energy_tol(3.769484100e-6, 10))
err = stm.errors(B)
check("Table 1", "error of n = 1 (%)", 0.010248, err[1], half_digit(0.010248, 5))
check("Table 1", "error of n = 2 (%)", 0.010268, err[2], half_digit(0.010268, 5))
check("Table 1", "universal B_1/B_*", 1.941615613e-3, stm.universal(1), half_digit(1.941615613e-3, 10))
check("Table 1", "universal B_2/B_*", 3.769871189e-6, stm.universal(2), half_digit(3.769871189e-6, 10))
check("Sec. 6.1", "B_0/B_1 at Lambda = 100", 515.087788, B[0] / B[1], energy_tol(515.087788, 9))
check("Sec. 6.1", "B_1 below universal (%)", 0.01025, 100 * (1 - B[1] / stm.universal(1)), half_digit(0.01025, 4))
check("Sec. 6.4", "H at Lambda = 100", 0.2296002617, H0, half_digit(0.2296002617, 10))
_, _, B400 = spectrum(240, 1e-9, 400.0, 1e-2)
check("Sec. 6.1", "B_0/B_1 at Lambda = 400", 515.037049, B400[0] / B400[1], energy_tol(515.037049, 9))
check("Sec. 6.3", "deviation of B_0/B_1 from lambda_0^2 at Lambda = 100 (%)", 0.01025,
      100 * (B[0] / B[1] / lam0**2 - 1), half_digit(0.01025, 4))
check("Sec. 6.3", "the same at Lambda = 400 (%)", 0.000398, 100 * (B400[0] / B400[1] / lam0**2 - 1), half_digit(0.000398, 3))

runs = {}
for N, pmin in [(240, 1e-9), (400, 1e-14), (560, 1e-14), (400, 1e-16)]:
    runs[(N, pmin)] = spectrum(N, pmin, 100.0, 1.0001 * pmin)[2]
errs = {k: stm.errors(b) for k, b in runs.items()}
for N, pmin, n, val in [(240, 1e-9, 5, 0.010282), (240, 1e-9, 6, 0.173015), (400, 1e-14, 9, 0.010530),
                        (400, 1e-14, 10, 2.902990), (560, 1e-14, 10, 2.902990), (400, 1e-16, 10, 0.010271)]:
    check("Table 2", f"error of n = {n}, N = {N}, p_min = {pmin:.0e} (%)", val, errs[(N, pmin)][n], half_digit(val, 5))
within = lambda e: sum(1 for x in e[1:] if x < 1)
check("Sec. 6.2", "shallower states within 1%, N = 240, p_min = 1e-9", 6, within(errs[(240, 1e-9)]), 0)
check("Sec. 6.2", "shallower states within 1%, N = 400, p_min = 1e-14", 9, within(errs[(400, 1e-14)]), 0)
holds("Sec. 6.2", "at least 10 within 1%, N = 400, p_min = 1e-16 (10 - count)", 10 - within(errs[(400, 1e-16)]), 0)
check("Sec. 6.3", "error reduction for state 10 when p_min 1e-14 -> 1e-16", 283,
      errs[(400, 1e-14)][10] / errs[(400, 1e-16)][10], 0.5)
k10 = math.exp(-10 * math.pi / s0)
check("Eq. (6.3)", "kappa_10/kappa_*", 2.75941e-14, k10, half_digit(2.75941e-14, 6))
check("Sec. 6.3", "p_min/kappa_10 at p_min = 1e-14", 0.362, 1e-14 / k10, half_digit(0.362, 3))
check("Sec. 6.3", "p_min/kappa_10 at p_min = 1e-16", 0.00362, 1e-16 / k10, half_digit(0.00362, 3))

check("Eq. (6.5)", "lambda_0", 22.69438, lam0, half_digit(22.69438, 7))
check("Eq. (6.5)", "period in ln(Lambda): pi/s0", 3.12212, math.pi / s0, half_digit(3.12212, 6))
for k, val in [(1, 0.2296488101), (2, 0.2296489044)]:
    check("Sec. 6.4", f"H at Lambda = 100 lambda_0^{k}", val, stm.calibrate(*stm.grid(240, 1e-9, 100 * lam0**k), 100 * lam0**k)[0],
          half_digit(val, 10))
check("Sec. 6.4", "Lambda = 100 lambda_0", 2269.43826, 100 * lam0, half_digit(2269.43826, 9))
check("Sec. 6.4", "Lambda = 100 lambda_0^2", 51503.50014, 100 * lam0**2, half_digit(51503.50014, 10))
cutoffs = 100 * lam0 ** np.linspace(0, 3, 121)
sweep = [stm.calibrate(*stm.grid(240, 1e-9, c), c) for c in cutoffs]
# the notes give "below 2.4e-15": rounding, so machine dependent; checked against 20 machine epsilons
holds("Sec. 6.4", "largest |lambda - 1| over the 121 cutoffs of Fig. 7 (notes 2.4e-15)", max(r for _, r in sweep),
      20 * np.finfo(float).eps)
Hs = np.array([h for h, _ in sweep])
poles = np.log(cutoffs[1:][np.diff(Hs) > 0] / 100) / math.log(lam0)    # H jumps up only across a pole
holds("Fig. 7", "poles one period apart: max |spacing - 1| (121-point resolution 0.025)",
      float(np.max(np.abs(np.diff(poles) - 1))), 0.025)
worst = 0.0
for c in (1e2, 1e4, 1e6):
    Ha, Hb, Hc = (stm.calibrate(*stm.grid(N, pm, c), c)[0] for N, pm in [(240, 1e-9), (360, 1e-9), (360, 1e-11)])
    worst = max(worst, abs(Hb - Ha), abs(Hc - Hb))
holds("Sec. 6.4", "H changes under N 240 -> 360, p_min 1e-9 -> 1e-11 (Lambda = 1e2, 1e4, 1e6)", worst, 1e-12)


# ---- Section 7: finite scattering length (notes of 22 November 2026) ------------------------------------
p, w = stm.grid(240, 1e-13, 400.0)
H7, _ = stm.calibrate(p, w, 400.0)
check("Sec. 7.5", "H at N = 240, Lambda = 400, p_min = 1e-13", -1.8848984489, H7, half_digit(1.8848984489, 11))
holds("Sec. 7.4", "Listing 6 at gamma = 0 equals Listing 2", float(np.max(np.abs(
      stm.matrix_finite_a(p, w, 0.7, 400.0, H7, 0.0) - stm.matrix(p, w, 0.49, 400.0, H7)[0]))), 1e-15)
for n, g, Bn, dig, Bth in [(0, -0.310003261473, 0.42635214, 8, 0.0), (0, 0.228286633563, 1.52240983, 9, 0.05211479),
                           (1, -0.0136402277891, 0.0008274280, 7, 0.0), (1, 0.0, 0.0019416079, 8, 0.0),
                           (1, 0.0103633530637, 0.0029915206, 8, 0.0001073991)]:
    sx = math.sqrt(Bn - (g * g if g > 0 else 0))
    b, db = min(stm.states_finite_a(p, w, 400.0, H7, g, sx / 2, 2 * sx, xtol=1e-12), key=lambda r: abs(r[0] - Bn))
    check("Table 3", f"B/B_*, n = {n}, gamma = {g:+.6f}", Bn, b, energy_tol(Bn, dig))
    if Bth:
        check("Table 3", f"B_th/B_* = gamma^2, gamma = {g:+.6f}", Bth, g * g, half_digit(Bth, 7))
for B0 in (1.0, 0.0019416079):
    near = [stm.states_finite_a(p, w, 400.0, H7, g, B0**0.5 / 1.5, 1.5 * B0**0.5, xtol=1e-13)[0][0] for g in (-1e-9, 1e-9)]
    holds("Sec. 7.5", f"gamma -> 0 from both sides recovers B = {B0} (relative)", max(abs(b / B0 - 1) for b in near), 1e-6)

print(f"\n{sum(r['ok'] for r in ROWS)} of {len(ROWS)} statements reproduced")


# ---- The Julia twin: python test_notes.py --julia --------------------------------------------------------
# stm.jl rebuilds the same numbers with its own Gauss-Legendre rule and Brent's method; every one must agree
# with stm.py to 1e-9 relative (roots are located to 1e-12 in ln kappa, so energies carry ~2e-12), except
# the recombination rate, 1e-6.

def python_reference():
    out = {}
    p, w = stm.grid(240, 1e-9, 100.0)
    out["grid_sum_w"] = w.sum()
    H, _ = stm.calibrate(p, w, 100.0)
    out["H_100"] = H
    B = stm.bound_states(p, w, 100.0, H, 1e-3, 2.0, xtol=1e-12)
    out["B1_100"], out["B2_100"] = B[1], B[2]
    k1 = math.sqrt(B[1])
    out["a_minus_1"] = stm.a_minus(lambda ia: stm.matrix(p, w, 0.0, 100.0, H, ia)[0], k1) * k1
    out["a_star_1"] = stm.a_star(p, w, 100.0, H, k1) * k1
    out["dlam_dre"], out["dlam_dH"] = stm.first_order(p, w, 100.0, 1.0, H)
    Hc, _ = stm.calibrate(p, w, 100.0, B_ref=complex(math.cos(0.2 / stm.S0), math.sin(0.2 / stm.S0)))
    b = stm.complex_state(p, w, 100.0, Hc, B[1])
    out["Bc_re"], out["Bc_im"] = b.real, b.imag
    out["recombination"] = stm.recombination(p, w, 100.0, H, 2.0 / k1)
    out["r2_1"] = stm.mean_square_hyperradius(stm.amplitude(p, w, B[1], 100.0, H), B[1], 160, 32) * B[1]
    p3, w3 = stm.grid(240, 1e-13, 400.0)
    H3, _ = stm.calibrate(p3, w3, 400.0)
    out["table3_a_neg"] = stm.states_finite_a(p3, w3, 400.0, H3, -0.310003261473, 0.3, 1.3, xtol=1e-12)[0][0]
    out["table3_a_pos"] = stm.states_finite_a(p3, w3, 400.0, H3, 0.228286633563, 0.6, 2.4, xtol=1e-12)[0][1]
    ps, ws = stm.grid_to_infinity(260, 40, 1e-9, 1e3)
    Bs = stm.states_subtracted(ps, ws, 3e-8, 30.0, xtol=1e-12)
    out["sub_ratio_2"] = Bs[1] / Bs[2]
    ks = math.sqrt(Bs[2])
    out["sub_a_minus_2"] = stm.a_minus(lambda ia: stm.matrix_subtracted(ps, ws, 0.0, 1.0, ia), ks) * ks
    return out


def compare_with_julia():
    import os, shutil, subprocess
    julia = os.environ.get("JULIA") or shutil.which("julia")
    if not julia:
        print("\njulia not found (set JULIA or put it on PATH): the Python/Julia comparison was skipped")
        return
    here = os.path.dirname(os.path.abspath(__file__))
    text = subprocess.run([julia, os.path.join(here, "stm.jl"), "check"], capture_output=True, text=True,
                          check=True).stdout
    jl = {name: float(value) for name, value in (line.split() for line in text.splitlines() if line.strip())}
    py = python_reference()
    print("\nstm.py against stm.jl")
    for name, x in py.items():
        # the recombination amplitude subtracts large terms near the pole k_D and keeps about 8 digits
        holds("Julia twin", f"{name}: relative difference", abs(jl[name] / x - 1),
              1e-6 if name == "recombination" else 1e-9)
    print(f"\n{sum(r['ok'] for r in ROWS)} of {len(ROWS)} statements reproduced")


if __name__ == "__main__":
    import sys
    if "--julia" in sys.argv:
        compare_with_julia()
