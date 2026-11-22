"""Zero-range three-boson solver: the Skorniakov-Ter-Martirosian (STM) equation with a cutoff and a
three-body term, discretized as in L. Madeira's notes "From the Three-Body Schrodinger Equation to an
Efimov Trimer Solver" (equation numbers below are those of the notes).

Generalized by two-body parameters, all off by default:
  inv_a   1/a in units of kappa_* (0 = unitarity, the notes' case);
  r_e     effective range in units of 1/kappa_*, with expand=False (the full propagator) or
          expand=True (the propagator to first order in r_e).
Units: hbar = m = kappa_* = 1, B = kappa^2.
"""
import math
import numpy as np
from scipy.optimize import brentq

S0 = 1.006237825103                      # Eq. (3.39)
LAMBDA0 = math.exp(math.pi / S0)         # Eq. (3.49)


def grid(N, p_min, cutoff):
    """Gauss-Legendre nodes uniform in ln p, weights with the Jacobian p. Eq. (4.6)."""
    z, W = np.polynomial.legendre.leggauss(N)
    c, h = (math.log(cutoff) + math.log(p_min)) / 2, (math.log(cutoff) - math.log(p_min)) / 2
    p = np.exp(c + h * z)
    return p, h * W * p


def kernel(p, q, B):
    """Exchange kernel K_ex(p, q, B), Eq. (2.50), with the series of Eqs. (4.47)-(4.49) for small pq/A."""
    A = p**2 + q**2 + B
    z = p * q / A
    small = np.abs(z) < 1e-3
    z_safe = np.where(small, 0.5, z)
    log_form = np.log((1 + z_safe) / (1 - z_safe)) / (2 * A * z_safe)
    series = (1 + z**2 / 3 + z**4 / 5 + z**6 / 7) / A
    return np.where(small, series, log_form)


def propagator(p, B, inv_a=0.0, r_e=0.0, expand=False):
    """Inverse dimer propagator, left side of Eq. (3.53). From k cot(delta) = -1/a + r_e k^2/2 with the
    pair momentum k = i K, K = sqrt(3p^2/4 + B):
        D(p) = K - 1/a - (r_e/2) K^2                         (expand=False, the full propagator),
        1/D  = 1/D0 + (r_e/2) K^2 / D0^2,  D0 = K - 1/a      (expand=True, a < 0 or unitarity),
        1/D  = [1 + (r_e/2)(K + gamma)] / (K - gamma)          (expand=True, inv_a > 0 read as gamma),
        D    = (K - gamma) [1 - (r_e/2)(K + gamma)]            (expand=False, inv_a > 0 read as gamma),
    where gamma is the shallow dimer pole, 1/a = gamma - r_e gamma^2 / 2 (for r_e = 0, gamma = 1/a).
    The expanded forms agree to first order in r_e; the gamma forms keep the dimer pole exactly at
    K = gamma, so the atom-dimer threshold is B = gamma^2 (Ji, Phillips and Platter, arXiv 1106.3837,
    Eqs. (10)-(12)).
    The full D vanishes at K = (1 + sqrt(1 - 2 r_e/a))/r_e (about 2/r_e): the deep spurious pole, so
    for r_e > 0 the full form is only usable below that momentum.
    For a > 0, K - 1/a is written as (3p^2/4 + B - 1/a^2) / (K + 1/a), which keeps its digits when
    p << 1/a near the atom-dimer threshold."""
    root = np.sqrt(0.75 * p**2 + B)
    D0 = (0.75 * p**2 + (B - inv_a**2)) / (root + inv_a) if inv_a > 0 else root - inv_a
    if r_e == 0:
        return D0
    if inv_a > 0:
        return D0 / (1 + r_e / 2 * (root + inv_a)) if expand else D0 * (1 - r_e / 2 * (root + inv_a))
    if expand:
        return D0**2 / (D0 + r_e / 2 * root**2)
    return D0 - r_e / 2 * root**2


def matrix(p, w, B, cutoff, H, inv_a=0.0, r_e=0.0, expand=False):
    """Symmetric S_ij = (4/pi) v_i K_ij v_j, v_i = sqrt(w_i p_i^2 / D_i). Eqs. (4.19), (4.21)."""
    D = propagator(p, B, inv_a, r_e, expand)
    if not np.iscomplexobj(D) and np.min(D) <= 0:
        raise ValueError("D(p) <= 0 on the grid: below the atom-dimer threshold, or past the spurious pole")
    v = np.sqrt(w * p**2 / D)
    K = kernel(p[:, None], p[None, :], B) + H / cutoff**2
    return 4 / math.pi * np.outer(v, v) * K, v           # outer(v, v) and K are exactly symmetric


def eigenvalues(p, w, B, cutoff, H, inv_a=0.0, r_e=0.0, expand=False):
    """All eigenvalues of S(B), Eq. (4.27): real and largest first when B and H are real (S symmetric);
    complex and unordered when B or H is complex (S complex symmetric, not Hermitian)."""
    S = matrix(p, w, B, cutoff, H, inv_a, r_e, expand)[0]
    return np.linalg.eigvals(S) if np.iscomplexobj(S) else np.linalg.eigvalsh(S)[::-1]


def calibrate(p, w, cutoff, B_ref=1.0, inv_a=0.0, r_e=0.0, expand=False):
    """H that makes B_ref a bound state, Eqs. (4.41), (4.45); and the residual |lambda - 1|.
    A complex B_ref gives a complex H (S - S_0 = (4H/(pi Lambda^2)) v v^T holds without conjugation)."""
    S_free, v = matrix(p, w, B_ref, cutoff, 0.0, inv_a, r_e, expand)
    x = np.linalg.solve(np.eye(len(p)) - S_free, v)
    H = math.pi * cutoff**2 / (4 * (v @ x))
    return H, np.min(np.abs(eigenvalues(p, w, B_ref, cutoff, H, inv_a, r_e, expand) - 1))


def bound_states(p, w, cutoff, H, kappa_min, kappa_max, inv_a=0.0, r_e=0.0, expand=False,
                 n_per_unit=80 / math.log(2000), xtol=1e-14):
    """Every B with kappa_min < kappa < kappa_max, deepest first. Eqs. (4.32), (4.33).
    Scans t = ln kappa with the density of Eq. (5.4), follows every eigenvalue, and refines each
    crossing of 1 with Brent's method (scipy.optimize.brentq) to a width xtol in t."""
    f = lambda t: eigenvalues(p, w, math.exp(2 * t), cutoff, H, inv_a, r_e, expand) - 1
    n = math.ceil(n_per_unit * math.log(kappa_max / kappa_min))
    roots = crossings(f, math.log(kappa_max), math.log(kappa_min), n, xtol)
    return sorted((math.exp(2 * t) for t in roots), reverse=True)


def matrix_finite_a(p, w, s, cutoff, H, inv_a):
    """S at B = B_th + s^2, with B_th = 1/a^2 for a > 0 and 0 otherwise (Eqs. 7.4, 7.7). The pair
    factor d_B = D_B - 1/a is computed from s directly (Eq. 7.9, Listing 6), so the distance from the
    atom-dimer threshold keeps its digits however small it is."""
    z = 0.75 * p**2 + s**2
    if inv_a > 0:
        B, d = inv_a**2 + s**2, z / (np.sqrt(z + inv_a**2) + inv_a)
    else:
        B, d = s**2, np.sqrt(z) - inv_a
    v = np.sqrt(w * p**2 / d)
    return 4 / math.pi * np.outer(v, v) * (kernel(p[:, None], p[None, :], B) + H / cutoff**2)


def states_finite_a(p, w, cutoff, H, inv_a, s_min, s_max, n_per_unit=80 / math.log(2000), xtol=1e-14):
    """Every bound state with s_min < s < s_max at fixed H (Sec. 7.4): scan t = ln s, follow every
    eigenvalue, refine each crossing of 1. Returns (B, B - B_th), deepest first."""
    f = lambda t: np.linalg.eigvalsh(matrix_finite_a(p, w, math.exp(t), cutoff, H, inv_a))[::-1] - 1
    n = math.ceil(n_per_unit * math.log(s_max / s_min))
    roots = sorted(crossings(f, math.log(s_max), math.log(s_min), n, xtol), reverse=True)
    B_th = inv_a**2 if inv_a > 0 else 0.0
    return [(B_th + math.exp(2 * t), math.exp(2 * t)) for t in roots]


def crossings(f, t_start, t_end, steps, xtol=1e-14):
    """Every t between t_start and t_end where a component of the vector function f changes sign:
    a scan in `steps` equal steps, then Brent's method on each bracketed component."""
    ts = np.linspace(t_start, t_end, steps + 1)
    roots, before = [], f(ts[0])
    for r in range(1, steps + 1):
        now = f(ts[r])
        for j in np.flatnonzero((before < 0) != (now < 0)):
            roots.append(brentq(lambda t: f(t)[j], ts[r], ts[r - 1], xtol=xtol, rtol=1e-15))
        before = now
    return roots


def universal(n):
    """B_n / B_* = exp(-2 pi n / s0), Eq. (3.50)."""
    return math.exp(-2 * math.pi * n / S0)


def errors(B):
    """Percent error of each state against the universal tower, Eq. (6.1)."""
    return [100 * abs(b / universal(n) - 1) for n, b in enumerate(B)]
