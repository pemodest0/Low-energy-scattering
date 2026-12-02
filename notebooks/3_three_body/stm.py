"""Zero-range three-boson solver: the Skorniakov-Ter-Martirosian equation with a momentum cutoff and a
three-body term, discretized as in L. Madeira's notes "From the Three-Body Schrodinger Equation to an
Efimov Trimer Solver" (equation numbers in brackets are those of the notes), and the same equation
without a cutoff (subtracted kernel). stm.jl is the same code in Julia, function by function.

Contents
  1. grid, kernel, propagator              the pieces of the equation
  2. matrix, eigenvalues, calibrate         the equation as a symmetric matrix, and the three-body term
  3. crossings, bound_states                finding the energies
  4. finite scattering length               states at 1/a != 0, thresholds a_- and a_*
  5. observables                            amplitude, size, deep dimers, effective range, recombination
  6. the equation without a cutoff          subtracted kernel, Madeira et al. (2021), Eq. (14)

Two-body parameters, all off by default:
  inv_a   1/a in units of kappa_* (0 = unitarity, the notes' case);
  r_e     effective range in units of 1/kappa_*, with expand=False (the full propagator) or
          expand=True (the propagator to first order in r_e).
Units: hbar = m = kappa_* = 1, so B = kappa^2 (in section 6, nu = 1 instead of kappa_* = 1).
"BH" below is E. Braaten and H.-W. Hammer, Phys. Rep. 428, 259 (2006), arXiv cond-mat/0410417v3.
"""
import math
import numpy as np
from scipy.optimize import brentq

S0 = 1.006237825103                      # [3.39]
LAMBDA0 = math.exp(math.pi / S0)         # [3.49]: kappa_n / kappa_(n+1)
A_MINUS = -1.50763                       # a_- kappa at the three-atom threshold (Gogolin, Mora, Egger)
A_STAR = 0.0707645086901                 # a_* kappa at the atom-dimer threshold (Braaten, Hammer, Eq. 200)


# ---- 1. The pieces of the equation -----------------------------------------------------------------------

def grid(N, p_min, cutoff):
    """Gauss-Legendre nodes uniform in ln p on [p_min, cutoff], weights with the Jacobian p. [4.6]"""
    z, W = np.polynomial.legendre.leggauss(N)
    c, h = (math.log(cutoff) + math.log(p_min)) / 2, (math.log(cutoff) - math.log(p_min)) / 2
    p = np.exp(c + h * z)
    return p, h * W * p


def kernel(p, q, B):
    """Exchange kernel K_ex(p, q, B) [2.50], with the series [4.47]-[4.49] when pq/A is small."""
    A = p**2 + q**2 + B
    z = p * q / A
    small = np.abs(z) < 1e-3
    z_safe = np.where(small, 0.5, z)
    log_form = np.log((1 + z_safe) / (1 - z_safe)) / (2 * A * z_safe)
    series = (1 + z**2 / 3 + z**4 / 5 + z**6 / 7) / A
    return np.where(small, series, log_form)


def propagator(p, B, inv_a=0.0, r_e=0.0, expand=False):
    """Inverse pair propagator, left side of [3.53]. From k cot(delta) = -1/a + r_e k^2/2 with the pair
    momentum k = i K, K = sqrt(3p^2/4 + B):
        D(p) = K - 1/a - (r_e/2) K^2                         (expand=False, the full propagator),
        1/D  = 1/D0 + (r_e/2) K^2 / D0^2,  D0 = K - 1/a      (expand=True, a < 0 or unitarity),
        1/D  = [1 + (r_e/2)(K + gamma)] / (K - gamma)          (expand=True, inv_a > 0 read as gamma),
        D    = (K - gamma) [1 - (r_e/2)(K + gamma)]            (expand=False, inv_a > 0 read as gamma),
    gamma being the shallow dimer pole, 1/a = gamma - r_e gamma^2/2 (Ji, Phillips and Platter, Eqs. 10-12).
    The full D vanishes near K = 2/r_e (a spurious deep pole), so it is usable only below that momentum.
    For a > 0, K - 1/a is written as (3p^2/4 + B - 1/a^2)/(K + 1/a), which keeps its digits near the
    atom-dimer threshold."""
    root = np.sqrt(0.75 * p**2 + B)
    D0 = (0.75 * p**2 + (B - inv_a**2)) / (root + inv_a) if inv_a > 0 else root - inv_a
    if r_e == 0:
        return D0
    if inv_a > 0:
        return D0 / (1 + r_e / 2 * (root + inv_a)) if expand else D0 * (1 - r_e / 2 * (root + inv_a))
    if expand:
        return D0**2 / (D0 + r_e / 2 * root**2)
    return D0 - r_e / 2 * root**2


# ---- 2. The equation as a matrix ------------------------------------------------------------------------

def matrix(p, w, B, cutoff, H, inv_a=0.0, r_e=0.0, expand=False):
    """Symmetric S_ij = (4/pi) v_i [K_ex + H/cutoff^2] v_j, v_i = sqrt(w_i p_i^2 / D_i). [4.19], [4.21]
    A bound state is an eigenvalue equal to 1 [4.30]. Returns (S, v)."""
    D = propagator(p, B, inv_a, r_e, expand)
    if not np.iscomplexobj(D) and np.min(D) <= 0:
        raise ValueError("D(p) <= 0 on the grid: below the atom-dimer threshold, or past the spurious pole")
    v = np.sqrt(w * p**2 / D)
    K = kernel(p[:, None], p[None, :], B) + H / cutoff**2
    return 4 / math.pi * np.outer(v, v) * K, v


def eigenvalues(p, w, B, cutoff, H, inv_a=0.0, r_e=0.0, expand=False):
    """All eigenvalues of S(B) [4.27]: real and largest first when B and H are real; complex and unordered
    when B or H is complex (S is then complex symmetric, not Hermitian)."""
    S = matrix(p, w, B, cutoff, H, inv_a, r_e, expand)[0]
    return np.linalg.eigvals(S) if np.iscomplexobj(S) else np.linalg.eigvalsh(S)[::-1]


def calibrate(p, w, cutoff, B_ref=1.0, inv_a=0.0, r_e=0.0, expand=False):
    """H that makes B_ref a bound state, by one linear solve [4.41], [4.45]: the three-body term adds the
    rank-one matrix (4H/(pi cutoff^2)) v v^T. Returns H and the residual min |lambda - 1|.
    A complex B_ref gives a complex H (no complex conjugation enters)."""
    S_free, v = matrix(p, w, B_ref, cutoff, 0.0, inv_a, r_e, expand)
    x = np.linalg.solve(np.eye(len(p)) - S_free, v)
    H = math.pi * cutoff**2 / (4 * (v @ x))
    return H, np.min(np.abs(eigenvalues(p, w, B_ref, cutoff, H, inv_a, r_e, expand) - 1))


# ---- 3. Finding the energies ----------------------------------------------------------------------------

def crossings(f, t_start, t_end, steps, xtol=1e-14):
    """Every t between t_start and t_end where a component of the vector function f changes sign: a scan
    in `steps` equal steps, then Brent's method on each bracketed component."""
    ts = np.linspace(t_start, t_end, steps + 1)
    roots, before = [], f(ts[0])
    for r in range(1, steps + 1):
        now = f(ts[r])
        for j in np.flatnonzero((before < 0) != (now < 0)):
            roots.append(brentq(lambda t: f(t)[j], ts[r], ts[r - 1], xtol=xtol, rtol=1e-15))
        before = now
    return roots


def bound_states(p, w, cutoff, H, kappa_min, kappa_max, inv_a=0.0, r_e=0.0, expand=False,
                 n_per_unit=80 / math.log(2000), xtol=1e-14):
    """Every B with kappa_min < kappa < kappa_max, deepest first [4.32], [4.33]: scan t = ln kappa with the
    density of [5.4], follow every eigenvalue, refine each crossing of 1 to a width xtol in t."""
    f = lambda t: eigenvalues(p, w, math.exp(2 * t), cutoff, H, inv_a, r_e, expand) - 1
    n = math.ceil(n_per_unit * math.log(kappa_max / kappa_min))
    roots = crossings(f, math.log(kappa_max), math.log(kappa_min), n, xtol)
    return sorted((math.exp(2 * t) for t in roots), reverse=True)


def universal(n):
    """B_n / B_* = exp(-2 pi n / s0). [3.50]"""
    return math.exp(-2 * math.pi * n / S0)


def errors(B):
    """Percent error of each state against the universal tower. [6.1]"""
    return [100 * abs(b / universal(n) - 1) for n, b in enumerate(B)]


# ---- 4. A finite scattering length ----------------------------------------------------------------------

def matrix_finite_a(p, w, s, cutoff, H, inv_a):
    """S at B = B_th + s^2, B_th = 1/a^2 for a > 0 and 0 otherwise [7.4], [7.7]. The pair factor is computed
    from s directly [7.9], so the distance from the atom-dimer threshold keeps its digits."""
    z = 0.75 * p**2 + s**2
    if inv_a > 0:
        B, d = inv_a**2 + s**2, z / (np.sqrt(z + inv_a**2) + inv_a)
    else:
        B, d = s**2, np.sqrt(z) - inv_a
    v = np.sqrt(w * p**2 / d)
    return 4 / math.pi * np.outer(v, v) * (kernel(p[:, None], p[None, :], B) + H / cutoff**2)


def states_finite_a(p, w, cutoff, H, inv_a, s_min, s_max, n_per_unit=80 / math.log(2000), xtol=1e-14):
    """Every bound state with s_min < s < s_max at fixed H: scan t = ln s, refine each crossing of 1.
    Returns (B, B - B_th) pairs, deepest first."""
    f = lambda t: np.linalg.eigvalsh(matrix_finite_a(p, w, math.exp(t), cutoff, H, inv_a))[::-1] - 1
    n = math.ceil(n_per_unit * math.log(s_max / s_min))
    roots = sorted(crossings(f, math.log(s_max), math.log(s_min), n, xtol), reverse=True)
    B_th = inv_a**2 if inv_a > 0 else 0.0
    return [(B_th + math.exp(2 * t), math.exp(2 * t)) for t in roots]


def a_minus(S_at_zero, kappa_n, half_width=0.3, steps=12, xtol=1e-14):
    """a < 0 at which the trimer of one branch reaches the three-atom threshold, B = 0. S_at_zero(inv_a)
    returns the matrix at B = 0 (either solver); kappa_n is the branch at 1/a = 0. The search runs over
    ln(-1/a) around kappa_n/|A_MINUS|, half_width either side (the next branch is ln(lambda_0) = 3.1 away)."""
    f = lambda t: np.linalg.eigvalsh(S_at_zero(-math.exp(t)))[::-1] - 1
    t0 = math.log(kappa_n / -A_MINUS)
    r = crossings(f, t0 + half_width, t0 - half_width, steps, xtol)
    if len(r) != 1:
        raise ValueError(f"expected one threshold near a kappa_n = {A_MINUS}, found {len(r)}")
    return -math.exp(-r[0])


def a_star(p, w, cutoff, H, kappa_n, half_width=0.3, steps=12, xtol=1e-14):
    """a > 0 at which the trimer of one branch reaches the atom-dimer threshold, B = 1/a^2. On that line
    B - 1/a^2 is exactly zero in floating point, so the plain propagator is used."""
    f = lambda t: (lambda x: eigenvalues(p, w, x**2, cutoff, H, x) - 1)(math.exp(t))
    t0 = math.log(kappa_n / A_STAR)
    r = crossings(f, t0 + half_width, t0 - half_width, steps, xtol)
    if len(r) != 1:
        raise ValueError(f"expected one threshold near a kappa_n = {A_STAR}, found {len(r)}")
    return math.exp(-r[0])


# ---- 5. Observables -------------------------------------------------------------------------------------

def amplitude(p, w, B, cutoff, H):
    """The spectator amplitude chi of the state at B, as a function of momentum. The eigenvector y with
    eigenvalue 1 gives chi at the nodes, chi_i = y_i / (v_i D_i) [4.19]; the function returned evaluates
    the equation itself at any q (Nystrom), chi(q) = (4/pi) / D(q) * sum_j w_j p_j^2 K(q, p_j) chi_j.
    At the nodes this equals chi_i, except at the lowest ones, where y_i is at roundoff level and the
    division by the tiny v_i amplifies it: there the equation is the accurate value."""
    S, v = matrix(p, w, B, cutoff, H)
    lam, vec = np.linalg.eigh(S)
    chi = vec[:, np.argmin(abs(lam - 1))] / (v * propagator(p, B))
    def chi_at(q):
        q = np.asarray(q, float)
        K = kernel(q[:, None], p[None, :], B) + H / cutoff**2
        return 4 / math.pi * (K @ (w * p**2 * chi)) / propagator(q, B)
    return chi_at


def mean_square_hyperradius(chi_at, B, n_radial=320, n_angle=64, span=1e8):
    """<R^2>, R^2 = (r12^2 + r23^2 + r31^2)/3, of the state with amplitude chi_at and energy B.
    Psi = psi_1 + psi_2 + psi_3, psi_i = chi(q_i)/T, T = B + q1^2 + q3^2 + q1.q3 [2.15]. In the variables
    x = (k, sqrt(3) p/2) the kinetic energy is |x|^2 and the conjugate position y has |y|^2 = 2 R^2, so
    <R^2> = (1/2) <|grad_x Psi|^2> / <Psi^2>. By symmetry <Psi|O|Psi> = 3 [<psi_3|O|psi_3> + 2 <psi_3|O|psi_1>],
    integrated over the spectator momenta q1, q3 and their angle; grad_x f . grad_x g =
    4/3 (f_1.g_1 + f_3.g_3) - 2/3 (f_1.g_3 + f_3.g_1), with f_i = grad_{q_i} f.
    The momenta run over kappa/span < q < kappa span: the part left out falls by a factor 10 per decade
    of span, about 1e-8 relative at span = 1e8. Above the cutoff chi is the continuation given by
    amplitude, so for states near the cutoff the result depends on that choice (the cutoff again)."""
    kappa = math.sqrt(B)
    z, W = np.polynomial.legendre.leggauss(n_radial)
    a, b = math.log(kappa / span), math.log(kappa * span)
    x = np.exp((a + b) / 2 + (b - a) / 2 * z)
    wx = (b - a) / 2 * W * x
    h = 1e-4                                                     # derivative in ln q, error ~ h^2
    c_x = chi_at(x)
    d_x = (chi_at(x * math.exp(h)) - chi_at(x * math.exp(-h))) / (2 * math.sinh(h) * x)
    u, wu = np.polynomial.legendre.leggauss(n_angle)
    i1, i3, U = np.meshgrid(np.arange(n_radial), np.arange(n_radial), u, indexing="ij")
    q1, q3 = x[i1], x[i3]
    c1, c3, d1, d3 = c_x[i1], c_x[i3], d_x[i1], d_x[i3]
    weight = wx[i1] * wx[i3] * wu[None, None, :] * q1**2 * q3**2
    T = B + q1**2 + q3**2 + q1 * q3 * U
    Sn = np.sqrt(1 - U**2)
    q1v, q3v = (q1, 0 * q1), (q3 * U, q3 * Sn)                  # in-plane (parallel, perpendicular) parts
    A1 = (2 * q1v[0] + q3v[0], 2 * q1v[1] + q3v[1])              # grad_{q1} T
    A3 = (2 * q3v[0] + q1v[0], 2 * q3v[1] + q1v[1])              # grad_{q3} T
    lin = lambda a_, ca, b_, cb: (ca * a_[0] + cb * b_[0], ca * a_[1] + cb * b_[1])
    dot = lambda a_, b_: a_[0] * b_[0] + a_[1] * b_[1]
    g3_1 = lin(A1, -c3 / T**2, A1, 0)                            # grad_{q1} psi_3, psi_3 = c3/T
    g3_3 = lin(q3v, d3 / (q3 * T), A3, -c3 / T**2)               # grad_{q3} psi_3
    g1_1 = lin(q1v, d1 / (q1 * T), A1, -c1 / T**2)               # grad_{q1} psi_1, psi_1 = c1/T
    g1_3 = lin(A3, -c1 / T**2, A3, 0)                            # grad_{q3} psi_1
    F = lambda f1, f3, k1, k3: 4 / 3 * (dot(f1, k1) + dot(f3, k3)) - 2 / 3 * (dot(f1, k3) + dot(f3, k1))
    norm = np.sum(weight * (c3 * c3 + 2 * c3 * c1) / T**2)
    grad = np.sum(weight * (F(g3_1, g3_3, g3_1, g3_3) + 2 * F(g3_1, g3_3, g1_1, g1_3)))
    return 0.5 * grad / norm


def complex_state(p, w, cutoff, H, B_guess, steps=60):
    """A state with complex H (deep dimers): the complex B where the eigenvalue of S(B) closest to 1 equals
    1, by the secant method from B_guess."""
    g = lambda B: (lambda lam: lam[np.argmin(abs(lam - 1))] - 1)(eigenvalues(p, w, B, cutoff, H))
    B0, B1 = B_guess, B_guess * (1 + 1e-6)
    g0, g1 = g(B0), g(B1)
    for _ in range(steps):
        B0, B1, g0 = B1, B1 - g1 * (B1 - B0) / (g1 - g0), g1
        g1 = g(B1)
        if abs(B1 - B0) < 1e-14 * abs(B1):
            return B1
    raise RuntimeError("secant did not converge")


def first_order(p, w, cutoff, B, H, inv_a=0.0):
    """(d lambda/d r_e, d lambda/d H) at r_e = 0 for the eigenvalue of S(B) closest to 1, by the
    Hellmann-Feynman theorem on the symmetric matrix: d lambda = y^T dS y, y the normalized eigenvector,
    dS/dr_e from d(1/D)/dr_e (expanded propagator) and dS/dH = (4/(pi cutoff^2)) v v^T."""
    S, v = matrix(p, w, B, cutoff, H, inv_a)
    lam, vec = np.linalg.eigh(S)
    y = vec[:, np.argmin(abs(lam - 1))]
    K = np.sqrt(0.75 * p**2 + B)
    D0 = propagator(p, B, inv_a)
    g = (K + inv_a) / (2 * D0) if inv_a > 0 else K**2 / (2 * D0**2)        # d(1/D)/d r_e
    dv = w * p**2 * g / (2 * v)
    Kmat = kernel(p[:, None], p[None, :], B) + H / cutoff**2
    return 8 / math.pi * (y * dv) @ Kmat @ (y * v), 4 / (math.pi * cutoff**2) * (v @ y) ** 2


C_MAX = 128 * math.pi**2 * (4 * math.pi - 3 * math.sqrt(3)) / math.sinh(math.pi * S0) ** 2   # BH Eq. (229)


def recombination(p, w, cutoff, H, a):
    """alpha m / (hbar a^4) for three atoms at rest recombining into the shallow dimer (a > 0): the
    inhomogeneous equation at E = 0 (BH Eq. 336), alpha = (8 a^2/sqrt 3) |A(k_D)|^2 at k_D = 2/(sqrt 3 a)
    (BH Eq. 348). The pole of the propagator at k_D is subtracted (principal part plus i pi)."""
    kD = 2 / (math.sqrt(3) * a)
    if not p[0] < kD < cutoff:
        raise ValueError("the atom-dimer momentum 2/(sqrt 3 a) must lie inside the grid")
    x = np.concatenate([[kD], p])                                  # node 0 is the on-shell point
    K = kernel(x[:, None], x[None, :], 0.0) + H / cutoff**2
    c = 4 / math.pi * 2 / math.sqrt(3)
    dq = p - kD
    M = np.zeros((len(x), len(x)), dtype=complex)
    M[:, 1:] = c * K[:, 1:] * (w * p**2 / dq)[None, :]
    endpoint = math.log((cutoff - kD) / (kD - p[0])) + 1j * math.pi
    M[:, 0] = c * K[:, 0] * kD**2 * (endpoint - np.sum(w / dq))
    f = 16 * math.pi / a * (1 / x**2 + H / cutoff**2)
    R = np.linalg.solve(np.eye(len(x)) - M, M @ f)                 # A = f + R keeps the digits of A(k_D)
    return 8 / (math.sqrt(3) * a**2) * abs(f[0] + R[0]) ** 2


def petrov(a, gamma, eta=0.0):
    """Petrov's analytic recombination rate in units of hbar a^4/m (BH Eqs. 228, 265), kappa_* = 1."""
    x = S0 * math.log(a) + gamma
    return C_MAX * math.sinh(math.pi * S0) ** 2 * (math.cos(x) ** 2 + math.sinh(eta) ** 2) / \
        (math.sinh(math.pi * S0 + eta) ** 2 + math.sin(x) ** 2)


# ---- 6. The equation without a cutoff -------------------------------------------------------------------
# Madeira, Frederico, Gandolfi, Tomio and Yamashita, Phys. Rev. A 104, 033301 (2021), Eq. (14): the kernel
# at the trimer energy minus the same kernel at a fixed energy -nu, integrated to infinity. The subtraction
# energy nu replaces both the cutoff and H as the three-body input. Units hbar = m = nu = 1.

def grid_to_infinity(N_log, N_tail, p_min, P):
    """Nodes uniform in ln p on [p_min, P], plus a tail [P, infinity) through p = P/(1 - u)."""
    p1, w1 = grid(N_log, p_min, P)
    u, W = np.polynomial.legendre.leggauss(N_tail)
    u, W = (u + 1) / 2, W / 2
    return np.concatenate([p1, P / (1 - u)]), np.concatenate([w1, W * P / (1 - u)**2])


def matrix_subtracted(p, w, B, nu=1.0, inv_a=0.0):
    """S_ij = (4/pi) v_i [K(p_i, p_j; B) - K(p_i, p_j; nu)] v_j. At large momenta the bracket falls like
    (nu - B)/(p^2 + q^2)^2, so the sum converges with no cutoff and no three-body term."""
    v = np.sqrt(w * p**2 / propagator(p, B, inv_a))
    K = kernel(p[:, None], p[None, :], B) - kernel(p[:, None], p[None, :], nu)
    return 4 / math.pi * v[:, None] * K * v[None, :]


def states_subtracted(p, w, kappa_min, kappa_max, nu=1.0, inv_a=0.0, n_per_unit=12, xtol=1e-14):
    """Every bound state with kappa_min < kappa < kappa_max, deepest first (the scan of bound_states)."""
    f = lambda t: np.linalg.eigvalsh(matrix_subtracted(p, w, math.exp(2 * t), nu, inv_a))[::-1] - 1
    n = math.ceil(n_per_unit * math.log(kappa_max / kappa_min))
    return sorted((math.exp(2 * t) for t in crossings(f, math.log(kappa_max), math.log(kappa_min), n, xtol)),
                  reverse=True)
