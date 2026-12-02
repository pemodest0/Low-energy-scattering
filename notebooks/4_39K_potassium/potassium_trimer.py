"""Three 39K atoms: every three-body equation of the report in one module.

Sections, in order: separable Ernst-Shakin-Thaler model (was est.py); deep dimers and grids (exact3b.py; its first exact-t class was removed as unused);
exact pair t-matrix, third atom's spin fixed (fss.py, reference version; fss_full.py, fast and untruncated:
fixed_operator, fixed_full_rank); third atom's spin free (fms.py sectors, fms_full.py: incoming_block, closed_block, effective, free_operator, free_near_one; the first FMS class was removed as unused);
only the open channel in the exchange (fullt_open.py: OpenExact, open_operator, open_full_rank, open_near_one, open_eigs).
Uses potassium.py and potassium_pair.py. Atomic units."""
import potassium
import potassium_pair



# ====================================================================================================
# Section from est.py
# ====================================================================================================
"""Three 39K atoms near a Feshbach resonance: EST separable model with fixed spectating spin.

Two-body: Ernst-Shakin-Thaler separable potential built from the exact zero-energy
multichannel scattering state (van de Kraats et al., PRA 107, 023301 (2023), Eq. (6)
and Appendix B). Three-body: Skorniakov-Ter-Martirosian equation for the separable
t-matrix, their Eqs. (10)-(12), with the spectator kept in the incoming spin state
(fixed spectating spin, Secker et al., PRA 103, 022825 (2021), Eq. (4)), but every
two-body channel kept, including those where one atom keeps its spin.

Conventions (mine, atomic units, hbar = 1): plane waves <k|k'> = delta^3(k - k');
atom mass m; pair kinetic energy k^2/m; energies measured from the incoming
threshold. Then t(0) = a / (2 pi^2 m) and

  tau^-1(z) = 2 pi^2 m g_1(0)^2 / a + 4 pi m sum_s int dk k^2 g_s(k)^2 m z / [(k^2+m e_s)(k^2+m e_s-m z)]

  tau^-1(Z(p)) F(p) = int d^3q sum_{s s'} g_s(|q+p/2|) g_s'(|q/2+p|) <s,a|P+ + P-|s',a> F(q)
                                         / [E - (p^2+q^2+p.q)/m - e_s'],   Z(p) = E - 3p^2/(4m).

Zero-range check of these conventions: g = 1 gives tau^-1 = 2 pi^2 m (1/a - sqrt(-m z)) and the
kernel reduces to Eq. (2.51) of Madeira's notes.
"""
import numpy as np
from scipy.interpolate import CubicSpline


def form_factors(state, k):
    """g_s(k) for every channel s, normalized to g_open(0) = 1."""
    r, u = state["r_in"], state["u_in"]
    PS, PT = state["PS"], state["PT"]
    vs, vt = potassium.potential(r, potassium.SINGLET), potassium.potential(r, potassium.TRIPLET)
    Vu = vs[:, None] * (u @ PS.T) + vt[:, None] * (u @ PT.T)          # (n_r, n_ch)
    ro, uo = state["r_out"], state["u_out"]
    Vuo = (PS[0, 0] * potassium.potential(ro, potassium.SINGLET) + PT[0, 0] * potassium.potential(ro, potassium.TRIPLET)) * uo
    wi = np.full(len(r), r[1] - r[0]); wi[[0, -1]] /= 2
    wo = np.full(len(ro), ro[1] - ro[0]); wo[[0, -1]] /= 2
    wo[0] = 0.0                                    # r_out[0] = R_match is already counted
    g0 = (wi * r) @ Vu[:, 0] + (wo * ro) @ Vuo
    g = np.empty((len(k), Vu.shape[1]))
    for i0 in range(0, len(k), 50):
        kk = k[i0:i0 + 50]
        s_in = np.sin(np.outer(kk, r)) * wi
        g[i0:i0 + 50] = s_in @ Vu
        g[i0:i0 + 50, 0] += (np.sin(np.outer(kk, ro)) * wo) @ Vuo
        g[i0:i0 + 50] /= kk[:, None]
    return g / g0


def spin_overlaps(state):
    """<s,a| P+ + P- |s',a> for pair channels s, s' and spectator a (incoming state)."""
    C, X, a = state["C"], state["X"], state["v_atom"]
    pair = (C @ X).T                                # channels as 64-vectors, (n, 64)
    vec = np.array([np.kron(p, a) for p in pair])   # three-atom states, (n, 512)
    t = vec.reshape(len(vec), 8, 8, 8)
    plus = t.transpose(0, 3, 1, 2).reshape(len(vec), 512)    # cyclic permutation of atom labels
    minus = t.transpose(0, 2, 3, 1).reshape(len(vec), 512)
    return vec @ plus.T + vec @ minus.T


class Model:
    def __init__(self, B, f_label=1, mf=-1, open_only=False, k_max=4.0, n_k=1600):
        st = potassium_pair.zero_energy_state(B, f_label, mf)
        self.a, self.eps, self.m = st["a"], st["eps"], potassium.MASS
        k = np.concatenate([np.logspace(-8, np.log10(k_max), n_k)])
        g = form_factors(st, k)
        self.ov = spin_overlaps(st)
        if open_only:                               # single-channel EST: drop all closed channels
            g = g[:, :1]
            self.eps = self.eps[:1]
            self.ov = self.ov[:1, :1]
        self.k, self.g = k, g
        self.spl = [CubicSpline(np.log(k), g[:, s]) for s in range(g.shape[1])]
        self.g0 = g[0]                              # values at the lowest k ~ k = 0

    def gs(self, s, k):
        k = np.asarray(k)
        out = np.where(k < self.k[0], self.g0[s], 0.0)
        mask = k >= self.k[0]
        out[mask] = self.spl[s](np.log(np.minimum(k[mask], self.k[-1])))
        out[k > self.k[-1]] = 0.0
        return out

    tau_mode = "full"     # "full", or "linear"/"quadratic": closed channels expanded in z

    def tau_inv(self, z):
        """tau^-1(z) for an array of z < 0 (energies from the incoming threshold).

        tau_mode "linear" keeps the closed-channel part only to first order in z, which
        is exactly the closed-channel contribution to the effective range; "quadratic"
        adds the z^2 term (shape parameter). The open-channel part is always exact.
        """
        m, k = self.m, self.k
        lk = np.log(k)
        z = np.asarray(z, float)
        res = np.full(np.shape(z), 2 * np.pi**2 * m / self.a)
        for s in range(len(self.eps)):
            if s > 0 and self.tau_mode != "full":
                A = k**2 + m * self.eps[s]
                c1 = 4 * np.pi * m * np.trapezoid(k**3 * self.g[:, s]**2 * m / A**2, lk)
                res = res + c1 * z
                if self.tau_mode == "quadratic":
                    c2 = 4 * np.pi * m * np.trapezoid(k**3 * self.g[:, s]**2 * m**2 / A**3, lk)
                    res = res + c2 * z**2
                continue
            A = k**2 + m * self.eps[s]
            integrand = (k**3)[None, :] * self.g[:, s][None, :] ** 2 * m * z[:, None] \
                / (A[None, :] * (A[None, :] - m * z[:, None]))
            res = res + 4 * np.pi * m * np.trapezoid(integrand, lk, axis=1)    # dk = k d(log k)
        return res

    def matrix(self, E, p, w, nx=48):
        """Discretized STM operator M with tau^-1(Z(p_i)) F_i = sum_j M_ij F_j."""
        m = self.m
        x, wx = np.polynomial.legendre.leggauss(nx)
        P, Q, Xc = np.meshgrid(p, p, x, indexing="ij")
        k1 = np.sqrt(Q**2 + P**2 / 4 + P * Q * Xc)       # |q + p/2|
        k2 = np.sqrt(Q**2 / 4 + P**2 + P * Q * Xc)       # |q/2 + p|
        base = E - (P**2 + Q**2 + P * Q * Xc) / m
        n = len(self.eps)
        G1 = [self.gs(s, k1) for s in range(n)]
        G2 = [self.gs(s, k2) for s in range(n)]
        Kern = np.zeros_like(base)
        for s in range(n):
            for s2 in range(n):
                if abs(self.ov[s, s2]) < 1e-12:
                    continue
                Kern += self.ov[s, s2] * G1[s] * G2[s2] / (base - self.eps[s2])
        ang = 2 * np.pi * (Kern @ wx)                   # azimuth and polar integrals
        return ang * (w * p**2)[None, :]

    def eigen(self, E, p, w, nx=48):
        """Eigenvalues lambda of D^-1 M; a bound state at E means lambda = 1."""
        D = self.tau_inv(E - 3 * p**2 / (4 * self.m))
        lam = np.linalg.eigvals(self.matrix(E, p, w, nx) / D[:, None])
        return lam


def log_grid(N, p_min, p_max):
    z, W = np.polynomial.legendre.leggauss(N)
    t0, t1 = np.log(p_min), np.log(p_max)
    c, h = (t1 + t0) / 2, (t1 - t0) / 2
    p = np.exp(c + h * z)
    return p, h * W * p


# ====================================================================================================
# Section from exact3b.py
# ====================================================================================================
"""Three 39K atoms with the exact s-wave two-body t-matrix, all pair channels, spectator spin fixed.

At every pair energy z = E - 3p^2/(4m) the exact t(z) (offshell.Solver) is expanded on a
momentum grid, t(z) = sum_r h_r(k; z) d_r(z) h_r(k'; z) (measure-weighted eigendecomposition),
which is the energy-dependent separable expansion used by Secker et al., PRA 103, 022825 (2021),
Eq. (12) and the text above it. The three-body equation is then

  Y_b(p) = sum_c int d^3q K_bc(p, q) d_c(Z(q)) Y_c(q),
  K_bc(p, q) = sum_{s s'} h_bs(|q+p/2|; Z(p)) h_cs'(|q/2+p|; Z(q)) <s,a|P+ + P-|s',a> / (E - (p^2+q^2+p.q)/m - e_s'),

and a trimer at energy E means eigenvalue 1. Atomic units, plane-wave normalization (2 pi)^-3/2.
Validation target: Secker et al. Table II, fixed spectating spin, realistic potentials, l_max = 0,
33.58 G: a_- = -14.52 r_vdW.
"""
import numpy as np
from scipy.interpolate import CubicSpline

EVDW = 3.3725556653625936e-09
RVDW = 64.61156406676353
KGRID = np.concatenate([[0.0], np.logspace(-5, -2, 10)[:-1], np.linspace(0.01, 1.0, 60)])


def k_weights(kg):
    w = np.empty(len(kg))
    w[1:] = kg[1:] ** 2 * np.gradient(kg[1:])
    w[0] = kg[1] ** 3 / 3
    return w


def find_poles(st, kappa_max, kappa_min=1e-4, R_max=600.0):
    """Pair bound states below the sector threshold, as kappa = sqrt(-m z) values.

    Scans the dominant eigenvalue of the k = 0 channel block of t(z) on a fine grid and
    refines each sign change of its inverse (a pole, also one weakly coupled to the open channel).
    """
    from scipy.optimize import brentq
    m = potassium.MASS

    def inv_dom(kp):
        T = potassium_pair.Solver(st, z=-kp**2 / m, R_max=R_max).t_block(np.array([0.0]))[0, :, 0, :]
        lam = np.linalg.eigvalsh((T + T.T) / 2)
        return 1.0 / lam[np.argmax(np.abs(lam))]

    kap = np.concatenate([np.logspace(np.log10(kappa_min), -2, 40),
                          np.linspace(0.0101, kappa_max, max(int(kappa_max / 0.001), 50))])
    kap = kap[kap <= kappa_max]
    v = np.array([inv_dom(k) for k in kap])
    poles = []
    for i in range(len(kap) - 1):
        if np.sign(v[i]) != np.sign(v[i + 1]) and min(abs(v[i]), abs(v[i + 1])) < 0.2 * np.median(np.abs(v)):
            try:
                poles.append(brentq(inv_dom, kap[i], kap[i + 1], xtol=1e-12))
            except ValueError:
                pass
    return np.array(poles)



# ====================================================================================================
# Section from fss.py
# ====================================================================================================
"""Fixed spectating spin with the exact s-wave t-matrix, deep-dimer poles treated exactly.

t(z) = sum_d G_d G_d^T / (z - z_d) + t_s(z): the poles (pair bound states below the incoming
threshold) are isolated and their residues G_d computed once; the smooth remainder t_s is
interpolated in log kappa (kappa = sqrt(-m z)) and expanded per spectator momentum,
t_s = sum_r h_r d_r h_r^T. In the three-body integral the pole terms give
  int dq q^2 F(q) / (Z(q) - z_d + i0),  Z(q) - z_d = (3/4m)(q_d^2 - q^2),
evaluated by subtraction: principal value on the grid plus -i pi times the residue at q_d.
A trimer at energy E (here just below the three-atom threshold) is an eigenvalue 1; with the
deep dimers open it is a resonance, and the eigenvalue is complex. Atomic units.
Target: Secker et al., PRA 103, 022825 (2021), Table II, l_max = 0, 33.58 G: a_- = -14.52 r_vdW.
"""
import numpy as np
from scipy.interpolate import CubicSpline


class FSS:
    def __init__(self, B, f_label=1, mf=-1, E_fac=1e-7, N=60, p_min=1e-6, p_max=0.6, n_nodes=50,
                 kgrid=KGRID, poles=None, verbose=False, n_low=10):
        self.st = potassium_pair.setup(B, f_label, mf)
        self.a, self.eps = self.st["a"], self.st["eps"]
        self.ov = spin_overlaps(self.st)
        self.m = m = potassium.MASS
        self.E = -E_fac * EVDW
        self.kg = kg = kgrid
        n, nk = len(self.eps), len(kg)
        kap = lambda p: np.sqrt(m * abs(self.E) + 0.75 * p**2)
        k_lo, k_hi = kap(p_min) * 0.9, kap(p_max) * 1.001
        self.kd = find_poles(self.st, k_hi) if poles is None else np.asarray(poles)
        self.zd = -self.kd**2 / m
        tb = lambda z: (lambda T: (T + T.T) / 2)(potassium_pair.Solver(self.st, z=z).t_block(kg).reshape(nk * n, nk * n))
        # residues: G G^T = lim (z - z_d) t(z), from a symmetric difference around the pole
        self.G = []
        for zd in self.zd:
            dz = 1e-4 * abs(zd)
            R = 0.5 * dz * (tb(zd + dz) - tb(zd - dz))
            vals, vecs = np.linalg.eigh(R)
            i = np.argmax(np.abs(vals))
            self.G.append(vecs[:, i] * np.sqrt(abs(vals[i])) * (1 if vals[i] > 0 else 1j))
        # smooth part on nodes kept away from the poles
        nodes = np.unique(np.concatenate([np.logspace(np.log10(k_lo), -2, n_low),
                                          np.linspace(0.0101, k_hi, n_nodes)]))
        for kd in self.kd:                           # keep nodes at least 0.5 % away from a pole
            bad = np.abs(nodes / kd - 1) < 0.005
            nodes[bad] = kd * (1 + 0.006 * np.sign(nodes[bad] / kd - 1 + 1e-12))
        self.nodes = nodes
        Ts = []
        for j, kp in enumerate(nodes):
            z = -kp**2 / m
            T = tb(z) - sum(np.outer(G, G) / (z - zd) for G, zd in zip(self.G, self.zd)).real
            Ts.append(T)
            if verbose and j % 6 == 0:
                print(f"  smooth t node {j + 1}/{len(nodes)}", flush=True)
        self.Tspl = CubicSpline(np.log(nodes), np.array(Ts), axis=0)
        # spectator grid, augmented with the pole momenta q_d (zero regular weight)
        p, w = log_grid(N, p_min, p_max)
        self.qd = 2 * np.sqrt(np.maximum(-m * self.zd + m * self.E, 0)) / np.sqrt(3)   # Z(q_d) = z_d
        inside = (self.qd > p_min) & (self.qd < p_max)
        self.keep = np.flatnonzero(inside)
        self.p = np.concatenate([p, self.qd[self.keep]])
        self.w = np.concatenate([w, np.zeros(len(self.keep))])
        self.N0 = N
        self.kappa_p = kap(self.p)
        self.p_min, self.p_max = p_min, p_max

    def smooth_check(self, kappa):
        """Exact t minus the pole terms, against the spline, at an arbitrary kappa (validation)."""
        n, nk = len(self.eps), len(self.kg)
        z = -kappa**2 / self.m
        T = potassium_pair.Solver(self.st, z=z).t_block(self.kg).reshape(nk * n, nk * n)
        T = (T + T.T) / 2 - sum(np.outer(G, G) / (z - zd) for G, zd in zip(self.G, self.zd)).real
        S = self.Tspl(np.log(kappa))
        return np.abs(S - T).max() / np.abs(T).max()

    def operator(self, rank, nx=48):
        p, w, m, E, kg = self.p, self.w, self.m, self.E, self.kg
        Np, n, nk = len(p), len(self.eps), len(kg)
        sw = np.sqrt(np.repeat(k_weights(kg), n))
        # smooth expansion per spectator momentum
        H, D = [], []
        for kp in self.kappa_p:
            # term 0: the exact half-shell column through (k = 0, open channel), EST-like, which
            # carries the resonant low-momentum part (it scales with a); the remainder vanishes on
            # that row and column and is expanded with the measure k^2 dk
            Tz = self.Tspl(np.log(kp))
            u, t00 = Tz[:, 0].copy(), Tz[0, 0]
            rem = Tz - np.outer(u, u) / t00
            Mx = sw[:, None] * rem * sw[None, :]
            vals, vecs = np.linalg.eigh(Mx)
            order = np.argsort(-np.abs(vals))[:rank - 1]
            D.append(np.concatenate([[1 / t00], vals[order]]))
            H.append([u.reshape(nk, n)] + [(vecs[:, r] / sw).reshape(nk, n) for r in order])
        Gf = [G.reshape(nk, n) for G in (self.G[i] for i in self.keep)]
        P_ = len(Gf)
        T_ = rank + P_                                           # terms: smooth ones, then poles
        lkg = np.log(kg[1:])

        def mkspl(h):
            return [CubicSpline(lkg, h[1:, s]) for s in range(n)]

        def ev(spls, h, s, k):
            out = spls[s](np.log(np.clip(k, kg[1], kg[-1])))
            out = np.where(k < kg[1], h[0, s] + (h[1, s] - h[0, s]) * k / kg[1], out)
            return np.where(k > kg[-1], 0.0, out)

        Ssm = [[mkspl(H[j][c]) for c in range(rank)] for j in range(Np)]
        Spo = [mkspl(G) for G in Gf]

        def form(term, j, s, k):                                 # form factor of term at expansion point j
            if term < rank:
                return ev(Ssm[j][term], H[j][term], s, k)
            g = Gf[term - rank]
            return ev(Spo[term - rank], g, s, k)

        x, wx = np.polynomial.legendre.leggauss(nx)
        pairs = [(s, s2) for s in range(n) for s2 in range(n) if abs(self.ov[s, s2]) > 1e-12]
        big = np.zeros((T_ * Np, T_ * Np), complex)
        S = np.zeros(T_ * Np, complex)                            # driving term, three free atoms at rest
        Q, X = np.meshgrid(p, x, indexing="ij")
        Dm = np.array(D)                                          # (Np, rank)
        # incoming state |p = 0, q = 0>: strength and k = 0 open-channel overlap of every term at q -> 0
        d0 = [Dm[0, c] for c in range(rank)] + [4 * m / (3 * p[self.N0 + d] ** 2) for d in range(P_)]
        h0 = [H[0][c][0, 0] for c in range(rank)] + [g[0, 0] for g in Gf]
        for i in range(Np):
            P = p[i]
            kq1, kq2 = np.array([P / 2]), np.array([P])           # q = 0: no angular dependence
            for b in range(T_):
                for c in range(T_):
                    acc = 0j
                    for s, s2 in pairs:
                        acc += self.ov[s, s2] * form(b, i, s, kq1)[0] * form(c, 0, s2, kq2)[0] / (E - P**2 / m - self.eps[s2])
                    S[b * Np + i] += 2 * np.pi * 2 * acc * d0[c] * h0[c]
            k1 = np.sqrt(Q**2 + P**2 / 4 + P * Q * X)
            k2 = np.sqrt(Q**2 / 4 + P**2 + P * Q * X)
            base = E - (P**2 + Q**2 + P * Q * X) / m
            left = [[form(b, i, s, k1) for s in range(n)] for b in range(T_)]
            for c in range(T_):
                right = np.array([[form(c, j, s2, k2[j]) for j in range(Np)] for s2 in range(n)])  # (n, Np, nx)
                for b in range(T_):
                    Kern = np.zeros((Np, nx), complex)
                    for s, s2 in pairs:
                        Kern += self.ov[s, s2] * left[b][s] * right[s2] / (base - self.eps[s2])
                    g = 2 * np.pi * (Kern @ wx) * p**2                    # integrand in q (without weights)
                    if c < rank:
                        row = g * w * Dm[:, c]
                    else:                                                 # pole term: strength 1/(Z(q) - z_d + i0)
                        d = c - rank
                        jd = self.N0 + d                                  # index of q_d in the grid
                        qd = p[jd]
                        fac = 4 * m / 3
                        row = np.zeros(Np, complex)
                        reg = np.arange(self.N0)
                        row[reg] = fac * w[reg] / (qd**2 - p[reg] ** 2) * g[reg]
                        a_, b_ = self.p_min, self.p_max
                        pv = (np.log(abs((qd + b_) / (qd - b_))) - np.log(abs((qd + a_) / (qd - a_)))) / (2 * qd)
                        row[jd] = fac * (pv - 1j * np.pi / (2 * qd)) * g[jd] \
                            - fac * np.sum(w[reg] / (qd**2 - p[reg] ** 2)) * g[jd]
                    big[b * Np + i, c * Np:(c + 1) * Np] = row
        self._S, self._T, self._P = S, T_, P_
        return big

    def eigen(self, rank, **kw):
        lam = np.linalg.eigvals(self.operator(rank, **kw))
        return lam[np.argsort(-lam.real)]

    def recombination(self, rank, **kw):
        """Zero-energy recombination into each deep dimer, up to one common constant.

        Solves (1 - K) Y = S with S the incoming three-atom state; the amplitude into dimer d is
        the pole component at its on-shell momentum, Y_d(q_d), and the rate is q_d |Y_d(q_d)|^2.
        Returns (eigenvalues, rates per kept dimer)."""
        big = self.operator(rank, **kw)
        lam = np.linalg.eigvals(big)
        Np = len(self.p)
        Y = np.linalg.solve(np.eye(len(big)) - big, self._S)
        rank_ = self._T - self._P
        rates = np.array([self.qd[self.keep[d]] * abs(Y[(rank_ + d) * Np + self.N0 + d]) ** 2
                          for d in range(self._P)])
        return lam[np.argsort(-lam.real)], rates


# ====================================================================================================
# Section from fss_full.py
# ====================================================================================================
"""Fast operator for fss.FSS, so the expansion of the smooth pair t-matrix can run to high rank.

Same equation, same discretization and same terms as fss.FSS.operator (that one stays as the
reference: test() checks both agree to rounding). What changes is only how the matrix is built:
every form factor at an expansion point is one vector-valued cubic spline over log k (all terms and
all channels at once), and the angular integral is one einsum per row instead of nested loops.
Then, instead of every eigenvalue of a matrix that can reach ~10^4 x 10^4, one LU factorization of
(1 - K) gives both the recombination amplitude and the eigenvalues nearest 1 (shift-invert).
"""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse.linalg import LinearOperator, eigs


def expansion(X, rank):
    """Smooth terms per spectator point (as fss: half-shell column, then remainder eigenvectors)."""
    kg, n = X.kg, len(X.eps)
    nk = len(kg)
    sw = np.sqrt(np.repeat(k_weights(kg), n))
    H, D = [], []
    for kp in X.kappa_p:
        Tz = X.Tspl(np.log(kp))
        u, t00 = Tz[:, 0].copy(), Tz[0, 0]
        rem = Tz - np.outer(u, u) / t00
        vals, vecs = np.linalg.eigh(sw[:, None] * rem * sw[None, :])
        order = np.argsort(-np.abs(vals))[:rank - 1]          # rank = full_rank(X) keeps everything
        D.append(np.concatenate([[1 / t00], vals[order]]))
        H.append(np.concatenate([u[:, None], vecs[:, order] / sw[:, None]], axis=1).reshape(nk, n, rank))
    return H, np.array(D)


class Forms:
    """g[term, channel](k) at one expansion point: linear below kg[1], spline in log k, zero above kg[-1]."""

    def __init__(self, kg, h):                     # h: (nk, n, T)
        self.kg, self.h0, self.h1 = kg, h[0], h[1]
        self.spl = CubicSpline(np.log(kg[1:]), h[1:], axis=0)

    def __call__(self, k):                         # k: any shape -> shape + (n, T)
        kg = self.kg
        out = self.spl(np.log(np.clip(k, kg[1], kg[-1])))
        lo = (k < kg[1])[..., None, None]
        lin = self.h0 + (self.h1 - self.h0) * (k / kg[1])[..., None, None]
        out = np.where(lo, lin, out)
        return np.where((k > kg[-1])[..., None, None], 0.0, out)


def kept_unknowns(X, T_, rank):
    """Unknowns (term c, spectator point j) that can matter. At a pole point q_d every column is zero
    (zero quadrature weight) except the pole term's own, so the other unknowns there feed nothing back:
    dropping them leaves every nonzero eigenvalue and the recombination amplitudes unchanged, and makes
    the matrix about (1 + poles/N)^2 smaller."""
    Np = len(X.p)
    reg = np.arange(X.N0)
    idx = [c * Np + j for c in range(T_) for j in reg] + [(rank + d) * Np + X.N0 + d for d in range(T_ - rank)]
    return np.array(idx)


def fixed_operator(X, rank, nx=48, dtype=complex, reduced=False):
    p, w, m, E, kg = X.p, X.w, X.m, X.E, X.kg
    Np, n = len(p), len(X.eps)
    H, Dm = expansion(X, rank)
    Gf = np.array([X.G[i].reshape(len(kg), n) for i in X.keep])          # (P, nk, n)
    P_ = len(Gf)
    T_ = rank + P_
    poles = np.transpose(Gf, (1, 2, 0)) if P_ else np.zeros((len(kg), n, 0))
    forms = [Forms(kg, np.concatenate([H[j], poles], axis=2)) for j in range(Np)]
    x, wx = np.polynomial.legendre.leggauss(nx)
    ov, eps = X.ov, X.eps
    keep = kept_unknowns(X, T_, rank) if reduced else np.arange(T_ * Np)
    where = np.full(T_ * Np, -1)
    where[keep] = np.arange(len(keep))
    big = np.zeros((len(keep), len(keep)), dtype, order="F")   # Fortran order: the LU then needs no copy
    S = np.zeros(T_ * Np, complex)
    reg = np.arange(X.N0)
    d0 = np.concatenate([Dm[0], [4 * m / (3 * p[X.N0 + d] ** 2) for d in range(P_)]])
    f0 = forms[0](np.array(0.0))[0]                                       # (T,) open channel at k = 0
    for i in range(Np):
        P = p[i]
        # driving term (three atoms at rest): q = 0
        l0 = forms[i](np.array(P / 2))                                    # (n, T)
        r0 = forms[0](np.array(P))                                        # (n, T)
        den0 = 1 / (E - P**2 / m - eps)                                   # (n,)
        S[np.arange(T_) * Np + i] = 2 * np.pi * 2 * np.einsum("sb,st,tc,t,c->b", l0, ov, r0, den0, d0 * f0)
        Q, Xc = np.meshgrid(p, x, indexing="ij")
        k1 = np.sqrt(Q**2 + P**2 / 4 + P * Q * Xc)
        k2 = np.sqrt(Q**2 / 4 + P**2 + P * Q * Xc)
        base = E - (P**2 + Q**2 + P * Q * Xc) / m                         # (Np, nx)
        left = forms[i](k1)                                               # (Np, nx, n, T)
        right = np.array([forms[j](k2[j]) for j in range(Np)])            # (Np, nx, n, T)
        prop = 1 / (base[:, :, None] - eps[None, None, :])                # (Np, nx, n)
        rp = np.einsum("st,jxtc,jxt->jxsc", ov, right, prop)              # sum over the right channel
        lw = (left * wx[None, :, None, None]).reshape(Np, -1, T_)        # (Np, nx n, T)
        g = 2 * np.pi * np.transpose(np.matmul(np.transpose(lw, (0, 2, 1)), rp.reshape(Np, -1, T_)), (1, 2, 0)) * p**2   # (T, T, Np)
        rows = np.zeros((T_, T_, Np), complex)
        rows[:, :rank] = g[:, :rank] * (w * Dm[:, :rank].T)[None]
        for d in range(P_):
            c = rank + d
            jd = X.N0 + d
            qd = p[jd]
            fac = 4 * m / 3
            rows[:, c, reg] = fac * w[reg] / (qd**2 - p[reg] ** 2) * g[:, c, reg]
            pv = (np.log(abs((qd + X.p_max) / (qd - X.p_max))) - np.log(abs((qd + X.p_min) / (qd - X.p_min)))) / (2 * qd)
            rows[:, c, jd] = fac * (pv - 1j * np.pi / (2 * qd)) * g[:, c, jd] - fac * np.sum(w[reg] / (qd**2 - p[reg] ** 2)) * g[:, c, jd]
        rr = np.arange(T_) * Np + i
        mine = where[rr] >= 0
        big[where[rr[mine]], :] = rows.reshape(T_, T_ * Np)[mine][:, keep]
    X._S, X._T, X._P, X._keep, X._where = S[keep], T_, P_, keep, where
    return big


def set_grid(X, N, p_min=None, p_max=None):
    """New spectator grid on an existing table (the pair t-matrix does not depend on it), as fss.FSS."""
    p_min = X.p_min if p_min is None else p_min
    p_max = X.p_max if p_max is None else p_max
    p, w = log_grid(N, p_min, p_max)
    inside = (X.qd > p_min) & (X.qd < p_max)
    X.keep = np.flatnonzero(inside)
    X.p = np.concatenate([p, X.qd[X.keep]])
    X.w = np.concatenate([w, np.zeros(len(X.keep))])
    X.N0, X.p_min, X.p_max = N, p_min, p_max
    X.kappa_p = np.sqrt(X.m * abs(X.E) + 0.75 * X.p**2)
    return X


def fixed_full_rank(X):
    """Rank with no truncation of the smooth part: every pair momentum and channel."""
    return len(X.kg) * len(X.eps)


def solve(X, rank, n_eig=4, nx=48, dtype=complex, reduced=True):
    """LU of (1 - K): eigenvalues of K nearest 1 (shift-invert) and recombination rates (as fss)."""
    M = fixed_operator(X, rank, nx, dtype, reduced)     # K, turned into 1 - K in place (one big array only)
    M *= -1
    M[np.diag_indices_from(M)] += 1
    lu = lu_factor(M, overwrite_a=True, check_finite=False)
    Y = lu_solve(lu, X._S.astype(dtype))
    Np = len(X.p)
    rank_ = X._T - X._P
    rates = np.array([X.qd[X.keep[d]] * abs(Y[X._where[(rank_ + d) * Np + X.N0 + d]]) ** 2 for d in range(X._P)])
    op = LinearOperator(M.shape, matvec=lambda v: -lu_solve(lu, v.astype(dtype)), dtype=dtype)   # (K - 1)^-1
    mu = eigs(op, k=n_eig, which="LM", return_eigenvectors=False)
    lam = 1 + 1 / mu
    return lam[np.argsort(np.abs(lam - 1))], rates


def test(X, rank=8):
    """fss.operator against this one, same X."""
    a = X.operator(rank)
    b = fixed_operator(X, rank, reduced=False)
    return np.abs(a - b).max() / np.abs(a).max()


# ====================================================================================================
# Section from fms.py
# ====================================================================================================
"""Three 39K atoms with the full three-atom spin structure (all spectator spin states).

Generalizes fss.py: the spectator atom may sit in any atomic state c compatible with the
total projection M3 = 3 m_in; the pair then lives in the spin sector M2 = M3 - m_c, at the
absolute pair energy Z_c(p) = 3 E_in + E - E_c - 3 p^2/(4m). For every sector the exact s-wave
t-matrix is t = sum_d G_d G_d^T/(z - z_d) + t_s(z) (deep-dimer poles exact, smooth part
interpolated in kappa = sqrt(m (e0 - z)), e0 the sector's lowest threshold).

  Y_{c,b}(p) = sum_{c',t} int d^3q K^{cc'}_{bt}(p,q) d^{c'}_t(Z_c'(q)) Y_{c',t}(q)
  K^{cc'}_{bt} = sum_{s in S_c, s' in S_c'} h^c_{b s}(|q+p/2|) h^c'_{t s'}(|q/2+p|)
                 <s,c| P+ + P- |s',c'> / (E - (p^2+q^2+p.q)/m - (e_s' + E_c' - 3 E_in))

Pole terms: the q integral through 1/(Z_c'(q) - z_d + i0) by subtraction, the value at q_d
obtained by three-point interpolation in log q (no extra unknowns). Spin-exchange model of
Secker et al. (their FMS), s wave only. Atomic units, energies E relative to 3 E_in.
"""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

LABELS = [(1, -1), (1, 0), (1, 1), (2, -2), (2, -1), (2, 0), (2, 1), (2, 2)]
KG = np.concatenate([[0.0], np.logspace(-5, -2, 8)[:-1], np.linspace(0.01, 0.7, 40)])


def atoms(B):
    out = {}
    for f, m in LABELS:
        e, v = potassium.atom_state(B, f, m)
        out[(f, m)] = (e, v, m)
    return out


class Sector:
    """Exact t-matrix of one pair spin sector over a kappa window, poles separated."""

    def __init__(self, B, M2, k_lo, k_hi, kg, n_nodes=36, verbose=False):
        self.st = potassium_pair.setup_sector(B, M2)
        self.eps = self.st["eps"]
        self.e0 = self.eps.min()
        self.kg = kg
        m = potassium.MASS
        n, nk = len(self.eps), len(kg)
        z_of = lambda kp: self.e0 - kp**2 / m

        def inv_dom(kp):
            T = potassium_pair.Solver(self.st, z=z_of(kp), R_max=600.0).t_block(np.array([0.0]))[0, :, 0, :]
            lam = np.linalg.eigvalsh((T + T.T) / 2)
            return 1.0 / lam[np.argmax(np.abs(lam))]

        scan = np.unique(np.concatenate([np.logspace(np.log10(max(k_lo, 1e-6)), np.log10(max(min(0.01, k_hi), k_lo * 1.01)), 30),
                                         np.linspace(max(0.0101, k_lo), k_hi, max(int((k_hi - k_lo) / 0.001), 20))]))
        scan = scan[(scan >= k_lo) & (scan <= k_hi)]
        v = np.array([inv_dom(k) for k in scan])
        med = np.median(np.abs(v))
        poles = []
        for i in range(len(scan) - 1):
            if np.sign(v[i]) != np.sign(v[i + 1]) and min(abs(v[i]), abs(v[i + 1])) < 0.2 * med:
                try:
                    poles.append(brentq(inv_dom, scan[i], scan[i + 1], xtol=1e-12))
                except ValueError:
                    pass
        self.kd = np.array(poles)
        self.zd = z_of(self.kd)
        tb = lambda z: (lambda T: (T + T.T) / 2)(potassium_pair.Solver(self.st, z=z).t_block(kg).reshape(nk * n, nk * n))
        self.G = []
        for zd in self.zd:
            dz = 1e-4 * max(abs(zd - self.e0), 1e-3 * EVDW)
            R = 0.5 * dz * (tb(zd + dz) - tb(zd - dz))
            vals, vecs = np.linalg.eigh((R + R.T) / 2)
            i = np.argmax(np.abs(vals))
            self.G.append((vecs[:, i] * np.sqrt(abs(vals[i])) * (1 if vals[i] > 0 else 1j)).reshape(nk, n))
        nodes = np.unique(np.concatenate([np.logspace(np.log10(k_lo), np.log10(max(min(0.01, k_hi), k_lo * 1.01)), 8),
                                          np.linspace(max(0.0101, k_lo), k_hi, n_nodes)]))
        for kd in self.kd:                       # no node within 0.5 % of a pole: drop those, flank the pole
            nodes = nodes[np.abs(nodes / kd - 1) >= 0.005]
            flank = kd * np.array([0.994, 1.006])
            nodes = np.concatenate([nodes, flank[(flank > nodes.min() * 0.999) & (flank < nodes.max() * 1.001)]])
        nodes = np.unique(nodes)
        nodes = nodes[np.concatenate([[True], np.diff(np.log(nodes)) > 1e-3])]
        Ts = []
        for j, kp in enumerate(nodes):
            z = z_of(kp)
            T = tb(z) - sum(np.outer(G.ravel(), G.ravel()) / (z - zd) for G, zd in zip(self.G, self.zd)).real
            Ts.append(T)
            if verbose and j % 8 == 0:
                print(f"    sector M2={M2}: node {j + 1}/{len(nodes)} ({len(self.kd)} poles)", flush=True)
        self.spl = CubicSpline(np.log(nodes), np.array(Ts), axis=0)
        self.k_lo, self.k_hi = nodes[0], nodes[-1]

    def smooth(self, kappa):
        return self.spl(np.log(np.clip(kappa, self.k_lo, self.k_hi)))



# ====================================================================================================
# Section from fms_full.py
# ====================================================================================================
"""Free spectating spin: the third atom may sit in any atomic state, untruncated where it matters.

Same equation as fms.py (the spin-exchange model with every spectator state c compatible with the
total projection M3 = 3 m_in; the pair then lives in the sector M2 = M3 - m_c at the absolute pair
energy Z_c(q) = 3 E_in + E - E_c - 3 q^2/(4m)), discretized as fss.py / fss_full.py:

  - one block of unknowns per spectator state c, each with its own spectator grid;
  - the incoming block (c = incoming state) is the validated fixed-spectator table (fss.FSS),
    expanded to full rank, so with only that block this reproduces fss_full exactly;
  - every other block uses the exact t-matrix of its sector (fms.Sector), deep-dimer poles
    separated and treated by subtraction (pole momenta added to the grid with zero weight),
    the smooth part expanded per spectator point to a rank that is varied to show convergence;
  - unknowns at a pole point other than that pole's own term are dropped (they feed nothing back).

Kernel between a row block a (spectator c at p) and a column block b (spectator c' at q):
  K_ab = 2 pi int dx sum_{s,s'} h^a_{b s}(|q + p/2|) O^{cc'}_{s s'} h^b_{t s'}(|q/2 + p|)
         / (E - (p^2 + q^2 + p q x)/m - shift^b_{s'}),    shift^b_{s'} = e_{s'} + E_c' - 3 E_in,
with O^{cc'} = <s,c| P+ + P- |s',c'> from the three-atom spin vectors. Atomic units; E relative to
3 E_in (just below the three-atom threshold).
"""
import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse.linalg import LinearOperator, eigs

RVDW = 64.61156406676353


class Block:
    """Unknowns of one spectator state: grid, pair channels, terms (smooth expansion + poles)."""

    def __init__(self, c, Ec, vec, shift, p, w, N0, qd, G, kg, H, D, p_min, p_max):
        self.c, self.Ec, self.vec, self.shift = c, Ec, vec, shift
        self.p, self.w, self.N0, self.qd, self.kg = p, w, N0, np.asarray(qd), kg
        self.n = len(shift)
        self.rank = D.shape[1]
        self.P = len(qd)
        self.T = self.rank + self.P
        self.D = D
        self.p_min, self.p_max = p_min, p_max
        poles = np.transpose(np.array(G), (1, 2, 0)) if self.P else np.zeros((len(kg), self.n, 0))
        self.forms = [Forms(kg, np.concatenate([H[j], poles], axis=2)) for j in range(len(p))]
        Np = len(p)
        reg = np.arange(N0)
        self.keep = np.array([t * Np + j for t in range(self.T) for j in reg]
                             + [(self.rank + d) * Np + N0 + d for d in range(self.P)])


def incoming_block(X, rank=None):
    """The fixed-spectator table as the incoming block (spectator in the incoming atomic state)."""
    rank = fixed_full_rank(X) if rank is None else rank
    H, D = expansion(X, rank)
    G = [X.G[i].reshape(len(X.kg), len(X.eps)) for i in X.keep]
    pair = (X.st["C"] @ X.st["X"]).T
    vec = np.array([np.kron(v, X.st["v_atom"]) for v in pair])
    return Block("in", 0.0, vec, X.eps.copy(), X.p, X.w, X.N0, X.qd[X.keep], G, X.kg, H, D, X.p_min, X.p_max)


def closed_block(B, c, M3, E_in, E, rank, N, p_min, p_max, sectors, verbose=False):
    """Spectator in atomic state c (absolute energies), pair in sector M3 - m_c, exact t-matrix."""
    m = potassium.MASS
    Ec, vc = potassium.atom_state(B, *c)
    M2 = M3 - c[1]
    Eabs = 3 * E_in + E
    if M2 not in sectors or not sectors[M2].covers(Eabs - Ec, p_min, p_max):
        e0 = np.linalg.eigvalsh(potassium.two_atom_operators(B, M2)[0]).min()
        need = [np.sqrt(m * (e0 - (Eabs - Ec - 0.75 * q**2 / m))) for q in (p_min, p_max)]
        lo, hi = need[0] * 0.95, need[1] * 1.001
        if M2 in sectors:                                  # widen an existing window
            lo, hi = min(lo, sectors[M2].k_lo), max(hi, sectors[M2].k_hi)
        if verbose:
            print(f"  sector M2={M2}: kappa {lo:.3e} .. {hi:.3f}", flush=True)
        sectors[M2] = Sector(B, M2, lo, hi, KG, verbose=verbose)
        sectors[M2].covers = (lambda S: lambda Zq0, a_, b_: S.k_lo <= np.sqrt(m * (S.e0 - Zq0)) * 0.999
                              and S.k_hi >= np.sqrt(m * (S.e0 - Zq0) + 0.75 * b_**2))(sectors[M2])
    sec = sectors[M2]
    kg, n = sec.kg, len(sec.eps)
    nk = len(kg)
    p, w = log_grid(N, p_min, p_max)
    qd_all = np.sqrt(np.maximum(4 * m / 3 * (Eabs - Ec - sec.zd), 0))
    inside = np.flatnonzero((qd_all > p_min) & (qd_all < p_max))
    qd = qd_all[inside]
    G = [sec.G[i] for i in inside]
    p = np.concatenate([p, qd])
    w = np.concatenate([w, np.zeros(len(qd))])
    kap = np.sqrt(m * (sec.e0 - (Eabs - Ec - 0.75 * p**2 / m)))
    sw = np.sqrt(np.repeat(k_weights(kg), n))
    rank = min(rank, nk * n)                          # full rank of this sector
    H, D = [], []
    for kp in kap:
        Tz = sec.smooth(kp)
        u, t00 = Tz[:, 0].copy(), Tz[0, 0]
        if rank >= 1 and abs(t00) > 1e-6 * np.abs(Tz).max():
            rem = Tz - np.outer(u, u) / t00
            vals, vecs = np.linalg.eigh(sw[:, None] * rem * sw[None, :])
            order = np.argsort(-np.abs(vals))[:rank - 1]
            D.append(np.concatenate([[1 / t00], vals[order]]))
            H.append(np.concatenate([u[:, None], vecs[:, order] / sw[:, None]], axis=1).reshape(nk, n, rank))
        else:
            vals, vecs = np.linalg.eigh(sw[:, None] * Tz * sw[None, :])
            order = np.argsort(-np.abs(vals))[:rank]
            D.append(vals[order])
            H.append((vecs[:, order] / sw[:, None]).reshape(nk, n, rank))
    pair = (sec.st["C"] @ sec.st["X"]).T
    vec = np.array([np.kron(v, vc) for v in pair])
    shift = sec.eps + Ec - 3 * E_in
    return Block(c, Ec, vec, shift, p, w, N, qd, G, kg, H, np.array(D), p_min, p_max)


def overlap(A, Bv):
    """<s,c| P+ + P- |s',c'> between the three-atom spin vectors of two blocks."""
    t = Bv.reshape(len(Bv), 8, 8, 8)
    plus = t.transpose(0, 3, 1, 2).reshape(len(Bv), 512)
    minus = t.transpose(0, 2, 3, 1).reshape(len(Bv), 512)
    return A @ plus.T + A @ minus.T


def free_operator(blocks, E, nx=48, couple=1.0, rows=None, cols=None):
    """couple scales every block-to-block term (1 = the physical equation; 0 = blocks decoupled), used to
    follow an eigenvalue continuously from the fixed-spectator one."""
    m = potassium.MASS
    x, wx = np.polynomial.legendre.leggauss(nx)
    rows = list(range(len(blocks))) if rows is None else list(rows)     # block indices kept as rows / columns
    cols = list(range(len(blocks))) if cols is None else list(cols)
    roff = dict(zip(rows, np.cumsum([0] + [len(blocks[i].keep) for i in rows])))
    coff = dict(zip(cols, np.cumsum([0] + [len(blocks[i].keep) for i in cols])))
    nr = sum(len(blocks[i].keep) for i in rows)
    nc = sum(len(blocks[i].keep) for i in cols)
    big = np.zeros((nr, nc), complex, order="F")
    for ia, a in enumerate(blocks):
        if ia not in rows:
            continue
        Npa = len(a.p)
        wa = np.full(a.T * Npa, -1)
        wa[a.keep] = np.arange(len(a.keep))
        for ib, b in enumerate(blocks):
            if ib not in cols:
                continue
            O = overlap(a.vec, b.vec)
            if np.abs(O).max() < 1e-12:
                continue
            q, Nq = b.p, len(b.p)
            reg = np.arange(b.N0)
            Q, Xc = np.meshgrid(q, x, indexing="ij")
            for i in range(Npa):
                P = a.p[i]
                k1 = np.sqrt(Q**2 + P**2 / 4 + P * Q * Xc)
                k2 = np.sqrt(Q**2 / 4 + P**2 + P * Q * Xc)
                base = E - (P**2 + Q**2 + P * Q * Xc) / m
                left = a.forms[i](k1)                                         # (Nq, nx, na, Ta)
                right = np.array([b.forms[j](k2[j]) for j in range(Nq)])      # (Nq, nx, nb, Tb)
                prop = 1 / (base[:, :, None] - b.shift[None, None, :])
                rp = np.einsum("st,jxtc,jxt->jxsc", O, right, prop)
                lw = (left * wx[None, :, None, None]).reshape(Nq, -1, a.T)
                g = 2 * np.pi * np.transpose(np.matmul(np.transpose(lw, (0, 2, 1)), rp.reshape(Nq, -1, b.T)), (1, 2, 0)) * q**2
                rws = np.zeros((a.T, b.T, Nq), complex)
                rws[:, :b.rank] = g[:, :b.rank] * (b.w * b.D.T)[None]
                for d in range(b.P):
                    cc = b.rank + d
                    jd = b.N0 + d
                    qd = q[jd]
                    fac = 4 * m / 3
                    rws[:, cc, reg] = fac * b.w[reg] / (qd**2 - q[reg]**2) * g[:, cc, reg]
                    pv = (np.log(abs((qd + b.p_max) / (qd - b.p_max))) - np.log(abs((qd + b.p_min) / (qd - b.p_min)))) / (2 * qd)
                    rws[:, cc, jd] = fac * (pv - 1j * np.pi / (2 * qd)) * g[:, cc, jd] \
                        - fac * np.sum(b.w[reg] / (qd**2 - q[reg]**2)) * g[:, cc, jd]
                rr = np.arange(a.T) * Npa + i
                mine = wa[rr] >= 0
                fac_ab = 1.0 if ia == ib else couple
                big[roff[ia] + wa[rr[mine]], coff[ib]:coff[ib] + len(b.keep)] = fac_ab * rws.reshape(a.T, b.T * Nq)[mine][:, b.keep]
    return big


def free_near_one(blocks, E, n_eig=8, nx=48, couple=1.0):
    """Eigenvalues of K nearest 1 from one LU of (1 - K) (shift-invert)."""
    M = free_operator(blocks, E, nx, couple)
    M *= -1
    M[np.diag_indices_from(M)] += 1
    lu = lu_factor(M, overwrite_a=True, check_finite=False)
    op = LinearOperator(M.shape, matvec=lambda v: -lu_solve(lu, v.astype(complex)), dtype=complex)
    mu = eigs(op, k=n_eig, which="LM", return_eigenvectors=False)
    lam = 1 + 1 / mu
    return lam[np.argsort(np.abs(lam - 1))]


def effective(blocks, E, n_eig=8, nx=48, couple=1.0):
    """Eigenvalues near 1 of the incoming block's effective kernel, the other blocks eliminated exactly:
    K_eff = K_00 + K_0c (1 - K_cc)^-1 K_c0. det(1 - K) = 0 exactly where K_eff has eigenvalue 1, and
    K_eff -> K_00 (fixed spectator) as couple -> 0, so the Efimov eigenvalue can be followed without the
    crowd of closed-block eigenvalues near 1."""
    M = free_operator(blocks, E, nx, couple)
    n0 = len(blocks[0].keep)
    A = -M[n0:, n0:]
    A[np.diag_indices_from(A)] += 1
    Y = lu_solve(lu_factor(A, overwrite_a=True, check_finite=False), M[n0:, :n0], check_finite=False)
    Keff = M[:n0, :n0] + M[:n0, n0:] @ Y
    del M, Y
    Keff *= -1
    Keff[np.diag_indices_from(Keff)] += 1
    lu = lu_factor(Keff, overwrite_a=True, check_finite=False)
    op = LinearOperator(Keff.shape, matvec=lambda v: -lu_solve(lu, v.astype(complex)), dtype=complex)
    mu = eigs(op, k=n_eig, which="LM", return_eigenvectors=False)
    lam = 1 + 1 / mu
    return lam[np.argsort(np.abs(lam - 1))]


def effective_lean(blocks, E, n_eig=8, nx=48, couple=1.0, chunk=2000):
    """As effective(), built block by block so the peak memory is about one copy of K (no full-matrix
    temporaries): LU of (1 - K_cc) in place, Y = (1 - K_cc)^-1 K_c0 over K_c0, K_00 += K_0c Y in column
    chunks, then the shift-invert eigenvalues of K_00."""
    import gc
    c = list(range(1, len(blocks)))
    A = free_operator(blocks, E, nx, couple, rows=c, cols=c)
    A *= -1
    A[np.diag_indices_from(A)] += 1
    lu_c = lu_factor(A, overwrite_a=True, check_finite=False)
    Y = free_operator(blocks, E, nx, couple, rows=c, cols=[0])
    Y = lu_solve(lu_c, Y, overwrite_b=True, check_finite=False)
    del lu_c, A
    gc.collect()
    K0c = free_operator(blocks, E, nx, couple, rows=[0], cols=c)
    K = free_operator(blocks, E, nx, couple, rows=[0], cols=[0])
    for j in range(0, K.shape[1], chunk):
        K[:, j:j + chunk] += K0c @ Y[:, j:j + chunk]
    del K0c, Y
    gc.collect()
    K *= -1
    K[np.diag_indices_from(K)] += 1
    lu = lu_factor(K, overwrite_a=True, check_finite=False)
    op = LinearOperator(K.shape, matvec=lambda v: -lu_solve(lu, v.astype(complex)), dtype=complex)
    mu = eigs(op, k=n_eig, which="LM", return_eigenvectors=False)
    lam = 1 + 1 / mu
    return lam[np.argsort(np.abs(lam - 1))]


def spectators(B, f_label, mf):
    """Atomic states c with |M3 - m_c| <= 4, the incoming one first."""
    M3 = 3 * mf
    out = [c for c in LABELS if abs(M3 - c[1]) <= 4 and c != (f_label, mf)]
    return out


# ====================================================================================================
# Section from fullt_open.py
# ====================================================================================================
"""Exact pair t-matrix in the truncation of the separable model that reproduces Etrych.

Three identical 39K atoms, fixed spectating spin, and only the open (entrance) channel in the exchange
kernel, exactly as est.py in its "multichannel" form (closed channels inside the pair propagator, kernel
restricted to |aa,a>, spin overlap 2). The difference is the pair t-matrix: here the exact s-wave t(z),
open-open block, with every closed channel inside it (offshell.Solver), instead of the rank-one
Ernst-Shakin-Thaler form g tau(z) g. Deep-dimer poles are isolated and integrated by subtraction as in
fss.py:
    t00(k', k; z) = sum_d G_d(k') G_d(k) / (z - z_d) + t_s(k', k; z),
t_s interpolated in log kappa (kappa = sqrt(-m z)) and expanded at each spectator energy as the exact
half-shell column (term 0) plus the leading eigenvectors of the remainder (measure k^2 dk).
A trimer at energy E is an eigenvalue 1 of the kernel; with deep dimers open the eigenvalue is complex.
Atomic units, plane waves (2 pi)^-3/2, pair kinetic energy k^2/m, energies from the incoming threshold.

Each expansion is one vector-valued cubic spline in log k (all its terms at once), evaluated with the
conventions of fss.py: linear between k = 0 and the first nonzero grid point, zero beyond the grid.
Terms come from a provider: the exact t (class OpenExact) or the separable form (class Separable, which must
reproduce est.py).
"""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

M = potassium.MASS


def t00_at(st, kg, z, kw):
    """t(k', open; k, open; z) on the pair grid kg, symmetrized; one back-substitution per k."""
    S = potassium_pair.Solver(st, z=z, **kw)
    r = S.r
    Sin = np.array([r if k == 0 else np.sin(k * r) / k for k in kg]) * S.wq[None, :]
    T = np.empty((len(kg), len(kg)))
    for j, k in enumerate(kg):
        Vpsi = np.einsum("rj,rj->r", S.V[:, 0, :], S.psi(0, k))              # open row of V psi
        T[:, j] = Sin @ Vpsi / (2 * np.pi**2)
    return (T + T.T) / 2


_WORKER = {}


def _init_worker(st, kg, kw):
    """Each worker receives the two-body setup once (about 4 MB), not once per energy."""
    _WORKER.update(st=st, kg=kg, kw=kw)


def _t00_worker(z):
    return t00_at(_WORKER["st"], _WORKER["kg"], z, _WORKER["kw"])


def _inv_worker(z):
    return inv_t00_zero(_WORKER["st"], z, _WORKER["kw"])


def inv_t00_zero(st, z, kw):
    """1 / t00(0, 0; z): its zeros with a sign change are the deep dimers seen by the open channel."""
    S = potassium_pair.Solver(st, z=z, **kw)
    Vpsi = np.einsum("rj,rj->r", S.V[:, 0, :], S.psi(0, 0.0))
    return 2 * np.pi**2 / ((S.r * S.wq) @ Vpsi)


class OpenExact:
    """Open-open block of the exact multichannel s-wave t(z), poles subtracted, smooth part splined.
    workers: the independent pair energies are computed in that many processes (each gets the
    two-body setup once)."""

    def __init__(self, B, f_label=1, mf=-1, kappa_lo=3e-6, kappa_hi=0.53, n_low=24, n_nodes=50,
                 kgrid=KGRID, poles=None, solver_kw=None, verbose=False, workers=1):
        self.B, self.kg, self.workers = B, kgrid, workers
        self.st = potassium_pair.setup(B, f_label, mf)
        self.a = self.st["a"]
        self.kw = solver_kw or {}
        self.kd = self.find_poles(kappa_hi) if poles is None else np.asarray(poles)
        self.zd = -self.kd**2 / M
        self.G = []
        zs = [zd * (1 + s * 1e-4) for zd in self.zd for s in (-1, 1)]
        tz = self.t00_many(zs)
        for n, zd in enumerate(self.zd):           # residue of t00 at the pole: rank one, G G^T
            dz = 1e-4 * abs(zd)
            R = 0.5 * dz * (tz[2 * n] - tz[2 * n + 1])   # tz[2n] at zd + dz (zd < 0), as fss.py: t ~ R/(z - zd)
            vals, vecs = np.linalg.eigh(R)
            i = np.argmax(np.abs(vals))
            self.G.append(vecs[:, i] * np.sqrt(abs(vals[i])) * (1 if vals[i] > 0 else 1j))
        nodes = np.unique(np.concatenate([np.logspace(np.log10(kappa_lo), -2, n_low),
                                          np.linspace(0.0101, kappa_hi, n_nodes)]))
        for kd in self.kd:                         # nodes at least 0.5 % away from every pole
            bad = np.abs(nodes / kd - 1) < 0.005
            nodes[bad] = kd * (1 + 0.006 * np.sign(nodes[bad] / kd - 1 + 1e-12))
        self.nodes = nodes
        zs = [-kp**2 / M for kp in nodes]
        Ts = [t - sum(np.outer(G, G) / (z - zd) for G, zd in zip(self.G, self.zd)).real
              for z, t in zip(zs, self.t00_many(zs))]
        if verbose:
            print(f"  {len(nodes)} smooth nodes done", flush=True)
        self.spl = CubicSpline(np.log(nodes), np.array(Ts), axis=0)
        self.kappa_range = (nodes[0], nodes[-1])

    def _map(self, worker, serial, zs):
        if self.workers <= 1:
            return [serial(z) for z in zs]
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(self.workers, initializer=_init_worker, initargs=(self.st, self.kg, self.kw)) as pool:
            return list(pool.map(worker, zs, chunksize=4))

    def t00_many(self, zs):
        n = len(zs)
        return self._map(_t00_worker, lambda z: t00_at(self.st, self.kg, z, self.kw), zs)

    def t00(self, z):
        return t00_at(self.st, self.kg, z, self.kw)

    def find_poles(self, kappa_max, kappa_min=1e-4):
        """Deep dimers seen by the open channel: sign changes of 1/t00(0, 0; z) that are zeros, not poles."""
        inv = lambda kp: inv_t00_zero(self.st, -kp**2 / M, self.kw)
        kap = np.concatenate([np.logspace(np.log10(kappa_min), -2, 40),
                              np.linspace(0.0101, kappa_max, max(int(kappa_max / 0.001), 50))])
        v = np.array(self._map(_inv_worker, lambda z: inv_t00_zero(self.st, z, self.kw), [-k**2 / M for k in kap]))
        med = np.median(np.abs(v))
        out = []
        for i in range(len(kap) - 1):
            if np.sign(v[i]) != np.sign(v[i + 1]) and min(abs(v[i]), abs(v[i + 1])) < 0.2 * med:
                try:
                    out.append(brentq(inv, kap[i], kap[i + 1], xtol=1e-12))
                except ValueError:
                    pass
        return np.array(out)

    def terms(self, kappa, rank):
        """Smooth part at pair energy -kappa^2/m: form factors H (nk, rank) and strengths d (rank)."""
        Tz = self.spl(np.log(kappa))
        u, t00 = Tz[:, 0].copy(), Tz[0, 0]
        rem = Tz - np.outer(u, u) / t00
        sw = np.sqrt(k_weights(self.kg))
        vals, vecs = np.linalg.eigh(sw[:, None] * rem * sw[None, :])
        order = np.argsort(-np.abs(vals))[:rank - 1]
        H = np.column_stack([u] + [vecs[:, r] / sw for r in order])
        return H, np.concatenate([[1 / t00], vals[order]])


class Separable:
    """The rank-one form of est.py ("multichannel": closed channels in tau, open-channel form factor),
    tabulated on the given pair grid; no deep dimers. Must give est.py's numbers."""

    def __init__(self, B, f_label=1, mf=-1, kgrid=KGRID):
        self.est = Model(B, f_label, mf)
        self.kg, self.a = kgrid, self.est.a
        self.g = self.est.gs(0, kgrid)
        self.kd, self.zd, self.G = np.array([]), np.array([]), []
        self.kappa_range = (0.0, np.inf)

    def terms(self, kappa, rank=1):
        tau = 1 / self.est.tau_inv(np.array([-kappa**2 / M]))[0]
        return self.g[:, None], np.array([tau])


def open_operator(model, E, rank, N=60, p_min=1e-6, p_max=0.6, nx=48):
    """Kernel K (complex when deep dimers are present) of Y = K Y on the spectator grid augmented with
    the on-shell momenta q_d of the deep dimers. Same equation as fss.py with the kernel restricted to
    the open channel (spin overlap 2)."""
    kg = model.kg
    p, w = log_grid(N, p_min, p_max)
    qd_all = 2 * np.sqrt(np.maximum(M * (E - model.zd), 0)) / np.sqrt(3) if len(model.zd) else np.array([])
    keep = np.flatnonzero((qd_all > p_min) & (qd_all < p_max))
    p = np.concatenate([p, qd_all[keep]])
    w = np.concatenate([w, np.zeros(len(keep))])
    Np, P_ = len(p), len(keep)
    kap = np.sqrt(M * abs(E) + 0.75 * p**2)
    lo, hi = model.kappa_range
    if kap.min() < lo * 0.999 or kap.max() > hi * 1.001:
        raise ValueError(f"spectator kappa range [{kap.min():.3g}, {kap.max():.3g}] outside the table [{lo:.3g}, {hi:.3g}]")
    HD = [model.terms(k, rank) for k in kap]
    R = HD[0][0].shape[1]
    T_ = R + P_
    Hs = np.zeros((Np, len(kg), T_), complex)
    Dm = np.zeros((Np, R), complex)
    for j, (H, d) in enumerate(HD):
        Hs[j, :, :R], Dm[j] = H, d
    for t, dd in enumerate(keep):
        Hs[:, :, R + t] = model.G[dd][None, :]
    x, wx = np.polynomial.legendre.leggauss(nx)
    big = np.zeros((T_ * Np, T_ * Np), complex)
    fac = 4 * M / 3
    reg = np.arange(N)
    lkg = np.log(kg[1:])
    spl = [CubicSpline(lkg, Hs[j, 1:, :], axis=0) for j in range(Np)]     # one vector-valued spline per point

    def ev(j, k):                                                        # all terms of expansion j at momenta k
        out = spl[j](np.log(np.clip(k, kg[1], kg[-1])))
        low = k < kg[1]
        out[low] = Hs[j, 0] + np.outer(k[low] / kg[1], Hs[j, 1] - Hs[j, 0])
        out[k > kg[-1]] = 0.0
        return out

    for i in range(Np):
        P = p[i]
        k1 = np.sqrt(p[:, None]**2 + P**2 / 4 + P * p[:, None] * x[None, :])    # |q + p/2|, (Np, nx)
        k2 = np.sqrt(p[:, None]**2 / 4 + P**2 + P * p[:, None] * x[None, :])    # |q/2 + p|
        base = E - (P**2 + p[:, None]**2 + P * p[:, None] * x[None, :]) / M
        left = ev(i, k1.ravel()).reshape(Np, nx, T_)                            # expansion at Z(p_i)
        right = np.array([ev(j, k2[j]) for j in range(Np)])                     # expansion at Z(q_j)
        g = 2 * np.pi * 2 * np.einsum("jxb,jxc,x,jx->bcj", left, right, wx, 1 / base) * p**2   # (T, T, Np)
        for c in range(T_):
            if c < R:
                row = g[:, c, :] * (w * Dm[:, c])[None, :]
            else:                                                                 # pole: 1/(Z(q) - z_d + i0)
                jd = N + c - R
                qd = p[jd]
                row = np.zeros((T_, Np), complex)
                row[:, reg] = fac * (w[reg] / (qd**2 - p[reg]**2))[None, :] * g[:, c, reg]
                pv = (np.log(abs((qd + p_max) / (qd - p_max))) - np.log(abs((qd + p_min) / (qd - p_min)))) / (2 * qd)
                row[:, jd] = fac * (pv - 1j * np.pi / (2 * qd)) * g[:, c, jd] \
                    - fac * np.sum(w[reg] / (qd**2 - p[reg]**2)) * g[:, c, jd]
            for b in range(T_):
                big[b * Np + i, c * Np:(c + 1) * Np] = row[b]
    open_operator.last = (T_, Np, R, N)
    return big


def open_near_one(model, E, rank, k=12, **kw):
    """Eigenvalues of K nearest 1, from one LU of (1 - K) (shift-invert). Only the unknowns that feed
    back are kept: at a pole point q_d every column is zero except the pole term's own (as fss_full)."""
    from scipy.linalg import lu_factor, lu_solve
    from scipy.sparse.linalg import LinearOperator, eigs as sparse_eigs
    K = open_operator(model, E, rank, **kw)
    T_, Np, R, N = open_operator.last
    keep = np.array([c * Np + j for c in range(T_) for j in range(N)] + [(R + d) * Np + N + d for d in range(T_ - R)])
    M = -K[np.ix_(keep, keep)]
    del K
    M[np.diag_indices_from(M)] += 1
    lu = lu_factor(M, overwrite_a=True, check_finite=False)
    op = LinearOperator(M.shape, matvec=lambda v: -lu_solve(lu, v), dtype=complex)
    mu = sparse_eigs(op, k=min(k, len(keep) - 2), which="LM", return_eigenvectors=False)
    lam = 1 + 1 / mu
    return lam[np.argsort(np.abs(lam - 1))]


def open_full_rank(model):
    """Smooth part untruncated: one term per pair momentum."""
    return len(model.kg)


def open_eigs(model, E, rank, **kw):
    lam = np.linalg.eigvals(open_operator(model, E, rank, **kw))
    return lam[np.argsort(-lam.real)]
