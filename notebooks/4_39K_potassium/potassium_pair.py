"""Two 39K atoms: zero-energy coupled-channel state and scattering length (Johnson renormalized Numerov),
and the exact multichannel pair t-matrix at any energy (banded Numerov system).
Merged from wavefunction.py and offshell.py; uses potassium.py. Atomic units."""
import potassium



# ====================================================================================================
# Section from wavefunction.py
# ====================================================================================================
"""Zero-energy multichannel s-wave scattering state for |f,mf> + |f,mf> in 39K.

Inner region: renormalized Numerov (Johnson 1978) on all channels, outward,
storing the ratio matrices, then back-substitution for the wave function.
Outer region (beyond R_match the closed channels have decayed): scalar Numerov
on the open channel alone. Everything in the asymptotic channel basis, where
the internal Hamiltonian is diagonal. Atomic units.
"""
import numpy as np


def zero_energy_state(B, f_label, mf, R_min=4.5, R_match=150.0, R_max=6000.0,
                      h_in=0.002, h_out=0.25):
    H_int, P_S, C = potassium.two_atom_operators(B, 2 * mf)
    eps, X = np.linalg.eigh(H_int)
    e_atom, v_atom = potassium.atom_state(B, f_label, mf)
    E0 = 2 * e_atom
    ent = int(np.argmax(np.abs(X.T @ C.T @ np.kron(v_atom, v_atom))))
    order = [ent] + [c for c in range(len(eps)) if c != ent]   # entrance channel first
    eps, X = eps[order] - E0, X[:, order]
    if np.any(eps[1:] <= 0):
        raise ValueError("more than one open channel: not handled here")
    PS = X.T @ P_S @ X
    PT = np.eye(len(eps)) - PS
    n = len(eps)
    m = potassium.MASS                                  # atom mass; pair reduced mass m/2
    two_mu = m

    # ---- inner region: renormalized Numerov, psi'' = W psi -------------------
    N = int(round((R_match - R_min) / h_in))
    h = (R_match - R_min) / N
    r = R_min + h * np.arange(N + 1)
    vs = potassium.potential(r, potassium.SINGLET)
    vt = potassium.potential(r, potassium.TRIPLET)
    I = np.eye(n)
    T = np.empty((N + 1, n, n))
    for k in range(N + 1):
        T[k] = h * h / 12 * two_mu * (vs[k] * PS + vt[k] * PT + np.diag(eps))
    Rat = np.empty((N, n, n))                     # Rat[k] = F_{k+1} F_k^{-1}
    Rinv = np.zeros((n, n))                       # psi_0 = 0: F_0 = 0
    for k in range(1, N):
        U = np.linalg.solve(I - T[k], 2 * (I + 5 * T[k]))
        Rat[k] = U - Rinv
        Rinv = np.linalg.inv(Rat[k])
    # match at the last two points: closed channels decay as exp(-q r)
    q = np.sqrt(two_mu * eps[1:])
    # unknowns: psi_N (n), psi_{N-1, open} (1); psi_N,open = 1
    A = np.zeros((n + 1, n + 1))
    rhs = np.zeros(n + 1)
    # F_N - Rat[N-1] F_{N-1} = 0, F = (I - T) psi
    LN = I - T[N]
    LM = Rat[N - 1] @ (I - T[N - 1])
    decay = np.exp(q * h)                          # psi_{N-1,c} = psi_{N,c} exp(q h)
    for i in range(n):
        A[i, :n] = LN[i]
        A[i, 1:n] -= LM[i, 1:] * decay
        A[i, n] = -LM[i, 0]
    A[n, 0] = 1.0
    rhs[n] = 1.0
    sol = np.linalg.solve(A, rhs)
    psiN = sol[:n]
    psi = np.empty((N + 1, n))
    psi[N] = psiN
    F = LN @ psiN
    for k in range(N - 1, 0, -1):
        F = np.linalg.solve(Rat[k], F)
        psi[k] = np.linalg.solve(I - T[k], F)
    psi[0] = 0.0
    u_open_prev = sol[n]                           # psi_{N-1, open}

    # ---- outer region: open channel alone -------------------------------
    M = int(round((R_max - R_match) / h_out))
    ho = (R_max - R_match) / M
    ro = R_match + ho * np.arange(-1, M + 1)
    W = two_mu * (PS[0, 0] * potassium.potential(ro, potassium.SINGLET) + PT[0, 0] * potassium.potential(ro, potassium.TRIPLET))
    t = ho * ho / 12 * W
    uo = np.empty(M + 2)
    back = int(round(ho / h))
    if abs(back * h - ho) > 1e-9 * ho:
        raise ValueError("h_out must be a multiple of h_in")
    uo[1] = psi[N, 0]
    uo[0] = psi[N - back, 0]                       # exact inner point one outer step back
    for k in range(1, M + 1):
        uo[k + 1] = (2 * (1 + 5 * t[k]) * uo[k] - (1 - t[k - 1]) * uo[k - 1]) / (1 - t[k + 1])
    Rend = ro[-1]
    a = Rend - uo[-1] / ((uo[-1] - uo[-2]) / ho)
    # better slope estimate: three-point derivative
    d = (3 * uo[-1] - 4 * uo[-2] + uo[-3]) / (2 * ho)
    a = Rend - uo[-1] / d
    norm = 1.0 / d                                 # so that u_open -> r - a
    return dict(r_in=r, u_in=psi * norm, r_out=ro[1:], u_out=uo[1:] * norm, a=a,
                eps=eps, X=X, C=C, PS=PS, PT=PT, v_atom=v_atom)


# ====================================================================================================
# Section from offshell.py
# ====================================================================================================
"""Exact half-off-shell two-body t-matrix at the incoming threshold, s wave, all channels.

t(0)|k,c> = V|k,c> + V chi,  with  (0 - H0 - V) chi = V |k,c>,
chi regular at the origin, bounded in the open channel (zero energy), decaying in the closed
ones. Radial form, u = r chi, s_c(r) = sin(k r)/k (k -> 0 gives s = r):
    u'' = m (eps + V) u + m V s_c
Solved as one banded linear system (Numerov stencil) on a uniform grid. Atomic units.
Normalization: the same as the form factors in est.py, i.e. everything up to one overall
constant, which is fixed by comparing with the open-open element (t_open,open(0;0,0) <-> a).
"""
import numpy as np
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import spsolve, splu


def setup(B, f_label=1, mf=-1):
    st = zero_energy_state(B, f_label, mf)
    return st


def solve_chi(st, c, k=0.0, R_min=4.5, R_max=300.0, h=0.002):
    eps, PS, PT = st["eps"], st["PS"], st["PT"]
    n = len(eps)
    m = potassium.MASS
    N = int(round((R_max - R_min) / h))
    r = R_min + h * np.arange(1, N + 1)          # unknowns at r_1..r_N; u(R_min) = 0
    vs, vt = potassium.potential(r, potassium.SINGLET), potassium.potential(r, potassium.TRIPLET)
    Vfull = vs[:, None, None] * PS + vt[:, None, None] * PT        # (N, n, n)
    W = m * (Vfull + np.diag(eps))                                   # u'' = W u + src
    s = r if k == 0 else np.sin(k * r) / k
    src = m * Vfull[:, :, c] * s[:, None]                            # (N, n)
    # Numerov: u_{i+1} - 2u_i + u_{i-1} = h^2/12 (f_{i+1} + 10 f_i + f_{i-1}),  f = W u + src
    I = np.eye(n)
    c12 = h * h / 12
    diag = -2 * I[None] - 10 * c12 * W                  # (N, n, n)
    off = I[None] - c12 * W                             # block multiplying u_j in row j +- 1
    b = 10 * c12 * src
    b[1:] += c12 * src[:-1]
    b[:-1] += c12 * src[1:]
    ii, jj = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    rows, cols, vals = [], [], []
    blk = np.arange(N)
    rows.append((blk[:, None, None] * n + ii).ravel()); cols.append((blk[:, None, None] * n + jj).ravel()); vals.append(diag.ravel())
    rows.append((blk[1:, None, None] * n + ii).ravel()); cols.append((blk[:-1, None, None] * n + jj).ravel()); vals.append(off[:-1].ravel())
    rows.append((blk[:-1, None, None] * n + ii).ravel()); cols.append((blk[1:, None, None] * n + jj).ravel()); vals.append(off[1:].ravel())
    # outer boundary: closed channels u = 0 beyond; open channel u' = 0 (ghost u_{N+1} = u_{N-1})
    rows.append(np.array([(N - 1) * n])); cols.append(np.array([(N - 2) * n])); vals.append(np.array([1.0]))
    from scipy.sparse import coo_matrix
    A = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(int(N * n), int(N * n))).tocsc()
    A.indices, A.indptr = A.indices.astype(np.int32), A.indptr.astype(np.int32)       # SuperLU on Windows needs C int
    # wall at R_min: the total psi = s + chi vanishes there, so chi(R_min) = -s(R_min) in channel c
    s0 = R_min if k == 0 else np.sin(k * R_min) / k
    W0 = m * (potassium.potential(np.array([R_min]), potassium.SINGLET)[0] * PS
              + potassium.potential(np.array([R_min]), potassium.TRIPLET)[0] * PT + np.diag(eps))
    u0 = np.zeros(n); u0[c] = -s0
    src0 = m * (potassium.potential(np.array([R_min]), potassium.SINGLET)[0] * PS[:, c]
                + potassium.potential(np.array([R_min]), potassium.TRIPLET)[0] * PT[:, c]) * s0
    b[0] -= (I - c12 * W0) @ u0
    b[0] += c12 * src0
    b = b.ravel()
    u = spsolve(A, b).reshape(N, n)
    return r, u, Vfull, s


def t_column(st, c, kprime, k=0.0, **kw):
    """<k', s'| t(0) |k, c> for all channels s' and every k' (up to a common constant)."""
    r, u, Vfull, s = solve_chi(st, c, k, **kw)
    h = r[1] - r[0]
    psi = u.copy()
    psi[:, c] += s                                   # u-form of |k,c> + chi
    Vpsi = np.einsum("rij,rj->ri", Vfull, psi)
    out = np.empty((len(kprime), Vfull.shape[1]))
    for j, kp in enumerate(kprime):
        sp = r if kp == 0 else np.sin(kp * r) / kp
        out[j] = h * (sp @ Vpsi)
    return out


class BandLU:
    """LU of a banded matrix with LAPACK (gbtrf/gbtrs), same solve() as splu. The Numerov matrix is
    block tridiagonal with n x n blocks, so its half-bandwidth is 2n - 1; memory is (6n - 2) x size."""

    def __init__(self, rows, cols, vals, size, k):
        from scipy.linalg import lapack
        cplx = np.iscomplexobj(vals)
        ab = np.zeros((3 * k + 1, size), complex if cplx else float, order="F")
        np.add.at(ab, (2 * k + rows - cols, cols), vals)            # A[i, j] -> ab[2k + i - j, j]
        trf, self._trs = (lapack.zgbtrf, lapack.zgbtrs) if cplx else (lapack.dgbtrf, lapack.dgbtrs)
        self.ab, self.piv, info = trf(ab, k, k)
        if info != 0:
            raise np.linalg.LinAlgError(f"gbtrf info {info}")
        self.k, self.cplx = k, cplx

    def solve(self, b):
        if np.iscomplexobj(b) and not self.cplx:
            return self.solve(b.real) + 1j * self.solve(b.imag)
        x, info = self._trs(self.ab, self.k, self.k, b, self.piv)
        if info != 0:
            raise np.linalg.LinAlgError(f"gbtrs info {info}")
        return x


class Solver:
    """Factorize the banded system once per (field, energy); each (k, c) source is one back-substitution.

    Grid: uniform step h_in up to R_join, then uniform step h_out up to R_max (Numerov on each
    piece, a second-order three-point stencil at the junction point).
    """

    def __init__(self, st, R_min=4.5, R_join=60.0, R_max=3000.0, h_in=0.002, h_out=0.05, z=0.0):
        self.st, self.R_min, self.z = st, R_min, z
        eps, PS, PT = st["eps"], st["PS"], st["PT"]
        n = self.n = len(eps)
        m = potassium.MASS
        N1 = int(round((R_join - R_min) / h_in))
        N2 = int(round((R_max - R_join) / h_out))
        r = np.concatenate([R_min + h_in * np.arange(1, N1 + 1), R_join + h_out * np.arange(1, N2 + 1)])
        hl = np.concatenate([np.full(N1, h_in), np.full(N2, h_out)])       # step to the left of r_i
        hr = np.concatenate([np.full(N1 - 1, h_in), [h_out], np.full(N2, h_out)])  # step to the right
        self.r, self.hl, self.hr = r, hl, hr
        N = self.N = len(r)
        vs, vt = potassium.potential(r, potassium.SINGLET), potassium.potential(r, potassium.TRIPLET)
        self.V = vs[:, None, None] * PS + vt[:, None, None] * PT
        W = m * (self.V + np.diag(eps - z))          # complex when z is complex
        I = np.eye(n)
        numerov = np.abs(hl - hr) < 1e-15                                   # uniform neighbourhood
        # rows: a_i u_{i-1} + b_i u_i + c_i u_{i+1} = rhs_i
        # Numerov (uniform h): (I - h^2 W_{i-1}/12) u_{i-1} + (-2 I - 10 h^2 W_i / 12) u_i + (I - h^2 W_{i+1}/12) u_{i+1}
        #                       = h^2/12 (s_{i-1} + 10 s_i + s_{i+1})
        # junction (h_l != h_r): 2/(hl+hr) [ (u_{i+1}-u_i)/hr - (u_i-u_{i-1})/hl ] = W_i u_i + s_i
        self.numerov = numerov
        dt = complex if np.iscomplexobj(W) else float
        A_lo = np.empty((N, n, n), dt); A_di = np.empty((N, n, n), dt); A_up = np.empty((N, n, n), dt)
        c = hl**2 / 12
        Wm = np.concatenate([[W[0] * 0], W[:-1]])
        Wp = np.concatenate([W[1:], [W[-1]]])
        A_lo[:] = I - c[:, None, None] * Wm
        A_di[:] = -2 * I - 10 * c[:, None, None] * W
        A_up[:] = I - c[:, None, None] * Wp
        j = np.flatnonzero(~numerov)
        for i in j:
            fl, fr = 2 / (hl[i] * (hl[i] + hr[i])), 2 / (hr[i] * (hl[i] + hr[i]))
            A_lo[i] = fl * I
            A_up[i] = fr * I
            A_di[i] = -(fl + fr) * I - W[i]
        self.jrows = j
        kap = np.sqrt(m * (eps - z) + 0j)
        kap = np.where(kap.real < 0, -kap, kap)                            # decaying branch
        if not np.iscomplexobj(W):
            kap = kap.real
        ghost = np.exp(-2 * kap * hl[-1])
        A_lo[-1] = A_lo[-1] + A_up[-1] * ghost[None, :]                     # ghost u_{N+1} = G u_{N-1}
        ii, jj = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
        blk = np.arange(N)
        rows = [(blk[:, None, None] * n + ii).ravel(), (blk[1:, None, None] * n + ii).ravel(),
                (blk[:-1, None, None] * n + ii).ravel()]
        cols = [(blk[:, None, None] * n + jj).ravel(), (blk[:-1, None, None] * n + jj).ravel(),
                (blk[1:, None, None] * n + jj).ravel()]
        vals = [A_di.ravel(), A_lo[1:].ravel(), A_up[:-1].ravel()]
        from scipy.sparse import coo_matrix
        A = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                       shape=(int(N * n), int(N * n))).tocsc()
        A.indices, A.indptr = A.indices.astype(np.int32), A.indptr.astype(np.int32)   # SuperLU on Windows needs C int
        try:
            self.lu = splu(A)
        except (MemoryError, RuntimeError, SystemError):     # SuperLU fails on Windows for this size
            self.lu = BandLU(np.concatenate(rows), np.concatenate(cols), np.concatenate(vals), N * n, 2 * n - 1)
        self.c = c
        self.A_lo0 = A_lo[0]
        self.wq = 0.5 * (hl + hr)                                           # trapezoid weights
        self.wq[-1] = 0.5 * hl[-1]

    def psi(self, c, k):
        """u-form of |k,c> + chi on the grid, (N, n)."""
        r, n, m = self.r, self.n, potassium.MASS
        s = r if k == 0 else np.sin(k * r) / k
        src = m * self.V[:, :, c] * s[:, None]                              # (N, n)
        cc = self.c[:, None]
        b = (10 * cc * src).astype(complex if np.iscomplexobj(self.z) else float)
        b[1:] += cc[1:] * src[:-1]
        b[:-1] += cc[:-1] * src[1:]
        b[self.jrows] = src[self.jrows]
        # wall at R_min: total psi = 0, so chi(R_min) = -s(R_min) in channel c
        s0 = self.R_min if k == 0 else np.sin(k * self.R_min) / k
        V0 = (potassium.potential(np.array([self.R_min]), potassium.SINGLET)[0] * self.st["PS"]
              + potassium.potential(np.array([self.R_min]), potassium.TRIPLET)[0] * self.st["PT"])
        W0 = m * (V0 + np.diag(self.st["eps"] - self.z))
        u0 = np.zeros(n); u0[c] = -s0
        b[0] -= (np.eye(n) - self.c[0] * W0) @ u0
        b[0] += self.c[0] * m * V0[:, c] * s0
        u = self.lu.solve(b.ravel()).reshape(self.N, n)
        u[:, c] += s
        return u

    def t_block(self, kgrid):
        """t(z; k' s'; k c) on kgrid, all channels, array (nk, n, nk, n), atomic units:
        plane waves (2 pi)^-3/2 exp(i k.r) give t = (1 / 2 pi^2) int dr (sin k'r / k') V u."""
        r = self.r
        S = np.array([r if k == 0 else np.sin(k * r) / k for k in kgrid]) * self.wq[None, :]
        nk, n = len(kgrid), self.n
        T = np.empty((nk, n, nk, n), complex if np.iscomplexobj(self.z) else float)
        for j, k in enumerate(kgrid):
            for c in range(n):
                Vpsi = np.einsum("rij,rj->ri", self.V, self.psi(c, k))
                T[:, :, j, c] = (S @ Vpsi) / (2 * np.pi**2)
        return T


def setup_sector(B, M):
    """Any two-atom s-wave spin sector with total projection M, energies absolute (hartree).

    Returns the same keys the Solver needs (eps, PS, PT) plus the channel vectors, so a pair
    t-matrix can be computed at an absolute energy z (pass z directly to Solver)."""
    H_int, P_S, C = potassium.two_atom_operators(B, M)
    eps, X = np.linalg.eigh(H_int)
    PS = X.T @ P_S @ X
    return dict(eps=eps, X=X, C=C, PS=PS, PT=np.eye(len(eps)) - PS, M=M)
