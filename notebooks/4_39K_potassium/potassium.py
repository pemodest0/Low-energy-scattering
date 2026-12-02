"""Two 39K atoms, s wave, with hyperfine structure and Zeeman effect.

Born-Oppenheimer singlet and triplet potentials: Falke et al., Phys. Rev. A 78,
012503 (2008), Tables IV and V (case A, no Born-Oppenheimer correction).
Atomic units throughout: hartree, bohr.
"""
import numpy as np

CM = 1 / 219474.6313705          # cm^-1 -> hartree
ANG = 1 / 0.529177210903         # angstrom -> bohr
MHZ = 1.519829846e-10            # MHz -> hartree
MU_B_G = 2.1271915e-10           # Bohr magneton times 1 gauss, in hartree
AMU = 1822.888486                # atomic mass unit in electron masses

# --- atomic data (NOT from the supplied articles; standard values, see notes) ---
MASS = 38.963706486 * AMU
MU = MASS / 2
A_HF = 230.8598601 * MHZ         # ground-state hyperfine constant of 39K
G_S = 2.00229421
G_I = -0.00014193489

SINGLET = dict(
    Rinn=2.870, Rout=12.0, b=-0.40, Rm=3.92436437, Ns=12,
    A=-0.262878738e4, B=0.8129033720e9, Aex=0.97014411e4,
    a=[-4450.899108, 0.027435192082021, 0.13671215240591e5, 0.10750901039993e5,
       -0.20933147904789e4, -0.19385880603136e5, -0.49208904259548e5,
       0.11026640034823e6, 0.72867340031285e6, -0.29310679230619e7,
       -0.12407070105941e8, 0.40333947204823e8, 0.13229848870507e9,
       -0.37617673800749e9, -0.95250413278553e9, 0.24655585743928e10,
       0.47848257694561e10, -0.11582132110109e11, -0.17022518297748e11,
       0.39469335034300e11, 0.43141949844175e11, -0.97616955325590e11,
       -0.77417530686085e11, 0.17314133615815e12, 0.96118849114885e11,
       -0.21425463041524e12, -0.78513081753454e11, 0.17539493131261e12,
       0.37939637010974e11, -0.85271868689619e11, -0.82123523177698e10,
       0.18626451758590e11])
TRIPLET = dict(
    Rinn=4.750, Rout=12.0, b=-0.300, Rm=5.73392370, Ns=6,
    A=-0.672898984e3, B=0.7735201466e7, Aex=-0.97014411e4,
    a=[-255.016075, -0.83437034991917, 0.20960239701879e4, -0.17090691582228e4,
       -0.17873986188680e4, 0.29450770829461e4, -0.20200111692363e5,
       -0.35699427038012e5, 0.59869069169566e6, -0.71054314902491e6,
       -0.61711835715388e7, 0.19365507918230e8, 0.67930591036665e7,
       -0.12020061749490e9, 0.21603960091887e9, -0.63531970658436e8,
       -0.52391212911571e9, 0.15913304556368e10, -0.24792546801660e10,
       0.20326032002627e10, -0.68044505933607e9])
LONG = dict(C6=0.1892046304e8, C8=0.5700273275e9, C10=0.1866135374e11,
            gamma=5.19500, beta=2.13539)


def potential(R_bohr, p, exchange_sign=-1.0):
    """Potential in hartree at R in bohr. Falke Eqs. (2)-(6)."""
    R = np.asarray(R_bohr, float) / ANG
    xi = (R - p["Rm"]) / (R + p["b"] * p["Rm"])
    mid = np.polynomial.polynomial.polyval(xi, p["a"])
    inner = p["A"] + p["B"] / R ** p["Ns"]
    L = LONG
    outer = (-L["C6"] / R**6 - L["C8"] / R**8 - L["C10"] / R**10
             + exchange_sign * p["Aex"] * R**L["gamma"] * np.exp(-L["beta"] * R))
    return np.where(R < p["Rinn"], inner, np.where(R > p["Rout"], outer, mid)) * CM


# --- spin algebra -----------------------------------------------------------
def _spin(j):
    m = np.arange(j, -j - 1, -1)
    jz = np.diag(m)
    jp = np.zeros((len(m), len(m)))
    for k in range(1, len(m)):
        jp[k - 1, k] = np.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
    return jz, jp, m


sz, sp, ms = _spin(0.5)
iz, ip, mi = _spin(1.5)
I2, I4 = np.eye(2), np.eye(4)
SZ, SP = np.kron(sz, I4), np.kron(sp, I4)
IZ, IP = np.kron(I2, iz), np.kron(I2, ip)
SX, SY = (SP + SP.T) / 2, (SP - SP.T) / 2j
M_ATOM = np.array([a + b for a in ms for b in mi])        # m_s + m_i for each of 8 states


def atom_hamiltonian(B):
    """Hyperfine plus Zeeman for one atom, 8x8, hartree."""
    IX, IY = (IP + IP.T) / 2, (IP - IP.T) / 2j
    IS = (SZ @ IZ + SX @ IX + SY @ IY).real
    return A_HF * IS + MU_B_G * B * (G_S * SZ + G_I * IZ)


def atom_state(B, f_label, mf):
    """Atomic eigenstate that connects to |f, mf> at zero field (f = 1 or 2)."""
    h = atom_hamiltonian(B)
    idx = np.flatnonzero(M_ATOM == mf)
    vals, vecs = np.linalg.eigh(h[np.ix_(idx, idx)])
    pick = 0 if f_label == 1 else len(idx) - 1               # f = 1 lies lower
    v = np.zeros(8)
    v[idx] = vecs[:, pick]
    return vals[pick], v


def channel_basis(M):
    """Exchange-symmetric two-atom spin states with total projection M (s wave)."""
    basis = []
    for a in range(8):
        for b in range(a, 8):
            if M_ATOM[a] + M_ATOM[b] != M:
                continue
            v = np.zeros(64)
            v[8 * a + b] += 1
            v[8 * b + a] += 1
            basis.append(v / np.linalg.norm(v))
    return np.array(basis).T                                  # 64 x n


def two_atom_operators(B, M):
    """Internal Hamiltonian and singlet projector in the symmetric M subspace."""
    C = channel_basis(M)
    h = atom_hamiltonian(B)
    H_int = np.kron(h, np.eye(8)) + np.kron(np.eye(8), h)
    S1S2 = sum(np.kron(s, s) for s in (SX, SY, SZ)).real
    P_S = np.eye(64) / 4 - S1S2
    return C.T @ H_int @ C, C.T @ P_S @ C, C


def scattering_length(B, f_label, mf, R_min=4.5, R_mid=30.0, R_max=6000.0,
                      h_in=0.001, h_out=0.1, E_coll_K=1e-10, exchange_sign=-1.0):
    """Complex s-wave scattering length (bohr) for |f,mf> + |f,mf> at field B (gauss)."""
    H_int, P_S, C = two_atom_operators(B, 2 * mf)
    n = len(H_int)
    e_atom, v_atom = atom_state(B, f_label, mf)
    E0 = 2 * e_atom
    k0 = np.sqrt(2 * MU * E_coll_K * 3.166811563e-6)
    E = E0 + k0**2 / (2 * MU)
    P_T = np.eye(n) - P_S

    # Johnson's log-derivative method for psi'' = -Q psi, Q = 2 mu (E - V)
    Y = None
    I = np.eye(n)
    base = -2 * MU * (H_int - E * I)
    for a, b, h in ((R_min, R_mid, h_in), (R_mid, R_max, h_out)):
        N = int(round((b - a) / h))
        N += N % 2
        h = (b - a) / N
        R = a + h * np.arange(N + 1)
        vs = -2 * MU * potential(R, SINGLET, exchange_sign)
        vt = -2 * MU * potential(R, TRIPLET, exchange_sign)
        for k in range(N + 1):
            Wk = base + vs[k] * P_S + vt[k] * P_T
            if k == 0:
                Y = (1e10 * I if Y is None else Y) - h / 3 * Wk
                continue
            if k % 2 == 1:
                U, w = np.linalg.solve(I + h * h / 6 * Wk, Wk), 4
            else:
                U, w = Wk, (1 if k == N else 2)
            Y = np.linalg.solve(I + h * Y, Y) - h / 3 * w * U
    R = R_max
    # rotate to asymptotic channels: eigenstates of H_int
    eps, X = np.linalg.eigh(H_int)
    Y = X.T @ Y @ X
    kk = 2 * MU * (E - eps)
    j, jp, nn, npr = (np.zeros(n) for _ in range(4))
    open_ = kk > 0
    for c in range(n):
        if open_[c]:
            k = np.sqrt(kk[c])
            j[c], jp[c] = np.sin(k * R) / np.sqrt(k), np.sqrt(k) * np.cos(k * R)
            nn[c], npr[c] = np.cos(k * R) / np.sqrt(k), -np.sqrt(k) * np.sin(k * R)
        else:
            q = np.sqrt(-kk[c])
            j[c], jp[c] = 1.0, q          # growing, scaled out (only ratios matter)
            nn[c], npr[c] = 1.0, -q       # decaying
    # Psi = J + N K ; Y Psi = Psi'  ->  K = -(Y N - N')^-1 (Y J - J')
    K = -np.linalg.solve(Y @ np.diag(nn) - np.diag(npr), Y @ np.diag(j) - np.diag(jp))
    o = np.flatnonzero(open_)
    Koo = K[np.ix_(o, o)]
    S = np.linalg.solve(np.eye(len(o)) - 1j * Koo, np.eye(len(o)) + 1j * Koo)
    # entrance channel = asymptotic state with energy E0
    overlap = np.abs(X.T @ C.T @ np.kron(v_atom, v_atom))
    ent = int(np.argmax(overlap))
    e = list(o).index(ent)
    S00 = S[e, e]
    return (1 - S00) / (1j * k0 * (1 + S00)), len(o)
