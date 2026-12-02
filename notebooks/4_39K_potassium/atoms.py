"""The one-number model of a_- for every atom (Cs, Rb, Li, K) against experiment.
Merged from dois_corpos.py (pair), tres_corpos.py (three-body) and atomos.py (the table).
Run: python atoms.py  (writes results/atoms_results.csv)."""



# ====================================================================================================
# Section from dois_corpos.py
# ====================================================================================================
"""Two atoms: a van der Waals potential and the shape of the pair at zero energy.

Physics. At long range two neutral atoms attract as -C6/r^6. Close in they repel. Here that is a
Lennard-Jones potential, V(r) = -C6/r^6 + C12/r^12. Units: hbar = 1, atom mass m = 1, and lengths in
units of the van der Waals length r_vdW = (m C6)^(1/4) / 2, so C6 = 16 for every atom. In these units
two atoms of cesium, rubidium, lithium or potassium differ only in how deep the potential is,
and for a deep potential that detail drops out ("van der Waals universality").

The pair enters the three-body equation through one function of momentum, the form factor
    g(k) = int d^3r exp(-i k.r) V(r) psi_0(r),  normalized to g(0) = 1,
where psi_0 is the zero-energy wavefunction at unitarity (a infinite). This is the approximation
of the three-body file: the pair always passes through this one shape.

Run alone (python dois_corpos.py) to see the potential tuned to unitarity and a few values of g(k).
"""
import numpy as np
from scipy.optimize import brentq

C6 = 16.0                        # hbar = m = r_vdW = 1
N_BOUND = 10                     # s-wave bound states of the pair, counting the one at threshold


def potential(r, r0):
    """Lennard-Jones with its zero at r0: V(r0) = 0."""
    return -C6 / r**6 + C6 * r0**6 / r**12


def zero_energy_wave(r0, r_max=60.0, h=2e-4):
    """u(r) = r psi(r) at zero energy: u'' = m V u (reduced mass m/2, so 2 mu = m = 1).
    Numerov from deep inside the repulsive wall (u = 0 there) outwards. Returns r, u, nodes."""
    r_start = 0.6 * r0
    r = np.arange(r_start, r_max, h)
    f = 1 - h * h * potential(r, r0) / 12
    u = np.zeros_like(r)
    u[1] = 1e-12
    for i in range(1, len(r) - 1):
        u[i + 1] = ((12 - 10 * f[i]) * u[i] - f[i - 1] * u[i - 1]) / f[i + 1]
        if abs(u[i + 1]) > 1e100:              # keep numbers finite under the wall
            u[: i + 2] /= 1e100
    nodes = int(np.sum(u[1:-1] * u[2:] < 0))
    return r, u, nodes


def scattering_length(r0):
    """At large r, u = A (r - a)."""
    r, u, nodes = zero_energy_wave(r0)
    d = (u[-1] - u[-3]) / (r[-1] - r[-3])
    return r[-2] - u[-2] / d, nodes


def unitarity_r0(n_bound=N_BOUND):
    """r0 with 1/a = 0 and n_bound bound states: as r0 grows the well gets shallower and loses states;
    1/a crosses zero each time a state reaches threshold."""
    def inv_a(r0):
        a, _ = scattering_length(r0)
        return 1 / a
    r0s = np.arange(0.18, 0.40, 0.001)         # fine: between two crossings a sweeps the whole real line
    vals = [(r0, *scattering_length(r0)) for r0 in r0s]
    for (r1, a1, n1), (r2, a2, n2) in zip(vals[:-1], vals[1:]):
        # at the crossing a jumps from +infinity (n_bound states) to -infinity (one state fewer)
        if a1 > 0 > a2 and n2 == n_bound - 1:          # the last node of a near-threshold state can lie beyond r_max
            return brentq(inv_a, r1, r2, xtol=1e-12)
    raise RuntimeError("no unitarity point with that number of bound states")


def form_factor(k, r0):
    """g(k) = 4 pi int r^2 V psi_0 sin(kr)/(kr) dr with psi_0 = u/r, normalized to g(0) = 1."""
    r, u, _ = zero_energy_wave(r0)
    u = u / u[-1]                              # at unitarity u -> constant at large r
    keep = r < 20.0                            # V ~ r^-6: nothing left beyond 20 r_vdW
    r, u = r[keep], u[keep]
    integrand = potential(r, r0) * u * r       # r^2 V (u/r)
    g0 = np.trapezoid(integrand, r)
    g = []
    for kk in np.atleast_1d(k):                # one k at a time: small memory, easy to read
        sinc = np.sinc(kk * r / np.pi)         # numpy sinc(x) = sin(pi x)/(pi x)
        g.append(np.trapezoid(integrand * sinc, r) / g0)
    return np.array(g)


def main_two_body():
    r0 = unitarity_r0()
    a, n = scattering_length(r0)
    print(f"Lennard-Jones at unitarity: r0 = {r0:.8f} r_vdW, {n} bound states plus one at threshold, 1/a = {1 / a:.2e}")
    for k in (0.0, 0.5, 1.0, 2.0, 5.0):
        print(f"  g({k}) = {form_factor(k, r0)[0]:+.5f}")


# ====================================================================================================
# Section from tres_corpos.py
# ====================================================================================================
"""Three identical bosons with the pair of dois_corpos.py: where the first Efimov trimer meets the
three-atom threshold (a_-), and the trimer energies at unitarity.

Physics. Three atoms; any two interact, the third flies by. With the pair written as one shape g(k)
times a strength tau, the three-body problem becomes one equation for a function F(p) of the
spectator momentum p (Faddeev equation in its simplest form, as in passo10 and est.py):
    F(p) = int dq q^2  K(p, q; E)  tau(E - 3q^2/4m)  F(q)
    K(p, q; E) = 2 * 2 pi int_{-1}^{1} dx  g(|q + p/2|) g(|p + q/2|) / (E - (p^2 + q^2 + p q x)/m)
The first 2 counts the two ways the spectator can swap with an atom of the pair (identical bosons);
2 pi int dx is the angle between p and q (total angular momentum zero). A trimer of energy E exists
when this operator has an eigenvalue 1.

Pair strength, with kappa^2 = -m z (z < 0 the pair energy):
    1/tau(z) = 2 pi^2 m (1/a - R* kappa^2) - 4 pi m int dk g(k)^2 kappa^2 / (k^2 + kappa^2) * m
For g = 1 and R* = 0 the integral gives 2 pi^2 m kappa, i.e. 1/tau = 2 pi^2 m (1/a - kappa): the exact
zero-range pair. g(k) adds the van der Waals size of the pair. R* is the one number that describes
the Feshbach resonance: a broad resonance has R* -> 0 (the pair is a van der Waals pair), a narrow
one has large R* (the pair spends time as a closed-channel molecule). Chin et al., Rev. Mod. Phys. 82,
1225 (2010): R* = abar / s_res, abar = 0.955978 r_vdW, s_res the resonance strength of their Table IV.
Units hbar = m = r_vdW = 1.

Run alone: python tres_corpos.py  (a_- and B0/B1 for a broad resonance, R* = 0).
"""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

ABAR = 0.955978                   # mean scattering length abar = 4 pi / Gamma(1/4)^2 r_vdW


class Pair:
    """The form factor g(k) on a grid, interpolated, and 1/tau(z)."""

    def __init__(self, r0=None, k_max=40.0, n_k=1200):
        self.r0 = unitarity_r0() if r0 is None else r0
        self.k = np.concatenate([[0.0], np.logspace(-4, np.log10(k_max), n_k)])
        self.g = form_factor(self.k, self.r0)
        self.spline = CubicSpline(self.k, self.g)

    def form(self, k):
        k = np.asarray(k)
        return np.where(k < self.k[-1], self.spline(np.minimum(k, self.k[-1])), 0.0)

    def tau_inv(self, z, inv_a, r_star):
        kappa2 = -np.asarray(z)[:, None]                  # m = 1
        k = self.k[None, :]
        integral = np.trapezoid(self.g[None, :] ** 2 * kappa2 / (k**2 + kappa2), self.k, axis=1)
        return 2 * np.pi**2 * (inv_a - r_star * kappa2[:, 0]) - 4 * np.pi * integral


def grid(n=80, p_min=1e-6, p_max=8.0):
    """Gauss-Legendre points in log p."""
    x, w = np.polynomial.legendre.leggauss(n)
    lo, hi = np.log(p_min), np.log(p_max)
    t = (hi - lo) / 2 * x + (hi + lo) / 2
    p = np.exp(t)
    return p, w * (hi - lo) / 2 * p


def kernel(pair, E, inv_a, r_star, p, w, nx=48):
    """The matrix of the equation: F_i = sum_j M_ij F_j."""
    x, wx = np.polynomial.legendre.leggauss(nx)
    P, Q, X = np.meshgrid(p, p, x, indexing="ij")
    k1 = np.sqrt(Q**2 + P**2 / 4 + P * Q * X)            # |q + p/2|
    k2 = np.sqrt(Q**2 / 4 + P**2 + P * Q * X)            # |p + q/2|
    K = 2 * 2 * np.pi * (pair.form(k1) * pair.form(k2) / (E - (P**2 + Q**2 + P * Q * X))) @ wx
    tau = 1 / pair.tau_inv(E - 0.75 * p**2, inv_a, r_star)
    return K * (w * p**2 * tau)[None, :]


def top_eigenvalue(pair, E, inv_a, r_star, p, w):
    lam = np.linalg.eigvals(kernel(pair, E, inv_a, r_star, p, w))
    return np.max(lam.real)


def a_minus(pair, r_star=0.0, E=-1e-7, n=80):
    """a_- (r_vdW): the trimer reaches the threshold when the largest eigenvalue at E -> 0 equals 1.
    Scanned in 1/a from 1/a = -1/3 (weak) towards 0 (unitarity)."""
    p, w = grid(n)
    f = lambda inv_a: top_eigenvalue(pair, E, inv_a, r_star, p, w) - 1
    xs = np.linspace(-0.4, -0.001, 60)
    vals = [f(x) for x in xs]
    for x1, v1, x2, v2 in zip(xs[:-1], vals[:-1], xs[1:], vals[1:]):
        if v1 < 0 < v2:
            return 1 / brentq(f, x1, x2, xtol=1e-10)
    return None


def trimers(pair, r_star=0.0, n=80, how_many=2):
    """Binding energies (units E_vdW = hbar^2/(m r_vdW^2)) at unitarity, deepest first: E where the
    j-th largest eigenvalue crosses 1 (j = 0 for the ground trimer, 1 for the next)."""
    p, w = grid(n, p_min=1e-7)
    out = []
    for j in range(how_many):
        def f(t):
            lam = np.sort(np.linalg.eigvals(kernel(pair, -np.exp(t), 0.0, r_star, p, w)).real)[::-1]
            return lam[j] - 1
        ts = np.linspace(np.log(1.0), np.log(1e-9), 80)
        vals = [f(t) for t in ts]
        for t1, v1, t2, v2 in zip(ts[:-1], vals[:-1], ts[1:], vals[1:]):
            if v1 < 0 < v2:
                out.append(np.exp(brentq(f, t1, t2, xtol=1e-10)))
                break
    return out


def main_three_body():
    pair = Pair()
    am = a_minus(pair)
    B = trimers(pair)
    print(f"broad resonance (R* = 0): a_- = {am:.4f} r_vdW, B0 = {B[0]:.5e}, B1 = {B[1]:.5e} E_vdW, "
          f"B0/B1 = {B[0] / B[1]:.3f}, kappa_* a_- = {np.sqrt(B[0]) * am:.4f}")


# ====================================================================================================
# Section from atomos.py
# ====================================================================================================
"""Every atom against experiment: the simple model (dois_corpos.py + tres_corpos.py) for a_-.

In units of r_vdW the van der Waals pair is the same for every alkali atom; what changes from one
Feshbach resonance to another is how broad it is, measured by s_res (R* = abar/s_res). So the model
predicts a_-/r_vdW from one number per resonance. Nothing is fitted.

Sources (each read in the article itself):
  s_res: Chin et al., Rev. Mod. Phys. 82, 1225 (2010), Table IV; for 39K, Etrych et al., Phys. Rev.
    Research 5, 013174 (2023), Table III ("approximate values").
  r_vdW: Chin et al. Table I (6Li, 133Cs); 85Rb from abar = 78.5 a0 in Wild et al. (arXiv 1112.0362);
    7Li scaled from 6Li with the mass, r_vdW ~ m^(1/4) (same C6, an assumption); 39K from the C6 of
    Falke et al. used in the rest of this project (64.61 a0).
  a_- measured: 133Cs, Berninger et al., arXiv 1106.3933 (Table I); 85Rb, Wild et al., arXiv 1112.0362;
    7Li |1,1>, Dyke, Pollack and Hulet, arXiv 1302.0281 (Table II, after their recalibration);
    39K, Etrych et al. Table III (33.58 G: their Ref. [38]).
Not in the model: the background scattering length (large for Cs and 85Rb), pair partial waves other
than s, the spin of the third atom, three-body forces.

Run: python atoms.py   (writes results/atoms_results.csv)

Results (28 November 2026; model converged to 0.1 %: spectator grid 80 -> 120, form factor to k = 40 -> 80,
10 -> 6 pair bound states, E = -1e-7 -> -1e-8):
  broad resonances (R* -> 0): a_- = -10.08 r_vdW, B0/B1 = 537.9 at unitarity.
  133Cs: +17 %, +7 %, -0.5 %, +7 % against experiment;  85Rb: +13 %;
  39K: -7.7 % (33.58 G), -0.5 % (402.74), -1.7 % (472.33), +4.4 % (561.14), +39 % (162.36 G);
  7Li: +149 %.
  Reading: where the resonance is broad or intermediate (s_res >= 2.5) the one-number model lands within
  0.5 to 17 % of experiment, with no fit. It fails exactly at the two narrower resonances (7Li, s_res
  0.8; 39K at 162 G, s_res 1.1): it predicts a larger |a_-| and experiment finds a smaller one. What
  would falsify "the missing physics is the spin of the third atom": a model with the third atom's spin
  free (not in these three files) that still misses 7Li and 39K at 162 G.
"""
import csv
import os

# atom, resonance (G), s_res, r_vdW (a0), measured a_- (a0), its error (a0), note
RESONANCES = [
    ("133Cs", "-11.7 (Efimov at 7.56 G)", 560, 101.0, -872, 22, ""),
    ("133Cs", "800 (Efimov at 853 G)", 1470, 101.0, -955, 28, ""),
    ("133Cs", "547 (Efimov at 553.3 G)", 170, 101.0, -1029, 58, "a g-wave resonance overlaps"),
    ("133Cs", "547 (Efimov at 554.7 G)", 170, 101.0, -957, 80, "a g-wave resonance overlaps"),
    ("85Rb", "155.04", 28, 82.11, -759, 6, ""),
    ("7Li", "736.8 (|1,1>)", 0.80, 32.48, -252, 10, ""),
    ("39K", "33.58 (|1,-1>)", 2.6, 64.61, -908, 11, ""),
    ("39K", "162.36 (|1,-1>)", 1.1, 64.61, -780, 70, ""),
    ("39K", "402.74 (|1,1>)", 2.8, 64.61, -830, 40, ""),
    ("39K", "472.33 (|1,0>)", 2.8, 64.61, -840, 30, ""),
    ("39K", "561.14 (|1,-1>)", 2.5, 64.61, -810, 30, ""),
]


def main():
    pair = Pair()
    rows = []
    cache = {}
    for atom, res, s_res, rvdw, am_exp, err, note in RESONANCES:
        if s_res not in cache:
            cache[s_res] = a_minus(pair, r_star=ABAR / s_res)
        am = cache[s_res]
        exp_r, err_r = am_exp / rvdw, err / rvdw
        rows.append(dict(atom=atom, resonance_G=res, s_res=s_res, a_minus_model_rvdw=round(am, 3),
                         a_minus_measured_rvdw=round(exp_r, 2), error_rvdw=round(err_r, 2),
                         difference_percent=round(100 * (am - exp_r) / exp_r, 1), note=note))
        print(f"{atom:6s} {res:28s} s_res {s_res:7.2f}  model {am:7.2f}  measured {exp_r:6.2f}({err_r:.2f}) r_vdW"
              f"  difference {100 * (am - exp_r) / exp_r:+5.1f} %  {note}", flush=True)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "atoms_results.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
