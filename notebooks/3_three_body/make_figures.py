"""Every figure of the three-body chapter (theory_notes/source/three_body.tex), computed here with stm.py.
Each part prints the numbers the text quotes. Run all parts, or one of them:

    python make_figures.py                  # everything, a few minutes
    python make_figures.py tower running    # only those parts

Parts: tower, tail, running, momentum, branches, cutoff, recombination, atoms.
Figures go to ../../theory_notes/source/figures/.
"""
import cmath
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import minimize_scalar

from stm import (S0, LAMBDA0, grid, calibrate, bound_states, universal, errors, amplitude, matrix,
                 states_finite_a, a_minus, a_star, recombination, petrov, C_MAX)

HERE = Path(__file__).resolve().parent
FIG = HERE.parents[1] / "theory_notes" / "source" / "figures"
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9})
W = 6.3                                                   # text width of the document, inches


def save(fig, name):
    fig.tight_layout()
    fig.savefig(FIG / name)
    plt.close(fig)
    print(f"  -> {name}")


def tower():
    """The reference and ten shallower trimers on three grids (notes, Tables 1 and 2)."""
    runs = {}
    for N, p_min in [(240, 1e-9), (400, 1e-14), (400, 1e-16)]:
        p, w = grid(N, p_min, 100.0)
        H, _ = calibrate(p, w, 100.0)
        runs[(N, p_min)] = bound_states(p, w, 100.0, H, 1.0001 * p_min, 2.0, xtol=1e-10)
    B = runs[(400, 1e-16)][:11]
    print("  B_n/B_* at N = 400, p_min = 1e-16:", " ".join(f"{b:.6e}" for b in B))
    fig, ax = plt.subplots(1, 2, figsize=(W, 2.6))
    n = np.arange(len(B))
    ax[0].plot(n, -2 * n * math.pi / S0 / math.log(10), "-", label=r"$-2\pi n/(s_0\ln 10)$")
    ax[0].plot(n, np.log10(B), "o", ms=4, label="solver")
    ax[0].set_xlabel("$n$")
    ax[0].set_ylabel(r"$\log_{10}(B_n/B_*)$")
    ax[0].legend()
    for (N, p_min), Bs in runs.items():
        e = errors(Bs)[1:11]
        ax[1].semilogy(range(1, len(e) + 1), e, "o-", ms=3, label=rf"$N={N}$, $p_{{\min}}=10^{{{round(math.log10(p_min))}}}$")
        print(f"  N = {N}, p_min = {p_min:.0e}: error (%) of n = 1..: " + " ".join(f"{x:.4g}" for x in e))
    ax[1].set_xlabel("$n$")
    ax[1].set_ylabel(r"$|B_n/B_n^{\rm univ}-1|$ (%)")
    ax[1].legend(fontsize=7)
    save(fig, "three_body_tower.pdf")


def tail():
    """The computed amplitude far above the binding scale, against C sin(s0 ln p + delta)."""
    L = 1e7
    p, w = grid(320, 1e-6, L)
    H, _ = calibrate(p, w, L)
    chi = amplitude(p, w, 1.0, L, H)
    q = np.geomspace(1e-2, 1e6, 600)
    y = q**2 * chi(q)
    fit = (q > 30) & (q < 1e5)
    M = np.column_stack([np.sin(S0 * np.log(q[fit])), np.cos(S0 * np.log(q[fit]))])
    c, *_ = np.linalg.lstsq(M, y[fit], rcond=None)
    model = np.column_stack([np.sin(S0 * np.log(q)), np.cos(S0 * np.log(q))]) @ c
    top = np.max(np.abs(y[fit]))
    print(f"  Lambda = {L:.0e}: largest |p^2 chi - fit| / amplitude on 30 < p < 1e5: "
          f"{np.max(np.abs(y[fit] - model[fit])) / top:.1e}")
    nodes = q[1:][np.sign(y[1:]) != np.sign(y[:-1])]
    print("  nodes of p^2 chi:", " ".join(f"{x:.4g}" for x in nodes),
          f"  successive ratios {[round(b / a, 3) for a, b in zip(nodes[:-1], nodes[1:])]}  (lambda_0 = {LAMBDA0:.3f})")
    fig, ax = plt.subplots(figsize=(W, 2.4))
    ax.semilogx(q, y / top, label=r"$p^2\chi(p)$, solver")
    ax.semilogx(q[fit], model[fit] / top, "--", label=r"$C\sin(s_0\ln p+\delta)$")
    ax.axhline(0, lw=0.5, color="0.5")
    ax.set_xlabel(r"$p/\kappa_*$")
    ax.set_ylabel("normalized")
    ax.legend()
    save(fig, "three_body_tail.pdf")


def running():
    """H(Lambda) at fixed B_* over three periods (Sec. 6.4 of the notes), on our own sampling."""
    L = np.geomspace(100.0, 100.0 * LAMBDA0**3, 481)
    H = np.array([calibrate(*grid(240, 1e-9, c), c)[0] for c in L])
    poles = L[1:][np.diff(H) > 0]
    print("  poles between", " ".join(f"{a:.6g}" for a in poles), " ratios", [round(b / a, 4) for a, b in zip(poles[:-1], poles[1:])])
    marks = [100.0 * LAMBDA0**k for k in range(3)]
    Hm = [calibrate(*grid(240, 1e-9, c), c)[0] for c in marks]
    print("  H at 100 lambda_0^k:", " ".join(f"{h:.10f}" for h in Hm))
    Hp = H.copy()
    Hp[1:][np.diff(H) > 0] = np.nan
    fig, ax = plt.subplots(figsize=(W, 2.6))
    ax.semilogx(L, Hp, lw=1)
    ax.semilogx(marks, Hm, "s", ms=4, label=r"$\Lambda = 100\,\lambda_0^k$, $k = 0,1,2$")
    ax.set_ylim(-10, 10)
    ax.set_xlabel(r"$\Lambda/\kappa_*$")
    ax.set_ylabel(r"$H(\Lambda)$")
    ax.legend(loc="lower left")
    save(fig, "three_body_running.pdf")


def momentum():
    """The trimers in momentum: four states at Lambda = 400."""
    L = 400.0
    p, w = grid(260, 1e-8, L)
    H, _ = calibrate(p, w, L)
    B = bound_states(p, w, L, H, 1e-3, 0.999 * math.sqrt(1e5), n_per_unit=40)
    shown = [b for b in B if b > 1 + 1e-9][-1:] + [b for b in B if b <= 1 + 1e-9][:3]
    xs = np.geomspace(1e-2, 1e2, 400)
    fig, ax = plt.subplots(1, 3, figsize=(W, 2.3))
    shapes = []
    for b in shown:
        k = math.sqrt(b)
        chi = amplitude(p, w, b, L, H)
        g = np.abs(p * chi(p))
        g /= g.max()
        q = xs * k
        s = np.where(q < L, np.abs(q * chi(q)), 0.0)
        shapes.append(s / s.max())
        ax[0].semilogx(p, g)
        ax[1].semilogx(p / k, g, label=rf"$\kappa_n={k:.3g}$")
        print(f"  kappa = {k:.6g}: peak at p/kappa = {p[np.argmax(g)] / k:.3f}")
    for s, b in zip(shapes[:-1], shown[:-1]):
        ax[2].semilogx(xs, s - shapes[-1])
        print(f"  kappa = {math.sqrt(b):.4g}: largest difference from the shallowest {np.max(np.abs(s - shapes[-1])):.1e},"
              f" kappa/Lambda = {math.sqrt(b) / L:.1e}")
    ax[0].axvline(L, ls=":", color="k", lw=0.8)
    ax[1].legend(fontsize=6, loc="upper left")
    ax[0].set_xlabel(r"$p/\kappa_*$")
    ax[0].set_ylabel(r"$p|\chi(p)|$ (peak = 1)")
    ax[1].set_xlabel(r"$p/\kappa_n$")
    ax[1].set_xlim(1e-3, 1e3)
    ax[2].set_xlabel(r"$p/\kappa_n$")
    ax[2].set_ylabel("minus the shallowest")
    save(fig, "three_body_momentum.pdf")


def branches():
    """Two Efimov branches from a_- to a_*, H fixed at unitarity, each in units of its own kappa_n."""
    L = 400.0
    p, w = grid(int(22.3 * math.log10(L / 1e-10)), 1e-10, L)
    H, _ = calibrate(p, w, L)
    fig, ax = plt.subplots(figsize=(W * 0.62, 2.9))
    for n in (1, 2):
        kn = math.sqrt(bound_states(p, w, L, H, LAMBDA0**-n / 1.1, LAMBDA0**-n * 1.1, n_per_unit=40)[0])
        am = a_minus(lambda ia: matrix(p, w, 0.0, L, H, ia)[0], kn)
        ast = a_star(p, w, L, H, kn)
        print(f"  n = {n}: kappa_n = {kn:.9g}, a_- kappa_n = {am * kn:.7f}, a_* kappa_n = {ast * kn:.8f}")
        xs, ys = [1 / (am * kn)], [0.0]
        gammas = np.concatenate([np.linspace(1 / am, 0, 14)[1:], np.geomspace(0.02 * kn, 0.98 / ast, 12)])
        last = kn
        for g in gammas:
            th = g * g if g > 0 else 0.0
            found = states_finite_a(p, w, L, H, g, 1e-4 * kn, 3 * kn, n_per_unit=20, xtol=1e-12)
            b = min(found, key=lambda r: abs(math.sqrt(r[0]) - last))[0]
            last = math.sqrt(b)
            xs.append(g / kn)
            ys.append(b / kn**2)
        xs.append(1 / (ast * kn))
        ys.append((1 / (ast * kn)) ** 2)
        X = np.sign(xs) * np.abs(xs) ** 0.5
        ax.plot(X, np.array(ys) ** 0.25, "o-" if n == 1 else "x--", ms=3, label=rf"$n={n}$")
    g = np.linspace(0, 1 / 0.0707, 200)
    ax.plot(g**0.5, (g**2) ** 0.25, ":", color="k", lw=0.8, label="atom + dimer")
    ax.set_xlabel(r"$\mathrm{sign}(a)\,|a\kappa_n|^{-1/2}$")
    ax.set_ylabel(r"$(B/\kappa_n^2)^{1/4}$")
    ax.legend()
    save(fig, "three_body_branches.pdf")


A_LIMIT = -1.5076299820            # kappa a_- on the shallow branches, equation without a cutoff


def cutoff():
    """The error of kappa_* a_- times Lambda, over two periods of Lambda, with H."""
    osc = []
    for L in 400.0 * LAMBDA0 ** np.linspace(0, 2, 41):
        p, w = grid(int(22.3 * math.log10(L / 1e-7)), 1e-7, L)
        H, _ = calibrate(p, w, L)
        osc.append((L, H, (a_minus(lambda ia: matrix(p, w, 0.0, L, H, ia)[0], 1.0) - A_LIMIT) * L))
    L, H, E = map(np.array, zip(*osc))
    print(f"  (kappa_* a_- - limit) Lambda between {E.min():.2f} and {E.max():.2f}; first and last {E[0]:.3f}, {E[-1]:.3f}")
    fig, ax = plt.subplots(2, 1, figsize=(W * 0.62, 3.4), sharex=True)
    Hp = H.copy()
    Hp[1:][np.diff(H) > 0] = np.nan
    ax[0].semilogx(L, Hp, ".-", ms=3)
    ax[0].set_ylim(-10, 10)
    ax[0].set_ylabel(r"$H$")
    ax[1].semilogx(L, E, ".-", ms=3)
    ax[1].set_ylabel(r"$(\kappa_*a_- - \mathrm{lim})\Lambda/\kappa_*$")
    ax[1].set_xlabel(r"$\Lambda/\kappa_*$")
    save(fig, "three_body_cutoff_cycle.pdf")


def recombination_rate():
    """Recombination into the shallow dimer against Petrov's form, without and with deep dimers."""
    p, w = grid(int(22.3 * math.log10(100 / 1e-12)), 1e-12, 100.0)
    H, _ = calibrate(p, w, 100.0)
    k2 = math.sqrt(bound_states(p, w, 100.0, H, 1e-3, 3e-3)[0])
    u = np.linspace(math.log(0.05), math.log(0.05) + 2 * math.pi / S0, 81)
    C = np.array([recombination(p, w, 100.0, H, math.exp(t) / k2) for t in u])
    i = 1 + np.argmin(C[1:40])
    zero = minimize_scalar(lambda t: recombination(p, w, 100.0, H, math.exp(t) / k2),
                           bracket=(u[i - 1], u[i], u[i + 1]), tol=1e-10)
    gamma = math.pi / 2 - S0 * zero.x
    worst = max(abs(c / petrov(math.exp(t), gamma) - 1) for t, c in zip(u, C) if petrov(math.exp(t), gamma) > 1)
    print(f"  zero at a kappa_2 = {math.exp(zero.x):.6f}; largest C {C.max():.3f} (C_max {C_MAX:.3f});"
          f" largest relative difference from Petrov where C > 1: {worst:.1e}")
    eta = 0.1
    Hc, _ = calibrate(p, w, 100.0, B_ref=cmath.exp(2j * eta / S0))
    Cc = np.array([recombination(p, w, 100.0, Hc, math.exp(t) / k2) for t in u])
    Pc = np.array([petrov(math.exp(t), gamma, eta) for t in u])
    print(f"  eta_* = {eta}: largest relative difference from Petrov {np.max(np.abs(Cc / Pc - 1)):.1e}")
    fig, ax = plt.subplots(figsize=(W * 0.62, 2.6))
    x = np.exp(u)
    ax.semilogx(x, C, "o", ms=2.5, label=r"solver, $\eta_*=0$")
    ax.semilogx(x, [petrov(t, gamma) for t in x], "-", lw=0.8, label="Petrov")
    ax.semilogx(x, Cc, "s", ms=2.5, label=rf"solver, $\eta_*={eta}$")
    ax.semilogx(x, Pc, "--", lw=0.8, label=rf"Petrov, $\eta_*={eta}$")
    ax.set_xlabel(r"$a\kappa_2$")
    ax.set_ylabel(r"$\alpha\, m/(\hbar a^4)$")
    ax.legend(fontsize=6)
    save(fig, "three_body_recombination.pdf")


def atoms():
    """a_- of the one-number model against the eleven resonances (numbers from notebooks/4_39K_potassium)."""
    res = HERE.parent / "4_39K_potassium" / "results"
    curve = json.load(open(res / "atoms_curve.json"))
    fig, ax = plt.subplots(figsize=(W * 0.62, 2.9))
    ax.semilogx(curve["s_res"], curve["a_minus_rvdw"], "-", label="model")
    seen = {}
    marks = {"133Cs": ("o", "C1"), "85Rb": ("^", "C2"), "39K": ("s", "C3"), "7Li": ("D", "C4")}
    for r in csv.DictReader(open(res / "atoms_results.csv")):
        lab = r["atom"] if r["atom"] not in seen else None
        seen[r["atom"]] = 1
        ax.errorbar(float(r["s_res"]), float(r["a_minus_measured_rvdw"]), yerr=float(r["error_rvdw"]),
                    fmt=marks[r["atom"]][0], color=marks[r["atom"]][1], ms=4, capsize=2, label=lab)
    ax.set_ylim(-26, -6)
    ax.set_xlabel(r"$s_{\rm res}$")
    ax.set_ylabel(r"$a_-/r_{\rm vdW}$")
    ax.legend(fontsize=7, loc="lower right")
    save(fig, "three_body_atoms.pdf")


PARTS = dict(tower=tower, tail=tail, running=running, momentum=momentum, branches=branches, cutoff=cutoff,
             recombination=recombination_rate, atoms=atoms)

if __name__ == "__main__":
    for name in sys.argv[1:] or PARTS:
        print(name)
        PARTS[name]()
