"""Figures of the report that are not produced by the zero-range notebook. Numbers from the step files
(step 21 results in ../../notebooks/4_39K_potassium/results/results.json, and atoms_results.csv there).
atoms_curve.json there: atoms.a_minus(Pair(), r_star=ABAR/s_res) at 36 values of s_res from 0.4 to 3000."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# a_- against the number of terms kept in the smooth part of the pair t-matrix (350 = nothing truncated)
lj_rank = [8, 128, 160, 200, 260, 300, 350]
lj_am = [-17.87, -15.15, -14.70, -14.60, -14.24, -14.21, -14.07]   # 350: three fields, as in the text
real_rank = [8, 200, 260, 350]
real_am = [-16.77, -14.75, -14.56, -14.38]
sw_rank = [4, 8, 10, 12, 14, 16, 20, 24, 32, 40]
sw_lam = [0.7916, 0.8073, 0.8186, 0.9882, 0.9994, 0.9994, 0.9994, 0.9994, 0.9994, 0.9994]

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
ax[0].plot(sw_rank, sw_lam, "o-")
ax[0].axhline(1.0, ls="--", lw=0.8)
ax[0].set_xlabel("terms kept")
ax[0].set_ylabel(r"Re $\lambda$ at $a = -10.57\,R$")
ax[0].set_title("square well, two deep dimers")
ax[1].plot(lj_rank, lj_am, "o-", label=r"$^{39}$K, Lennard-Jones")
ax[1].plot(real_rank, real_am, "s-", label=r"$^{39}$K, realistic")
ax[1].axhline(-14.19, ls="--", lw=0.8, color="C0", label="published, Lennard-Jones")
ax[1].axhline(-14.52, ls=":", lw=0.8, color="C1", label="published, realistic")
ax[1].set_xlabel("terms kept (350 = untruncated)")
ax[1].set_ylabel(r"$a_-$ ($r_{\rm vdW}$)")
ax[1].set_title("33.58 G, every channel in the exchange")
ax[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig("figures/three_body_truncation.pdf")

RES = Path(__file__).resolve().parent.parent.parent / "notebooks" / "4_39K_potassium" / "results"
rows = list(csv.DictReader(open(RES / "atoms_results.csv")))
import json
curve = json.load(open(RES / "atoms_curve.json"))
ABAR = 0.955978
fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.plot(curve["s_res"], curve["a_minus_rvdw"], "-", color="C1", lw=2, label="one-number model")
ax.axhline(-10.08, ls="--", lw=0.8, color="C1")
ax.text(1500, -10.25, "broad limit $-10.08$", ha="right", va="top", fontsize=8, color="C1")
ss = [x for x in curve["s_res"] if x < 3]
ax.plot(ss, [-10.9 * ABAR / x for x in ss], ":", color="gray", lw=1.2, label=r"narrow limit $-10.9\,R^*$")
marks = {"133Cs": ("o", "C0"), "85Rb": ("^", "C2"), "39K": ("s", "C3"), "7Li": ("D", "C4")}
seen = set()
for r in rows:
    m, c = marks[r["atom"]]
    lab = {"133Cs": r"$^{133}$Cs", "85Rb": r"$^{85}$Rb", "39K": r"$^{39}$K", "7Li": r"$^{7}$Li"}[r["atom"]]
    ax.errorbar(float(r["s_res"]), float(r["a_minus_measured_rvdw"]), yerr=float(r["error_rvdw"]), fmt=m, color=c,
                ms=6, capsize=2, label=lab if r["atom"] not in seen else None)
    seen.add(r["atom"])
ax.set_xscale("log")
ax.set_ylim(-26, -6)
ax.set_xlabel(r"resonance strength $s_{\rm res}$ (narrow $\leftarrow$ $\rightarrow$ broad)")
ax.set_ylabel(r"$a_-$ ($r_{\rm vdW}$)")
ax.legend(fontsize=8, loc="lower right")
fig.tight_layout()
fig.savefig("figures/three_body_atoms.pdf")
fig.savefig("figures/three_body_atoms.png", dpi=200)
