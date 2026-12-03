"""Fig. 7 of the notes, redrawn with our solver: H(Lambda) at fixed B_* for 121 cutoffs from 100 to 100 lambda_0^3,
N = 240, p_min = 1e-9 (Sec. 6.4 of the notes). Same axes, labels and look as the notes' figure.

    python make_figures.py
"""
import math
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "notebooks" / "3_three_body"))
from stm import grid, calibrate

LAMBDA0 = 22.69438
cutoffs = 100 * math.exp(math.pi / 1.006237825103) ** np.linspace(0, 3, 121)
runs = [calibrate(*grid(240, 1e-9, c), c) for c in cutoffs]
H = np.array([h for h, _ in runs])
print("largest |lambda - 1| over the sweep:", max(r for _, r in runs))

x = np.log(cutoffs / 100) / math.log(LAMBDA0)
H_plot = H.copy()
H_plot[np.abs(H) > 10] = np.nan                      # points far outside the window
H_plot[1:][np.diff(H) > 0] = np.nan                 # a jump up is a pole: do not join the branches

fig, ax = plt.subplots(figsize=(8, 4.5))
for k in range(4):
    ax.axvline(k, color="0.75", ls="--", lw=0.8)
ax.axhline(0, color="0.6", lw=0.7)
ax.plot(x, H_plot, color="#126e82", lw=2)
ax.set_xlim(0, 3)
ax.set_ylim(-8, 8)
ax.set_xlabel(r"$\ln[\Lambda/(100\kappa_*)]/\ln(22.69438)$")
ax.set_ylabel(r"$H(\Lambda)$")
ax.set_title("Three-body coupling at fixed reference trimer energy")
ax.text(0.02, 0.04, r"$N = 240,\quad p_{\min}/\kappa_* = 10^{-9}$", transform=ax.transAxes)
fig.tight_layout()
fig.savefig("figures/three_body_running.pdf")
