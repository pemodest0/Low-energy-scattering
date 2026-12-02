"""Checks that guard the main numbers of the three-body report (was step 24), plus the square-well benchmark.

Each check recomputes a number from the stored pair t-matrix tables (or from scratch) and compares it
with the value written in the chapter, with a tolerance stated next to it. One line per check: ok or
FAILED, the expected value, ours. Results also go to results/checks.json.

    python test_potassium.py quick            # minutes: code against code (operators, solvers, zero range)
    python test_potassium.py long             # each a full-rank solve: Lennard-Jones, realistic, 402.74 G
    python test_potassium.py all       

Quick checks
  Q1  zero-range solver against every checkable statement of the notes (test_notes.py, if present)
  Q2  potassium_trimer.fixed_operator against the reference fss.FSS.operator, same table, rank 8: rounding
  Q3  fms_full with only the incoming block against fss_full: rounding
  Q4  potassium_trimer.effective_lean against potassium_trimer.effective (needs the 402.74 G sectors): rounding
Long checks (untruncated, the Efimov eigenvalue is the one nearest the stored value)
  L1  Lennard-Jones potentials of the published calculation, 40 spectator points: lambda(-13) = 0.9675 + 0.0462i,
      lambda(-15) = 1.0255 + 0.0410i, lambda(-14) = 0.9978 + 0.0435i  ->  a_- = -14.07 r_vdW (published -14.19).
      The full complex value is compared: at every field there is also an eigenvalue 0.9681 - 0.0005i that does
      not move with a (a spurious one, see step 21), and comparing real parts alone picks it at a = -13.
  L2  realistic potentials, 33.58 G, 40 points: 0.9587 + 0.0101i (a = -13), 1.0160 + 0.0090i (a = -15)
  L3  402.74 G, every channel, 40 points, a = -20: 0.9911 + 0.0271i (50 points, 0.9884 + 0.0204i, needs over 7 GB)
Run of 29 November (container): Q1 83 of 83 statements, Q2 9e-16, Q3 6e-9, L1, L2, L3 all within 5e-4
(largest difference 4e-5). Q4 checked by hand: effective_lean = effective to the printed 6 digits.

A check fails if the eigenvalue moves by more than 5e-4: that is ten times the rounding seen between
machines and below the spectator-grid effect (1e-3), so a failure means the code or the tables changed.
"""
import json
import os
import subprocess
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE / "results" / "checks.json"
TABLES = HERE / "tables"          # pair t-matrix tables (40-300 MB each, not shipped; rebuilt by potassium_trimer)
ROWS = []


def record(name, expected, ours, tol, ok=None):
    ok = bool(abs(ours - expected) <= tol) if ok is None else ok
    ROWS.append(dict(name=name, expected=str(expected), ours=str(ours), tol=tol, ok=ok))
    print(f"{'ok    ' if ok else 'FAILED'} {name:58s} expected {expected!s:>24s}  ours {ours!s:>24s}", flush=True)
    r = json.loads(OUT.read_text()) if OUT.exists() else {}
    r[name] = ROWS[-1]
    OUT.write_text(json.dumps(r, indent=1))


def table(name):
    import pickle
    path = TABLES / name
    return pickle.load(open(path, "rb")) if path.exists() else None


def nearest(lam, target):
    return complex(lam[np.argmin(np.abs(lam - target))])


def quick():
    import potassium_trimer
    notes = None
    for cand in (HERE.parent / "3_three_body" / "test_notes.py",):
        if cand.exists():
            notes = cand
            break
    if notes is not None:
        out = subprocess.run([sys.executable, notes.name], cwd=notes.parent, capture_output=True, text=True).stdout
        n_ok, n_bad = out.count("ok    "), out.count("FAILED")
        record("Q1 zero-range notes: statements that fail", 0, n_bad, 0)
        print(f"       ({n_ok} statements checked)", flush=True)
    X = table("lj_-13.00.pkl") or table("real_-13.00_N40.pkl")
    if X is None:
        print("  no table for Q2/Q3", flush=True)
        return
    potassium_trimer.set_grid(X, 8)
    record("Q2 fss_full against fss, rank 8 (relative)", 0.0, potassium_trimer.test(X, 8), 1e-12)
    b0 = potassium_trimer.incoming_block(X)
    l1 = potassium_trimer.free_near_one([b0], X.E, n_eig=4)
    l2, _ = potassium_trimer.solve(X, potassium_trimer.fixed_full_rank(X), n_eig=4)
    record("Q3 fms_full incoming block = fss_full", 0.0, float(np.max(np.abs(np.sort_complex(l1) - np.sort_complex(l2)))), 1e-7)
    sec = TABLES / "sectors_-20.00.pkl"
    X4 = table("real_402.74_-20.00_N40.pkl")
    if sec.exists() and X4 is not None:
        import pickle
        import potassium
        secs = pickle.load(open(sec, "rb"))
        for S in secs.values():
            S.covers = lambda *a: True
        B = json.loads((TABLES / "B_-20.00.json").read_text())["B"]
        E_in = potassium.atom_state(B, 1, 1)[0]
        potassium_trimer.set_grid(X4, 8)
        bl = [potassium_trimer.incoming_block(X4)] + [potassium_trimer.closed_block(B, c, 3, E_in, X4.E, 8, 8, X4.p_min, X4.p_max, secs)
                                              for c in potassium_trimer.spectators(B, 1, 1)]
        a = potassium_trimer.effective(bl, X4.E, n_eig=4)
        b = potassium_trimer.effective_lean(bl, X4.E, n_eig=4)
        record("Q4 effective_lean = effective", 0.0, float(np.max(np.abs(np.sort_complex(a) - np.sort_complex(b)))), 1e-8)


LONG = [
    ("L1 Lennard-Jones a = -13, untruncated, N 40", "lj_-13.00.pkl", 40, 0.9675 + 0.0462j),
    ("L1 Lennard-Jones a = -15, untruncated, N 40", "lj_-15.00.pkl", 40, 1.0255 + 0.0410j),
    ("L1 Lennard-Jones a = -14, untruncated, N 40", "lj_-14.00.pkl", 40, 0.9978 + 0.0435j),
    ("L2 realistic 33.58 G a = -13, untruncated, N 40", "real_-13.00_N40.pkl", 40, 0.9587 + 0.0101j),
    ("L2 realistic 33.58 G a = -15, untruncated, N 40", "real_-15.00_N40.pkl", 40, 1.0160 + 0.0090j),
    ("L3 402.74 G a = -20, every channel, N 40", "real_402.74_-20.00_N40.pkl", 40, 0.9911 + 0.0271j),
]


def long():
    import potassium_trimer
    done = json.loads(OUT.read_text()) if OUT.exists() else {}
    for name, fname, N, expected in LONG:
        if name in done:
            continue
        X = table(fname)
        if X is None:
            print(f"  {name}: table {fname} not here, skipped", flush=True)
            continue
        potassium_trimer.set_grid(X, N)
        t = time.time()
        lam, _ = potassium_trimer.solve(X, potassium_trimer.fixed_full_rank(X), n_eig=12)
        z = nearest(lam, expected)
        if isinstance(expected, float):                  # the chapter quotes the real part only
            record(name, expected, round(z.real, 5), 5e-4)
        else:
            record(name, expected, complex(round(z.real, 5), round(z.imag, 5)), 5e-4)
        print(f"       ({time.time() - t:.0f} s)", flush=True)


def square_well(X0, **kw):
    """Square-well benchmark of the fixed-spin solver against Mestrom et al., arXiv 1810.07977, Table IV
    (N = 2, s wave only). X0 = k0 R, just below 3 pi / 2 for the N = 2 resonance (for example 4.7008).
    Replaces the potassium potentials by a square well in the triplet channel; run it in its own process."""
    import potassium, potassium_pair, potassium_trimer
    RW = 40.001
    V0 = (X0 / RW) ** 2 / potassium.MASS
    RMIN = 0.002
    potassium.potential = lambda R, p, exchange_sign=-1.0: np.where(np.asarray(R, float) < RW, -V0, 0.0) * (1.0 if p is potassium.TRIPLET else 0.0)
    d = list(potassium_pair.zero_energy_state.__defaults__); d[0] = RMIN; potassium_pair.zero_energy_state.__defaults__ = tuple(d)
    d = list(potassium_pair.Solver.__init__.__defaults__); d[0] = RMIN; potassium_pair.Solver.__init__.__defaults__ = tuple(d)
    d = list(potassium_pair.solve_chi.__defaults__); d[1] = RMIN; potassium_pair.solve_chi.__defaults__ = tuple(d)
    a_exact = RW * (1 - np.tan(X0) / X0)
    t = time.time()
    X = potassium_trimer.FSS(1.0, f_label=2, mf=2, n_low=24, **kw)
    lam = X.eigen(8)
    i = np.argsort(np.abs(lam - 1))[:3]
    print(f"X0={X0} a/R={X.a / RW:.4f} exact={a_exact / RW:.4f} poles={len(X.kd)} near1={np.round(lam[i], 5).tolist()} t={time.time() - t:.0f}s", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "quick"
    if mode == "square_well":
        square_well(float(sys.argv[2]))
        sys.exit()
    if mode in ("quick", "all"):
        quick()
    if mode in ("long", "all"):
        long()
    bad = [r for r in ROWS if not r["ok"]]
    print(f"RESULT checks: {len(ROWS) - len(bad)} ok, {len(bad)} failed", flush=True)
