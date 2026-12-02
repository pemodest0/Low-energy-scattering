# Findings

## Zero-range solver (Madeira's notes)

- Every checkable statement of the notes is reproduced (83 of 83), in Python and in Julia, the two
  agreeing to 1e-12 (the recombination rate to 1e-7, because of the pole subtraction).
- Beyond the notes: finite scattering length (Table 3 to every digit), the thresholds a_- and a_*
  (kappa a_- = -1.5076300, a_* kappa = 0.07076453), deep dimers with a complex three-body parameter,
  the first-order effective range (d ln|a_-| / d(r_e/|a_-|) = 1.2495, against 1.250 from the universal
  relation of Ji, Braaten, Phillips and Platter), recombination against Petrov's formula, and the
  equation without a cutoff.
- The cutoff acts like a range: thresholds are off by kappa/Lambda, energy ratios by (kappa/Lambda)^2,
  with a coefficient that cycles with the three-body coupling.
- <R^2> kappa^2 = (1 + s0^2)/3 = 0.670838 for every Efimov state with the hyperradius of Braaten and
  Hammer; their printed Eq. (161) is twice that, which is <x^2> with x = sqrt2 kappa R (convention checked
  first).

## Potassium-39

- The separable (one-term) model with every closed channel in the pair propagator gives a_- within
  3-8 % of experiment at 33.58, 402.74, 472.33 and 561.14 G, and B0/B1 = 522.3.
- The full pair t-matrix calculation disagreed with the published one (Secker et al., arXiv
  2011.07943, same approximation) by 16 % (-16.8 with 8 terms against -14.52). The cause: the smooth part of the pair t-matrix
  is expanded in separable terms, and with several deep dimers that expansion converges through a
  false plateau (4, 8 and 10 terms agree and are wrong; the answer jumps between 12 and 14 terms for
  a square well with two deep dimers, and needs all 350 terms for potassium). Nothing was wrong in the
  formalism; the expansion was stopped too early, and comparing two nearby truncations could not show it.
- Untruncated, the calculation reproduces the published values: -14.07 against -14.19 r_vdW with their
  Lennard-Jones potentials, -14.5 against -14.52 with realistic potentials (33.58 G), within the few
  percent the published calculation claims (they fit K3; we read a_- where the eigenvalue reaches 1).
- The decisive calculation (same truncation as the separable model, full t-matrix, nothing truncated):
  B0/B1 = 521.5 (402.74 G) and 518.3 (33.58 G), near 522: for the ratio the separable model holds.
  But |a_-| = 16-17 r_vdW, 19-24 % above the separable value and above experiment; the ground trimer is
  35-41 % less bound. Keeping every pair channel in the exchange brings 33.58 G to -14.49: the closed
  channels in the exchange are worth about 15 % there (direct run with 50 spectator momenta: -14.5;
  0.44 or 2.6 standard deviations from the measured -14.05(17)).
- At 402.74 G the same all-channel calculation gives a_- = -20.7 (grid-converged: 50 -> 60 spectator
  momenta moves it by 0.08; at 33.58 G the same step changes nothing), against -15.95 open-channel only and -12.8(6) measured: the closed channels
  move it away from experiment, so "the separable model agrees because of a compensation" fails there.
- Third atom's spin free (potassium_trimer.py, spin-free section; steps 22 and 23): every spectator atomic state,
  each with its own block, eliminated exactly into an effective kernel. Nearest states (1,0), (1,-1) at
  4.5 and 9.8 E_vdW; f = 2 at 54-68 E_vdW. With converged block grids (32-48 points) freeing the spin moves
  a_- by about -1.3 r_vdW (fixed -19.4 -> free -20.6 at 24 incoming points), i.e. to about -22: further
  from experiment. With 36 incoming points the two nearest states give -20.0 -> -21.5 (shift -1.45
  against -1.37 at 24): the shift does not depend on that grid. With s waves only, the fixed spin is
  not the cause. Qualifier: in the published calculation at 33.58 G (Table II) s-wave-only free spin
  moves a_- from -14.19 to -18.34, while with partial waves up to 8 the two agree (-13.55, -13.37);
  an s-wave-only spin comparison can be off by several r_vdW. Partial waves with the spin free decide it.
- Zero range plus effective range gives B0/B1 = 535-543 at 402.74 G (544 at 472.33 G): it overestimates
  the ratio.

## Other atoms, one number per resonance

- A van der Waals pair at unitarity, one separable term, and the resonance strength s_res
  (R* = abar/s_res): no fit. Cesium, rubidium-85 and potassium-39 at its broad resonances within
  0.5-17 % of experiment. It fails at the two narrow ones (lithium-7, potassium-39 at 162 G), always
  predicting a larger |a_-|. For lithium-7 |1,1>, van de Kraats et al. (arXiv 2309.13128, 2405.03504)
  get -8.79 with the third atom's spin free (fixed: -40.5) against -8.43(37) measured by Gross et al.;
  the -7.76(31) in our table is Dyke et al.'s independent measurement.
- Systematic: the broad limit of this model is -10.08, while the open-channel separable model with the
  realistic potassium potential gives -10.86 (van de Kraats et al.: -10.85). Both have the universal
  effective range; the one-term form factor keeps the inner shape of the potential, worth about 7 %.

## Open

- What separates 402.74 G from experiment: with s waves only, not the closed channels, not the third
  atom's spin. Pair partial waves with the spin free decide it.
- Other resonances not run untruncated with every channel.

## Next codes and benchmarks

1. Pair partial waves beyond s. Benchmark: published 33.58 G sequence, -14.52 to -14.03.
2. 162, 472 and 561 G untruncated with every channel.
3. Port the kernel build to Julia or a graphics card; full-rank solves are memory-bound.

Done: notebooks/4_39K_potassium/test_potassium.py recomputes eight stored eigenvalues from the saved tables (largest difference
6e-5) and notebooks/3_three_body/test_notes.py the 83 statements of the notes; together they guard the main numbers, not every one.

At 33.58 G the published sequence with pair partial waves takes -14.52 to -14.03; experiment -14.05.
