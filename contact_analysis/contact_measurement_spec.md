Contact set: any antibody atom within 5.0 Å of any antigen atom, restricted to CDR positions.
Antigen chains: 9NH7 → chains B and H; 9NFU → chain A. Antibody chains: E and C respectively.
Superposition: framework backbone N, Cα, C only, CDRs excluded from the fit, Kabsch, per domain — 9NFU split at author residue 130, matching compute_RSMD.py.
Measure 1: Cα displacement of each contact residue after that fit; preserved below 3 Å (primary) and 2 Å (secondary).
Measure 2: fraction of contact positions keeping the reference amino acid.
Output: one row per contact residue per design.

  Note for the write-up: the permutation p-value has a floor of
  1/(100,000+1) = 1.0e-05. A value
  at that floor is a limit of the resampling budget, not a
  measurement -- report it as an upper bound, as the humanness
  comparisons already do.