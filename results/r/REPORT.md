# R0-R2 report: reversible block world, stages 0 to 2

Pre-registration: results/R0-2_PREREGISTRATION.md (77c2247, addendum c46672d before any run).
Code: datatomics/revworld.py, runner datatomics/run_rev.py, tests tests/test_revworld.py.
Records: R0.json, R1.json, R2.json in this folder. All three stages PASS; no kill test fired.

## Stage 0: field gas alone, PASS

* Exact rewind: 3 of 3 at L = 64 over 1,000,000 ticks forward and back; 3 of 3 at L = 256 over
  20,000. Every bit returned.
* Conservation: quanta per channel and total momentum never drifted (checked every 100,000 or
  1,000 ticks).
* Ballistic flight: excess variance exponent alpha = 2.06, 2.06, 2.07 (kill below 1.5).

## Stage 1: matter as fixed obstacles, PASS as pre-registered, with one real flaw found

* Exact rewind 3 of 3 (L = 256, 20,000 ticks, matter 0.3).
* Shadow: 0 quanta behind the obstacle in every seed, against 772, 598 and 674 in the control box.
* Diffusion in matter: alpha = 0.15, -0.23, -0.08. This passes the kill rule (alpha in matter not
  above 1.5), but the honest reading is that heat does not diffuse through fixed matter at all; it
  is trapped. A blob's variance stayed at 22 (start 21.9) for 1,024 ticks. Cause: any block holding
  matter freezes its quanta, and at matter density 0.3 about 76% of blocks hold matter.
* Exploratory fix (not pre-registered, flag `scatter=True`, default off so the records above stay
  reproducible): in blocks with matter, quanta turn a quarter turn instead of standing still. Then
  alpha in matter = 0.94 and 1.06 (2 seeds, true diffusion), rewind stays exact, and the shadow is
  unchanged (0 vs 772 and 598). Recommended as the default from stage 3, with its own pre-registered
  check.

## Stage 2: moving matter, no bonds, PASS

* Exact rewind 3 of 3 (L = 256, 20,000 ticks, about 0.4 accepted moves per block per tick).
* Frozen when cold: 0 moves in 3 seeds at field density 0 over 5,000 ticks.
* Mobility rises steeply with field density (mean squared displacement at tick 4,000, seed means):
  0.02: 0.07, 0.05: 2.3, 0.1: 44, 0.2: 497, 0.4: 2,820. Strictly increasing as required. MSD exponent
  at 0.2 = 0.96, 0.96, 0.94 (diffusive).
* Second law: with all quanta starting in the left half, coarse-grained entropy rose from 32,7xx to
  49,101, 48,243 and 48,271 (maximum about 53,200), passing the half-gap rule in 3 of 3; the left
  half's share of quanta fell from 1.00 to about 0.69 and was still falling. Fragile rewind (one
  field bit flipped at tick 4,000): the world did not return; 75-77% of cells ended with a different
  field, and the left share came back only to 0.59-0.61 (kill above 0.9). Without the flip the
  rewind is exact.

## What this means

The reversible frame works: rewinds are exact, conservation is exact, cold matter is frozen and
warm matter jiggles in proportion to its heat, and entropy rises in a world whose every step can
be undone. Stage 3 (bond energy, emergent Boltzmann law) is the first test of new physics rather
than of construction, and waits for C2's verdict. Before it, the scatter fix should become the
default, because stage 3 needs heat to reach bonded clusters.
