# R3 pre-registration: does the Boltzmann law emerge for bonds?

Status: fixed before the R3 sweep. Go: coordinator 2026-12-12 17:41Z after C2's verdict (plan
approved by Tyler 15:57Z). Stage 3 of the design study's build plan.

## Change of default

`scatter=True` is now the default in revworld.World (quanta take a quarter turn in blocks holding
matter, so heat diffuses through matter; R1 found it trapped otherwise). R0-R2 records are
reproduced by run_rev.py with scatter=False pinned.

## Physics under test

Bonds on (revworld, as in R0-2 pre-registration): touching complementary digiton faces between
neighbouring Datatoms with both digitons active: ionic 00-11 = 4 quanta, covalent 01-10 = 2.
Forming releases quanta into designated diagonal slot pairs; breaking requires them full. No
temperature parameter exists anywhere in the rule.

Temperature is read from the field: n = quanta / (4 L^2), T = 1 / ln((1 - n) / n) (each channel
slot holds at most one quantum of energy 1, and quanta number is not conserved, so the bath is
Fermi-like with zero chemical potential).

Prediction (Boltzmann, independent face pairs): for face-pair class c against active
non-complementary pairs, ln(r_c / r_none) = E_c / T, where r = observed count / count expected
after shuffling bytes among occupied cells with random orientations (positions and composition
fixed). So slopes against 1/T: ionic 4, covalent 2, complementary-but-inert 0.

## Calibration (disclosed)

Two calibration runs (seed 99, L = 64, matter 0.2, initial field 0.2 and 0.4, 600k ticks) set the
run length: the census settles within about 50k ticks, and bond formation heats the field
(0.2 -> 0.36). Their two-point slopes were about 4.0 (ionic) and about 3 (covalent). They are not
part of the result. The pass bands below are fixed from the theory (+-25%), not from calibration.

## Sweep

L = 64, matter density 0.2, initial field density n0 in {0.02, 0.1, 0.2, 0.3, 0.4, 0.45}, plus
matter density 0.1 with n0 = 0.02 (to reach the coldest worlds), 3 seeds each (21 runs), 600k
ticks. Census every 10k ticks from 100k to 600k (51 snapshots, 5 shuffles each). Per run: mean n,
T, and pooled r_c (sums of observed and of expected counts over the snapshots).

## Outcomes

* O1 (primary, Boltzmann law): least-squares slope (with intercept) of ln(r_c/r_none) on 1/T across
  the 21 runs. PASS if ionic slope in [3, 5] AND covalent slope in [1.5, 2.5].
* O2 (control): complementary-but-inert slope within [-0.5, 0.5].
* O3 (reversibility and conservation with bonds and scatter on): L = 64, matter 0.2, field 0.2,
  3 seeds, 50,000 ticks forward and back: exact return, energy (quanta minus bond energy) and
  charge constant throughout.
* KILL if O1 fails for both bond types, or O3 fails. If only one bond type fails O1, the verdict is
  PARTIAL and the deviation is analysed before stage 4.

Exploratory (no verdict): ratio ionic/covalent slope; cluster size distribution; equilibrium n
versus initial n; per-run residuals.

Outputs results/r3 (JSON + REPORT.md). Runner datatomics/run_r3.py.
