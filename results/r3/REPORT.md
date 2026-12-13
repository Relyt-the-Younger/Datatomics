# R3 report: does the Boltzmann law emerge for bonds?

Pre-registration: results/R3_PREREGISTRATION.md (7087127). Records: R3.json, R3_snapshots.json.

## Verdict as pre-registered: KILL

Across all 21 worlds, the slope of ln(r_c / r_none) against 1/T was 1.65 for ionic bonds (band
3 to 5) and 1.48 for covalent (band 1.5 to 2.5). Both fail, so the pre-registered rule says KILL.
The control passed (complementary-but-inert faces, slope 0.22, band -0.5 to 0.5), and reversibility
passed (3 of 3 exact rewinds over 50,000 ticks with bonds and heat conduction on; energy and charge
never changed).

## What the data actually show (exploratory, after the verdict)

The law holds in warm worlds and fails in cold ones.

| Field T | ln ratio ionic (Boltzmann 4/T) | ln ratio covalent (Boltzmann 2/T) |
| --- | --- | --- |
| 7.1 to 7.5 | 0.50 to 0.58 (0.53 to 0.63) | 0.28 to 0.35 (0.27 to 0.32) |
| 3.7 to 4.0 | 0.94 to 1.01 (1.01 to 1.08) | 0.55 to 0.63 (0.50 to 0.54) |
| 2.3 to 2.35 | 1.61 to 1.66 (1.70 to 1.74) | 1.02 to 1.06 (0.85 to 0.87) |
| 1.77 to 1.78 | 2.07 to 2.08 (2.24 to 2.26) | 1.43 to 1.45 (1.12 to 1.13) |
| 1.39 to 1.42 | 2.36 to 2.38 (2.82 to 2.87) | 1.72 to 1.78 (1.41 to 1.44) |
| 1.11 to 1.13 | 2.55 to 2.63 (3.54 to 3.59) | 1.95 to 2.09 (1.77 to 1.80) |
| 0.58 to 0.62 | 3.09 to 3.17 (6.4 to 6.8) | 2.53 to 2.58 (3.2 to 3.4) |

Restricted to T >= 2.3 (9 worlds), the slopes are 3.84 ionic and 2.56 covalent; restricted to
T >= 1.7 (12 worlds), 3.71 and 2.69. In the warm half, the ionic bond follows Boltzmann within 7 to
10%; the covalent bond is enriched about 30% beyond it.

Two things break the cold half:

1. **Saturation.** In the coldest worlds, 84 to 85% of active face pairs are bonded (52 to 54% ionic,
   31 to 32% covalent), against 24% at random. Once most faces are bonded, a Datatom cannot satisfy
   its remaining faces without breaking others (four fixed sides, one orientation), so the
   independent-pair formula the test relied on stops applying. This is frustration, as in real
   crystals and glasses, not a failure of thermodynamics.
2. **Not yet in equilibrium.** The coldest worlds were still heating (field density 0.141 to 0.155
   at tick 100k, 0.157 to 0.172 at 600k) and their ionic enrichment was still rising (3.01-3.12 to
   3.14-3.24 between the first and last ten snapshots). Cold worlds are slow, as stage 2 predicted.

The covalent excess at moderate T is probably the same correlation effect in milder form: a
Datatom held in place by an ionic bond on one side presents its other sides more often.

## Reading

The yardstick was wrong for half the range, not necessarily the physics. The pre-registration
assumed independent face pairs, which only holds while few faces are bonded. The right yardstick for
"Boltzmann emerged" is the full canonical distribution: the same lattice, the same moves and the same
bond energies, sampled by a standard Metropolis Monte Carlo at the measured T. If the reversible
world's census matches that sampler at every T, temperature has emerged with no dial; if not, it
has not. Recommended next: R3b, pre-registered on that yardstick, with cold worlds run long enough
to converge from both a hot and a cold start.
