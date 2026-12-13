# L1 report: sun-and-sink light gradient (satcore triangle world)

Pre-registration: results/L1_PREREGISTRATION.md (7aae670). Records: L1_satcore.json. Code: datatomics/drive.py,
datatomics/graphcensus.py (geometry-blind census), datatomics/run_l1.py.

## Verdicts as pre-registered

* **P1, energy flow gives recurring molecules: NO.** Top-5 exact-kind recurrence across seeds: driven 0.00,
  closed 0.01 (bar 0.3).
* **P1c, coarse kinds: NO, and the reverse.** Driven 0.06, closed 0.17.
* **P2, ring table: no difference.** Ring-element recurrence driven 0.53, closed 0.56. The same few neutral
  ring elements recur with or without the light, as T4 found.

The prediction written before the run (P1 and P1c NO, no P2 difference) held.

## Flaw in the control (stated plainly)

The closed control was matched on its *starting* field (0.155, the driven worlds' mean occupancy in the
pilot). But binding releases heat, and a closed world keeps it: the controls ended at occupancy 0.246
(T about 0.89), while the driven worlds averaged 0.154, because the sink carries binding heat away. So the
two arms are not at the same heat, and P1/P1c compare a cooler graded world with a warmer uniform one. The
recurrence numbers are low in both, so the "no" is unlikely to flip, but a fair control should be matched
on end temperature.

## What the light did do (exploratory)

* **A steady gradient formed** in every driven world: occupancy about 0.21-0.23 near the sun, 0.07-0.10 at
  the sink.
* **Sorting, not new chemistry.** Free rings sit in the hot and middle bands (sun-side bands held 11-44 and
  4-28 rings per world). The band next to the sink had **zero rings in all 6 worlds**: cold matter there forms
  long open chains and branches (trees are 64-73% of driven mass, against 8-12% in the warmer closed worlds).
  This matches T4, where satcore rings peaked near T 0.75 and the coldest worlds favoured chains.
* The sun band and the sink band shared none of their top-5 cluster kinds (within-seed overlap 0.00).
* Diversity: effective number of exact kinds 115-148 in both arms; the driven worlds have more coarse kinds
  (111-135 vs 81-107), which fits a world that spans a range of temperatures.

## Reading

A steady sun-and-sink gradient sorts matter by temperature, but it does not create molecules that recur
better than at equilibrium. Each band behaves like a small equilibrium world at its own temperature. For
energy flow to select structures, something probably has to carry matter through hot-cold cycles (a
pulsed sun, or flow that moves matter between the bands), rather than letting each region settle.
