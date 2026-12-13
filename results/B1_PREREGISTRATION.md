# B1 pre-registration: Datatoms as bound states of digitons (square world)

Status: fixed before the B1 runs. Plan agreed by Tyler 15:57Z; go for this stage 18:39Z ("I was
thinking that had already started"); square pairs chosen over triangles on the decision card 18:43Z
(triangle world to be designed and built next). Mechanics dossier:
https://claude.ai/artifact/4g1vGTTNo34w1xoXrZvmxo

## World (datatomics/boundworld.py)

Revworld's field and block machinery (heat conduction on), but each cell holds four digiton slots
(TL, TR, BR, BL), any of which may be empty. A full cell is a Datatom. Energy, in quanta:

* chemistry, as revworld: complementary facing digitons of neighbouring cells, both active (fewer
  than two complementary filled neighbours in their own cell), ionic 4, covalent 2;
* strong binding inside a cell: S = 6 per pair of adjacent filled slots. Three arms:
  **flat** (any two digitons), **comp** (only complementary pairs: the dossier's "complement rule,
  scaled up"), **none** (S = 0, control).

Moves (involutions, field-gated, field-paid, at most 12 quanta per move as in revworld): swap columns,
swap rows, turn every cell, and **hop**: swap the contents of one facing slot pair across one of the
block's internal edges (pair chosen by tick), so a digiton moves to a neighbour's empty slot or two
facing digitons trade places. Hops are tried when only the BL gate bit is set.

Design notes, from the dossier's open questions: (1) the 12-quanta payment cap means one block can
settle at most two strong bonds, so S = 6 is the largest strong binding that still lets a digiton
leave a full cell; that is 1.5x an ionic face bond and 3x a covalent, not 10x. Removing one digiton
from a full flat atom needs 12 quanta from a single block (probability about n^12), which is what
makes it rare. (2) Complement versus flat binding is tested side by side, as offered to Tyler in the
dossier comments. (3) There are no intermediate states beyond partly filled cells.

## Calibration (disclosed)

One seed (99) per arm, 150k ticks, set run length and the loose density: flat condenses, comp
condenses more slowly, none does not; starting atoms survive in flat, mostly fall apart in comp and
none. Not part of the result.

## B1a: reversibility
L = 64, each arm, 3 seeds, atoms 0.15 + loose 0.05, field 0.25, 50k ticks forward then back: exact
return; energy and digiton counts per kind constant every 1,000 ticks.

## B1b: condensation from loose digitons (primary; the dossier's kill test)
L = 64, no starting atoms, each slot filled with a random digiton with probability 0.025, field 0.1,
each arm, 4 seeds, 600k ticks. Outcome F = share of digitons in full cells at the end. Shuffled
expectation (same digitons scattered at random over slots) is about 0.025^3 = 1.6e-5.
* PASS if flat or comp reaches mean F >= 0.25 AND exceeds the none arm by >= 0.20 in every seed.
* KILL if neither does (bound states do not form as built; return to whole Datatoms).

## B1c: stability of ready-made atoms (secondary)
L = 64, full random atoms at density 0.1, field n0 in {0.1, 0.25, 0.4}, each arm, 3 seeds, 600k ticks.
Outcome F at the end and the share of starting atoms whose cell never lost a digiton is not tracked;
F is reported per arm and temperature. Expectation (not a kill): flat keeps F >= 0.9 at n0 <= 0.25.

## Exploratory
Element abundances among condensed full cells against the composition of the loose digitons; share of
noble checkerboards; distribution of intrinsic (internal complementary) binding among condensed atoms
against random arrangements of the same digitons; hop counts; field temperature reached.

Outputs results/b1 (JSON + REPORT.md). Runner datatomics/run_b1.py.
