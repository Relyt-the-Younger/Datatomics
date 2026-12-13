# R0-R2 pre-registration: reversible block world, stages 0 to 2

Status: fixed before any R run. Design study: https://claude.ai/artifact/WdBjwJk6sku8ALcbhpzhWq
Approved by Tyler 2026-12-12 ("Perfect, lets do it!"). Stage 3 (bond energy as a result) waits
for C2's verdict; this file covers stages 0 to 2 only.

## World (datatomics/revworld.py)

* L x L torus, L a multiple of 4. Each cell: occupancy bit, Datatom byte (four digitons in a 2x2
  square, pairs 0..3 = TL, TR, BR, BL clockwise, as C2), four field channels (one bit each).
* Margolus partition p = t mod 2: blocks of 2x2 cells with origin offset (p, p).
* Field half (every block of partition p, every channel independently): if any cell of the block
  holds matter, nothing moves (quanta bounce back). Otherwise, if exactly two quanta sit on one
  diagonal and the other diagonal is empty, the block's channel turns a quarter turn (HPP
  collision; clockwise when (t div 2) is even, anticlockwise otherwise). Otherwise the channel
  turns a half turn, so quanta fly diagonally.
* Matter half (stage 2 on): four sub-steps, one per block colour (bx mod 2, by mod 2), so blocks
  updated together share no edges. Gate channel g = t mod 4. The gate value is the 4 gate bits of
  the block. Gate 0: nothing. Otherwise the lowest set gate bit chooses: TL = swap columns, TR = swap
  rows, BR = turn every Datatom in the block a quarter turn by a pair-swap on its rotation orbit
  (J on even t div 2, K on odd), BL = nothing. Every move is an involution, and the gate channel
  is never written in the matter half, so the matter half is its own inverse when the sub-steps
  are run in reverse order.
* Bond energy (code present, OFF for all pre-registered results here; used only in an engineering
  test): touching complementary digiton faces (XOR = 3) between neighbouring Datatoms, both
  digitons with free valence (fewer than two internal complementary partners), ionic 4 quanta,
  covalent 2. A move changing bond energy by k quanta is accepted only if k <= 12 and the first k/2
  designated diagonal slot pairs in the non-gate channels are all empty (energy released) or all
  full (energy absorbed); they are then filled or emptied. Deviation from the design note: a
  digiton with one free valence keeps both outer faces active (closed shells still inert).
* Simplifications vs the design note, to be revisited: no rigid block quarter turns (column and row
  swaps already carry vertical and horizontal pairs intact); no sun or sink.

## Stage 0: field gas alone (no matter)

* R0a exact rewind: L = 64, field density 0.25 per slot, 3 seeds, 1,000,000 ticks forward then
  1,000,000 inverse ticks. L = 256, 3 seeds, 20,000 ticks each way.
* R0b conservation: quanta per channel and total momentum (velocity from block corner) checked
  every 1,000 ticks in the L = 256 runs.
* R0c ballistic flight: L = 256, a 16 x 16 blob of quanta at density 0.5 in all channels, nothing
  else. Spatial variance of quanta positions (unwrapped about the start centre, measured while the
  blob is under L/2 wide) at ticks 8..64; fit variance ~ t^alpha.
* KILL if any rewind differs by one bit, any conserved count drifts, or alpha < 1.5.

## Stage 1: matter as fixed obstacles (matter half off)

* R1a exact rewind: L = 256, matter density 0.3 random bytes, field 0.25, 3 seeds, 20,000 ticks.
* R1b diffusion in matter: same blob as R0c but placed in a world filled with fixed matter at
  density 0.3; ticks 64..1024. Also the vacuum blob of R0c as control.
* R1c shadow: L = 256, a 32 x 32 beam packet of quanta all moving (+1, +1) (channel 0, density
  0.5), aimed at a solid 24 x 24 matter square centred 64 cells ahead along the diagonal. After
  128 ticks, count quanta in the 24 x 24 square region directly behind the obstacle (centred 48
  cells beyond it along the diagonal) and in a control region of the same size displaced 48 cells
  sideways (perpendicular to the beam) from it.
* KILL if a rewind fails; if alpha in matter > 1.5 or alpha in vacuum < 1.5 (heat crosses matter as
  fast as space); or shadow count >= 0.5 x control count. (If control is empty the test is
  undefined and the geometry is wrong, not a kill.)

## Stage 2: moving matter, no bonds

* R2a exact rewind: L = 256, matter 0.3, field 0.25, 3 seeds, 20,000 ticks, with the matter half.
* R2b frozen when cold: field density 0, 3 seeds, 5,000 ticks; count matter moves.
* R2c mobility vs heat: L = 128, matter 0.3, field density in {0.02, 0.05, 0.1, 0.2, 0.4},
  3 seeds each, 4,000 ticks. Mobility = mean squared displacement of Datatoms (tracked by a label
  that moves with them; labels are not physics). Also MSD exponent at density 0.2.
* R2d second law: L = 128, matter 0.3, all field quanta (density 0.5 per slot) start in the left
  half. Coarse-grained entropy S(t) = sum over 8 x 8 patches of the Shannon entropy of patch field
  occupancy, every 50 ticks to 4,000. Fragile rewind: at tick 4,000 flip one field bit, run 4,000
  inverse ticks, measure the fraction of cells whose field differs from the start state, and the
  left-half share of quanta.
* KILL if a rewind fails; any matter move at field 0; mobility not strictly increasing with field
  density across the 5 levels (seed means); S(t) at 4,000 not above S(0) by at least half the gap
  to its maximum; or the fragile rewind returns the left half to > 0.9 of its starting share.

## Records

Outputs runs/r (scratch) and results/r (JSON summaries + REPORT.md). Runner datatomics/run_rev.py.
Tests tests/test_revworld.py (rewind with bonds on, energy conservation with bonds on, involution
checks, rotation orbits).

## Addendum before any run (same day, code review, no data seen)

* R1c geometry as written cannot work: a 32 x 32 packet moving diagonally sweeps a band only about
  45 cells wide, so a control box 48 cells to the side lies outside the beam. Corrected geometry:
  L = 256; a 64 x 64 packet centred (64, 64) (quanta on the moving-(+1,+1) sublattice, channel 0,
  density 0.5); a 16 x 16 obstacle centred (128, 128); shadow box 16 x 16 centred (176, 176);
  control box 16 x 16 centred (192, 160) (16 diagonal steps to the side, inside the beam, outside
  the obstacle's shadow). Counts summed over ticks 100 to 124. Kill unchanged: shadow >= 0.5 x control.
* "Variance ~ t^alpha" is fitted on the excess variance over the blob's starting variance
  (var(t) - var(0)), which is what ballistic (t^2) and diffusive (t) spreading predict. R0c uses
  ticks 8 to 48 (the blob stays under L/2 wide).
* R2c mobility is the mean squared displacement at tick 4,000 (seed means).
