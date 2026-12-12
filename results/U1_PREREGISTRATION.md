# U1 pre-registration: unified physics, first test (fixed 2026-12-12, before any U1 run)

Physics (datatomics/unified.py, tests/test_unified.py). Byte charge q = zeros - ones (-8..+8);
byte energy = |q|. Binding by charge: partner accepted with p = clip(1/2 - Qi*Qj/(2*Q0^2), 0, 1)
(opposite tape charges attract, like repel). Bits conserved, so total charge (tapes + pools) is
conserved exactly. No energy tokens: each step costs 1 unit of work from the pair's stores; writes
that move a byte towards neutral release k units per unit of |q|, writes away from neutral cost
the same or fail. Energy enters only as a flux of polarisation (a byte set to 0x00 or 0xFF, bits
paid from the local pool), symmetric gradient, peak rate per byte per epoch = rate. Thermal
activation: each pair may borrow `act` units, repaid from earnings; unrepaid loans are lost to the
bath (tallied; the energy ledger test closes with it). Thermal noise as before (1.2e-4 per bit).

Calibration before this file (not results): with no activation loan nothing can ever run (stores
start empty); with low flux or low k the soup burns down to neutral and planted M1 replicators
starve. Chosen regime, where planted M1 replicators spread to ~20% in 3,000 epochs:
rate = 1e-2, k = 256, act = 128, cap = 4096. Two unseeded 5,000-epoch pilots (Q0 32 and 1000)
showed no ignition and are not part of the test.

Design: fresh random soups, 128x128, radius 2, spatial, 30,000 epochs, seeds 0-15 per arm.
  Arm C: Q0 = 32 (charge-selective binding; random tapes have charge sd ~23).
  Arm B: Q0 = 1000 (charge-blind control: every pair binds with p ~ 1/2).
  Null: execution off, seeds 0-3 (Q0 = 32).
Replicators (two-generation assay v2, score >= 0.5) on 256 tapes every 500 epochs; network (M3
detector, whole-tape cluster species, radius 20) every 5,000 epochs.

Outcomes.
  P1 Ignition = any measurement with replicators >= 10% and HOE > 2. Unified physics "ignites
     unseeded" if at least one run in arms C or B ignites and no null run does.
  P2 Ignition counts C vs B, two-sided Fisher exact test (16 vs 16; underpowered, reported).
  P3 If at least 3 runs ignite: in each, the last network measurement after ignition: self-copy
     share, number of big cores (>= 1% of conversions), largest core share. Descriptive, compared
     with M3's lineage and tangle states.
