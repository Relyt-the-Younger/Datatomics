# Milestone 2b pre-registration (fixed 2026-12-12, before any M2b run started)

Why: Milestone 2 restarted from settled soups and found no parasites; the one parasite episode
seen so far (M1 seed C_s0_J1024) happened right after a fresh ignition. M2b watches from epoch 0.

Setup: fresh uniformly random soups, nothing seeded. 128x128, conservation on, energy J=1024 with
the symmetric gradient, width 16 (bind anything). 16 seeds "space" (partners within 2 cells) and
16 seeds "mixed" (partners from anywhere), 30,000 epochs each, 256 tapes classified every 500 epochs.
Same classifier as M2 (replicator: two-generation self-copy >= 0.5; parasite: not a replicator,
hijacks a resident replicator in >= half of encounters).

Definitions: a run ignites at the first measurement with replicators >= 10% and HOE > 2.
Persistence = share of measurements after ignition with replicators >= 10%.

Criteria:
- Parasites appear: at least 3 ignited runs (either mode) reach parasites >= 5% at some measurement.
- Space rescues: persistence of ignited space runs > ignited mixed runs, one-sided Mann-Whitney p < 0.05
  (needs at least 3 ignited runs in each mode; otherwise "undetermined").
Verdict: yes if both; partial if one; no if neither. If parasites do not appear here either, the
recommendation is to change the physics (e.g. variable tape length) before Milestones 3 and 4.
