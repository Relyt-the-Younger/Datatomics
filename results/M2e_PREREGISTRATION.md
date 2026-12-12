# Milestone 2e pre-registration (fixed 2026-12-12, before any M2e run started)

Why: M2c/M2d found no rescue by space. Diagnosis: tapes never decay, so a parasite spreads by
overwriting neighbours exactly as its host does. M2e adds turnover from one source only:
thermal noise, i.e. the existing conserved bit flips (each flip swaps a bit with the local
free pool) at a higher rate. No separate death rule. Temperature = flip rate per bit per epoch.

Levels: 2.5e-4, 5e-4, 1e-3 (baseline in M2c was 1.2e-4). Chosen from 1,500-epoch calibration runs
(single spatial seed) in which 2e-3 sterilised the soup within 500 epochs and 5e-3 within 100.

Setup: as M2c (restart from runs/m2b/snaps/fresh_mixed_s6_e8000.npz; conservation, J=1024
symmetric gradient, width 16, radius 2), 8 seeds space + 8 seeds mixed per level, 12,000 epochs,
256 tapes classified every 500 epochs.

Criterion, per level: persistence (share of measurements with replicators >= 10%) space > mixed,
one-sided Mann-Whitney p < 0.05. Collapses (final replicators < 1%) reported per mode.
Verdict: rescue = YES if at least one level passes; the level(s) that pass are reported.
With 3 levels tested, a single pass at p between 0.0167 and 0.05 is flagged as weak
(would not survive a Bonferroni correction).
