# Milestone 2d pre-registration (fixed 2026-12-12, before any M2d run started)

Why: M2c found no rescue by space with a 24-cell neighbourhood (radius 2). Classic rescue needs
slow spread relative to cluster formation. M2d repeats M2c exactly with radius 1 (8 neighbours).

Setup: as M2c (soup runs/m2b/snaps/fresh_mixed_s6_e8000.npz, conservation, J=1024 symmetric,
width 16, 12,000 epochs, 8 seeds per mode), but --radius 1 in both modes (mixed mode then makes up
to 8 partner attempts, matching).
Criterion: persistence (share of measurements with replicators >= 10%) space > mixed, one-sided
Mann-Whitney p < 0.05. Collapses (final replicators < 1%) reported per mode.
If this also fails: record "no rescue by space in this substrate" and proceed to Milestone 3.
