# Milestone 2c pre-registration (fixed 2026-12-12, before any M2c run started)

Why: M2b showed parasites appear (3-4 ignited runs reached >= 5%; mixed seed 6 crashed from 96%
replicators to extinction), but too few spatial runs ignited (2) to test rescue by space.
M2c tests rescue directly, from a soup that already carries parasites.

Setup: restart from runs/m2b/snaps/fresh_mixed_s6_e8000.npz (32% replicators, 67% parasites).
Same physics as M2b (conservation, J=1024 symmetric gradient, width 16). 8 seeds "space" and
8 seeds "mixed", 12,000 epochs each, 256 tapes classified every 500 epochs.

Criterion: persistence = share of measurements with replicators >= 10%. Space rescues if
persistence in space > mixed, one-sided Mann-Whitney p < 0.05. Also reported: number of runs in
each mode where replicators end below 1% (collapse).
