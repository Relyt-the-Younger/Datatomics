# U4 pre-registration: rescue by space, retried in the unified physics (fixed 2026-12-12, before any U4 run)

Background. Milestone 2 (old substrate) found parasites but no rescue by space, with or without
turnover; the lesson recorded was that hosts need a way to out-earn parasites. In U2 physics a run
is paid by the bits it flips using charged loose matter, and the pair shares what it earns.
U2 seed q1000_s14 (charge-blind binding) ignited to 46% replicators with 45% parasites at epoch
10,000 (hijack classifier, checked after U2 on the saved snapshot) and by epoch 20,000 had lost
both, ending in a short-fragment takeover. That snapshot is the parasite-laden start for U4, the
analogue of the M2c restart.

Design. Restart from runs/u2/snaps/q1000_s14_e10000.npz, U2 settings otherwise (rate 0.05,
e_hot 64, cool 0.01, act 128, cap 4096, radius 2). Two families:
  A: charge-blind binding (Q0 = 1000), the mode the soup arose in.
  B: charge-selective binding (Q0 = 32).
In each family 8 spatial and 8 well-mixed runs (partners drawn from anywhere), seeds 0-7,
10,000 epochs; 256 tapes classified as replicator / parasite / other every 500 epochs.

Outcomes. Persistence = share of measurements with replicators >= 10%. Collapse = final
replicators < 1%.
  Primary, per family: persistence space > well-mixed, one-sided Mann-Whitney; Holm over the two
  families. Rescue = YES if at least one family passes at the corrected 0.05 level.
  Secondary (reported): persistence selective > blind, pooled over modes, one-sided; collapses and
  peak parasite share per cell.
