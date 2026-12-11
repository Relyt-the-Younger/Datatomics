# Milestone 2 pre-registration (fixed 2026-12-11, before any M2 result was seen)

Question: do parasites appear, and does space rescue the replicators?

Setup: restart from ignited soups. Main family "full": soup D_s3_J1024_comp at epoch 30000
(full physics: conservation, energy J=1024 with a symmetric gradient, complementary binding w=6).
Second family "matter": soup B_s1 final (conservation only, w=16). Each run is either "space"
(partners within 2 cells) or "mixed" (partners drawn from anywhere). Full: 8 seeds x 10,000
epochs per mode. Matter: 4 seeds x 6,000 epochs per mode. Measured every 500 epochs on 256 tapes.

Classifier: replicator = two-generation self-copy score >= 0.5. Parasite = not a replicator,
but gets itself written over a resident replicator (>= half the differing bytes) in >= half
of encounters.

Criteria:
- Parasites appear: parasite fraction >= 5% at some measurement in at least 4 of the 24 runs.
- Space rescues: final replicator fraction (mean of last 3 measurements) is higher in space
  than mixed, one-sided Mann-Whitney p < 0.05, in the full family.
Verdict: yes if both hold; partial if exactly one holds; no (kill) if neither holds.
