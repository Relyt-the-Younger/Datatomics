# Milestone 3 pre-registration (fixed 2026-12-12, before any sweep run started)

Question: how does recognition width shape the self-sustaining (autocatalytic) structure of a
replicator soup? Hypothesis from the original programme: wide recognition (anything binds
anything) merges everything into one large collectively autocatalytic core; narrow recognition
splits the soup into many smaller, separate cores.

Instrument (datatomics/raf.py, tests in tests/test_raf.py). From a frozen soup, 10,000
interactions are replayed with the soup's own pairing rules, pools and budgets (the soup is not
changed). Each half whose content changes is an event: reactant = old tape, product = new tape,
catalyst = the tape whose instructions made most of the writes into that half. Only conversions
count (product species differs from reactant species). Reactants are food (any tape is raw
material), so the Hordijk-Steel RAF conditions reduce to catalytic closure; the maxRAF is found by
the Hordijk-Steel pruning loop over reactions (product, catalyst) seen >= 3 times.
Autocatalytic cores = strongly connected components of the catalyst->product graph inside the
maxRAF that contain a cycle (Jain-Krishna). A core is "big" if it catalyses >= 1% of conversion
events. Overlap = weighted Jaccard of the reaches (core + everything downstream) of big cores.

Species: primary = binding tag (last 2 bytes, the part recognition acts on). Secondary
(robustness) = leader clusters of whole tapes within 20 differing bytes.

Calibration done before this file (frozen soups only, plus 4 pilot runs of 1,000 epochs at widths 2
and 16): at epoch 0 the same soup already shows one giant tag core at width 16 and many small cores
at width 2; in the pilots replicators declined at width 2. Pilot runs are not part of the test.

Design: condition B physics (conservation on, no energy limit, homophilic binding, radius 2,
spatial), restart from the two ignited condition-B soups (B_s1, ignited at width 16; B_s3_w6,
ignited at width 6). Widths 16, 8, 4, 2. Seeds 0-3. 2 x 4 x 4 = 32 runs, 6,000 epochs, network
measured every 1,000 epochs; replicators/parasites classified on 256 tapes at the same times.

Outcomes per run = mean over the measurements at epochs 2,000-6,000 that have >= 200 conversion
events (tag species). Runs with no such measurement are reported as "network extinct" and left out
of the correlations.
  O1 largest core's share of conversion events.  Prediction: rises with width.
  O2 number of big cores.                         Prediction: falls with width.
Test: Spearman correlation of width with O1 (> 0) and O2 (< 0) across runs, one-sided, Holm
correction over the two. Verdict: YES if both pass; PARTIAL if one; NO if neither.
Reported but not tested: the same outcomes with cluster species; self-copy share; overlap; the
epoch-0 (immediate) values; replicator and parasite shares by width; network-extinct counts.
