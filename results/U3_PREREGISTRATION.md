# U3 pre-registration: charge binding, swap test (fixed 2026-12-12, before any U3 run)

Background. U2 found unseeded ignition under the unified physics (9/32). After ignition,
charge-blind soups (Q0 = 1000) swept to 94-97% replicators; charge-selective soups (Q0 = 32) held
9-39%. A coexistence reading (many lineages under selective binding) was withdrawn before this file
was written: on the saved soups it was an artefact of event-sample size, and lineage diversity on
equal-sized samples was slightly lower under selective rules. What the saved soups do show: the
selective-born soups are strongly negatively charged (mean tape charge about -50; code bytes are
mostly negative and the balancing charge sits in loose bits), blind-born soups are near neutral
(about -5), and under selective rules only about 1 in 8 attempted pairings in a selective-born soup
succeeds. Proposed mechanism: charge throttling. Selective binding lets code-rich soups polarise
and then repel themselves into low activity.

Design (swap). Restart from the U2 soups at epoch 30,000: selective-born q32_s3 and q32_s8,
blind-born q1000_s4 and q1000_s5. Each soup is run under both modes (Q0 = 32 and Q0 = 1000),
4 seeds each: 2 x 2 x 2 x 4 = 32 runs of 10,000 epochs, all other U2 settings unchanged
(rate 0.05, e_hot 64, cool 0.01, act 128, cap 4096, radius 2, spatial). Measurements every 500
epochs (256 tapes); network every 2,000 epochs from 20,000 replayed interactions.

Outcomes per run = mean over measurements at epochs 2,000-10,000.
  O1 replicator share.            H1: higher under blind mode than selective mode.
  O2 |mean tape charge|.          H2: larger under selective mode.
  O3 pairings per epoch.          H3: higher under blind mode.
  O4 rarefied lineage diversity   (inverse Simpson of self-copying species, 200 self-copy events
     drawn 20 times, whole-tape cluster species radius 20). No direction predicted.
Tests: mode effect, 16 vs 16 runs, one-sided Mann-Whitney for O1-O3 with Holm correction over the
three; two-sided Mann-Whitney for O4. Verdict on charge throttling: YES if O1-O3 all pass, PARTIAL if
one or two, NO if none. Reported, not tested: the four origin x mode cells (does a blind-born soup
polarise when switched to selective rules, does a selective-born soup recover under blind rules),
and the U2-style big-core counts for comparison.
