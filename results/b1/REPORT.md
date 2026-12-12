# B1 report: Datatoms as bound states of digitons (square world)

Pre-registration: results/B1_PREREGISTRATION.md (55b2e0a). Records: B1.json.

## Verdict as pre-registered: PASS

Full Datatoms condense out of a thin gas of loose digitons, held together by energy alone.

| Arm (strong binding) | Share of digitons in full atoms at 600k ticks (4 seeds) | Field T at end |
| --- | --- | --- |
| flat (any two neighbours bind, S = 6) | 0.84, 0.85, 0.80, 0.81 | 0.92-0.97 |
| comp (only complementary neighbours bind) | 0.57, 0.51, 0.44, 0.51 | 0.76-0.80 |
| none (control) | 0.00 in every seed | 0.56-0.58 |

Random scattering would give about 0.00002. Both binding arms clear the bar (mean >= 0.25 and >= 0.20
above the control in every seed). Reversibility held: 9 of 9 exact rewinds over 50,000 ticks, energy
and digiton counts constant. Condensing atoms heated the world (field density 0.10 to about 0.26 in
flat), which is the binding energy released as heat.

## Stability of ready-made atoms (secondary)

| Arm | n0 = 0.1 (T about 1.0-1.2) | n0 = 0.25 (T about 1.3-1.6) | n0 = 0.4 (T about 1.7-2.8) |
| --- | --- | --- | --- |
| flat | 0.98, 0.99, 0.99 | 0.82, 0.83, 0.80 | 0.69, 0.67, 0.70 |
| comp | 0.31, 0.36, 0.38 | 0.17, 0.19, 0.17 | 0.05, 0.06, 0.04 |
| none | 0.00-0.003 | 0.00-0.002 | 0.00-0.005 |

The expectation that flat atoms keep >= 0.9 at n0 <= 0.25 held at 0.1 but not at 0.25 (0.80-0.83).
Atoms melt gradually as the world warms, as nuclei would if S were small; S is capped at 6 by the
12-quanta payment limit, only 1.5x an ionic face bond.

## Exploratory: which atoms formed

* **Complement binding makes only noble gases.** Every one of the 209 atoms that condensed in the comp
  arm is one of the two checkerboards: 144 covalent (01/10/01/10) and 65 ionic (00/11/00/11), against
  about 10 expected from composition. They are the only fully bound rings under that rule, and they
  are the closed shells that bond to nothing. A comp world condenses into an inert noble gas, so it
  has no chemistry.
* **Flat binding keeps the whole table.** All 35 elements appear (339 atoms over 4 seeds). Uniform
  charged atoms are enriched: four 00s 8 vs 1.2 expected, four 11s 4 vs 1.5, three 11s plus one 10
  12 vs 5.6. Mixed ones are depleted: {01, 01, 10, 11} 10 vs 16.9, {00, 01, 10, 10} 6 vs 14.5. Flat
  atoms carry less internal complement binding than random arrangements of the same digitons (mean
  1.07-1.40 vs 1.47-1.62), probably because internally bonded digitons lose their outward faces
  (valence) and so lose chemistry. Element abundances are now an outcome of the physics.
* Flat binding lets two full atoms trade facing digitons at no strong-binding cost, so elements
  transmute easily while atoms persist. Real nuclei resist this through charge repulsion, which this
  world lacks.

## Reading

Bound-state Datatoms work. Flat binding is the version with chemistry: atoms form, survive at moderate
heat, and settle on a non-random mix of elements. Complement binding is a clean physics result in its
own right, since it yields exactly the noble gases and nothing else, but it is a dead end for life.
Recommended default: flat. Open: S is limited by the one-block payment cap, and transmutation by
exchange is too easy without a repulsion between like charges.
