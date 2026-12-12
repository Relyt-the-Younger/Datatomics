# C2 pre-registration: square Datatoms (Tyler's 2x2 atoms) against the C1 baseline

Status: DRAFT, fixed before any C2 run. Not to be run until the coordinator gives the go.

## Why

C1 (results/c1) gave the baseline. Bonding with particle specificity produced phases, not
molecules. At T = 0.3 almost every atom joined one frozen network (largest cluster about 2,020 of
about 2,050 atoms). At T = 0.6 the soup was a liquid of transient clusters, and at T = 1.2 a gas of
pairs and triples. P1 was significant at 0.3 and 0.6 but trivially small (about 0.1% of atoms vs
0.0% in the null). No cluster kind recurred across seeds (top-20 Jaccard 0.00 at 0.3 and 0.6). The
diagnosis is structural: every particle has a complement and an atom has no bond limit, so every
exposed face of every cluster stays sticky. Nothing is ever finished, so clusters grow until heat
tears them apart. There are no closed shells, and so no noble gases and no molecules.

Tyler's proposal (2026-12-12): arrange a Datatom's four particles as a 2x2 square instead of a
line, e.g.

    [11][01]
    [10][11]

Each particle then touches two partners inside its own atom and exposes two outward faces, giving
8 binding slots per atom. C2 tests whether this geometry, plus one saturation rule that follows
from it, turns C1's phases into discrete, recurring molecules.

## World

* Particles live on a 2L x 2L torus (L = 64, so 128 x 128 particle cells). An atom is a 2x2 block
  of particles (byte pairs 0, 1, 2, 3 at top-left, top-right, bottom-right, bottom-left, i.e.
  clockwise). Atoms may sit at any particle position, so offset ("brick") contacts arise naturally
  when clusters slide by one particle. Same atom count as C1: 2,048 atoms (density 0.5 of atom
  sites), random bytes.
* Element = composition, 35 as in C1. The arrangement around the square makes isomers: an
  element's distinct 4-cycles up to rotation.
* Internal contacts: the four edges of the square (TL-TR, TR-BR, BR-BL, BL-TL). An internal contact
  is an internal bond when the two particles are complementary (XOR == 3), with the same energies
  as C1 (00-11 ionic E_i = 2, 01-10 covalent E_c = 1). An atom's **intrinsic binding energy** is
  the sum over its internal bonds (0 to 8). The checkerboard atoms (00/11 alternating, 01/10
  alternating) have four internal bonds.
* External contacts: two particles of different atoms that share a particle edge. They bond when
  complementary, as in C1.

## Rules (per epoch, random order)

* **Valence (the one new law).** Every particle has valence 2: it can hold at most two bonds,
  internal and external together. A particle with two internal bonds has no free valence, so its
  outward faces are inert. A fully internally bonded atom is a closed shell (a noble gas). An
  external bond forms only if both particles have free valence.
* Breaking: every bond, internal or external, breaks with probability exp(-E/T) per epoch. A broken
  internal bond reforms when checked, provided both particles still have free valence, so a hot
  atom can be briefly "excited" and react.
* Internal rearrangement (decay to another isomer): two adjacent particles inside one atom swap
  places at rate 1e-3 per epoch, only across an unbonded internal contact. Atoms with high intrinsic
  binding energy are therefore long-lived isomers, and weakly bound ones rearrange. Composition and
  charge are unchanged.
* Pair-level events from C1, unchanged: 01<->10 isomerisation on a particle with no bonds; exchange
  of facing particles across an unbonded external contact (both at 1e-3). Bits and charge are
  conserved.
* Motion: clusters step one particle cell in a random direction with probability 1/size (atoms
  counted), only into empty cells. Unbonded atoms rotate a quarter turn with probability 0.5.

## Arms

T in {0.3, 0.6, 1.2}, as in C1.

* **V** (valence on): the rules above.
* **G** (geometry only): square atoms, valence off (unlimited bonds). This separates the effect of
  the square geometry from the effect of saturation.
* **N** (null): square atoms, valence on, but external bonds non-specific. Any two touching
  particles with free valence bond with probability equal to V's share of complementary contacts,
  at the mean V energy. Internal bonds stay specific, so atoms are the same objects in V and N.

3 arms x 3 T x 8 seeds = 72 runs, 20,000 epochs each. C1 records serve as the line-atom baseline.

## Measurements (every 1,000 epochs, as C1, plus)

Cluster size, composition, kind (sorted element multiset plus ionic and covalent bond counts),
bond survival, element abundance in clusters vs soup, the share of atoms with no free valence
(closed shells), the share of free valence that is used, the largest cluster's share of atoms,
isomer counts per element, and isomer lifetimes (epochs between internal swaps).

## Outcomes (final 5 measurements)

* **P1 Structure** (same definition as C1): the share of atoms in clusters of 3 or more whose bonds
  all existed 1,000 epochs earlier. Predicted V > N and V > G at each T (one-sided Mann-Whitney,
  Holm over 6 tests).
* **P2 Periodic table:** the number of kinds that cover 90% of clustered mass (clusters of 2-12
  atoms), and recurrence across seeds (mean pairwise Jaccard of each seed's top-20 kinds).
  Predicted V's recurrence > N's and > C1's specific arm at the same T (Mann-Whitney over the seed
  pairs, Holm over 3 T). A candidate periodic table needs Jaccard >= 0.3 in V and at least twice N.
* **P3 Saturation without freezing:** at T = 0.3, the largest cluster's share of atoms is predicted
  lower in V than in G and C1 (one-sided). We define a "frozen" run as one whose largest cluster
  holds more than 50% of atoms; we report the count per arm.
* Reported, not tested: which elements and isomers are noble (enriched as monomers), whether isomer
  lifetime rises with intrinsic binding energy (Spearman, a check of the mechanism), the bond type
  mix, and a picture of a typical recurrent molecule if any exist.

## Risks named in advance

V may simply dissolve everything: if saturation leaves too few free faces, nothing bonds. G
reproduces C1's freezing. Offset contacts may let any cluster capture anything, making kinds
unrepeatable. Each of these outcomes is informative, and none changes the tests above.
