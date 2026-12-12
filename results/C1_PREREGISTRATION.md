# C1 pre-registration: chemistry first, execution off (fixed 2026-12-12, before any C1 run)

Why. The census (results/census) found that nothing persists in the U-physics soups unless it is
copied: no stable non-living structure, no memory of binding. Tyler (2026-12-12): we are looking for
life where we should first look for particles and elements. C1 asks the physics question alone.

Particles (Tyler's quark layer). Bits are quarks and are confined: the smallest unit any rule acts
on is a bit pair. Four particles: 00 (charge +2), 11 (charge -2), 01 and 10 (neutral, distinct).
A byte (Datatom) is an atom of four particles, at pair positions 0-3. Its element is its particle
composition: C(7,4) = 35 elements; atoms of equal charge but different composition are
isotope-like variants. Charge q = 2(n00 - n11), as before. Bits and charge are conserved exactly by
every rule.

World. L x L torus (L = 64), each site empty or holding one atom, density 0.5, atoms drawn as
random bytes. Pair position k faces lattice direction k (N, E, S, W), so an atom's particles are
its four faces and its orientation matters.

Rules (each epoch, random order).
* Bonding: two adjacent atoms whose facing particles are complementary may bond: 00-11 is an
  ionic bond (energy E_i = 2), 01-10 a covalent bond (energy E_c = 1). Like faces (00-00, 11-11,
  01-01, 10-10) and mixed neutral-charged faces (00-01 etc.) do not bond. An unbonded complementary
  contact bonds with probability 1 when checked (formation releases its energy to the heat bath).
* Breaking: each bond breaks with probability exp(-E / T) per epoch (heat).
* Motion: each cluster (atoms joined by bonds; a lone atom is a cluster of 1) attempts one step in a
  random direction with probability 1/size; it moves only if every target site is empty or its own.
* Rotation: an atom with no bonds may rotate a quarter turn (cyclic shift of its four particles)
  with probability 0.5 per epoch.
* Pair-level thermal events (no single bit ever changes): isomerisation 01 <-> 10 inside an atom on a
  free face, and particle exchange: two adjacent unbonded atoms swap their facing particles. Each at
  rate 1e-3 per eligible face per epoch. Both conserve bits and charge.
No execution, no light in C1 (light and energy flux come in C2).

Arms. Temperature T in {0.3, 0.6, 1.2}. At each T: specific bonding (rules above) and a matched null
in which any two facing particles bond with probability equal to the specific rule's overall share
of complementary contacts (computed from the initial composition), with energy equal to the specific
rule's mean bond energy, so the null has the same amount of bonding but no particle specificity.
8 seeds per cell: 3 x 2 x 8 = 48 runs, 20,000 epochs each.

Measurements every 1,000 epochs: clusters (size, composition as a sorted list of elements, bond
count); bond survival (share of bonds present now that were present 1,000 epochs earlier).
A cluster's kind = its multiset of elements plus its number of ionic and covalent bonds.

Outcomes (over the final 5 measurements).
  P1 Structure: share of atoms in clusters of 3 or more whose bonds have survived 1,000 epochs.
     Prediction: specific > null at the same T (one-sided Mann-Whitney per T, Holm over the 3 T).
  P2 Periodic table: in specific runs, the number of cluster kinds that make up 90% of clustered
     mass, and recurrence across seeds (mean pairwise Jaccard of each seed's top-20 kinds).
     Reported against the null; a candidate table = few kinds, high cross-seed recurrence, and
     recurrence well above the null at the same T.
  Reported: element abundances in clusters vs in the whole soup (which elements build structure);
  bond-type mix by T.
