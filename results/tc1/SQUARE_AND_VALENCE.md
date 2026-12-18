# Paper census: triangle valence limit vs square 4-bit digitons (analysis only, 2026-12-18)

Code: datatomics/square_census.py (square case, exhaustive over bound strands, partner sample cap 300).

## (b) Square world: 2x2-bit square digitons, edge contacts across shared sides

| Structure | Rule | Inside (best) | Outside: best pairing with a partner | Inside vs outside |
| --- | --- | --- | --- | --- |
| strand of 2 / 3 | plain edge | -2 / -4 | -4 / -6 (parallel strand) | outside is as strong or stronger |
| 2x2 datatom (16 bits) | plain edge | -8 | -4 (one datatom side) | equal per contact |
| strand of 2 / 3 / 4 | one-partner bit pairing | -2 / -4 / -6 | -2 / -2 / -2 | inside grows, outside stays -2 |
| **2x2 datatom (16 bits)** | **one-partner bit pairing** | **-6** | **-2 per datatom side** | **3x** |

* **Plain edge rules (nothing added): no.** Every contact is the same two-bit event, so a bond inside and a bond
  outside are equal.
* **With one-partner pairing (each bit pairs with at most one opposite bit):** yes, structures come out strong
  inside and weak outside, and the 2x2 datatom gets a clean 3x: it closes on itself (6 pairs) and keeps only its
  four outer corner bits free, so a whole datatom side bonds with 2 pairs. That makes 16-bit datatoms natural
  atoms with weak bonds between them, from one bedrock-flavoured rule.
* **But not templating.** In a strand every interior bit is used by the backbone, so the outside pairing comes
  only from the two end digitons (-2 whatever the length). A partner strand cannot read the sequence along it.

## (a) Triangles plus a 2-full-edge valence limit (on paper)

A strand's interior triangles use both of their bonds on the backbone, so their third (exposed) edge adds
nothing; only the ends can pair. Same outcome as the square case: strong inside, weak outside, but the face that
should carry the sequence is dead. It costs one added rule (the valence cap) on top of lean, and getting a
partial face bond back (for example "a third bond counts half") would be a second, tuned number: a designed 2x,
not an emergent one.

## Verdict

Saturation is what makes inside strong and outside weak, in both geometries. But saturation works by using up
the bits that a template would need to expose, so the same mechanism that separates the two energy scales also
erases sequence reading. Fewest added rules: square digitons + one-partner bit pairing (1 rule, bedrock-flavoured),
which gives 3x-bound 16-bit datatoms (good for chemistry), not copying. Template copying needs a structure whose
backbone uses some bits and whose face exposes others, e.g. a digiton with more bits than bonds.

## Follow-up: can 2x2 datatoms chain into a readable strand? (2026-12-18, analysis only)

Under one-partner bit pairing, all 1,536 fully bound datatoms (6 internal pairs) keep exactly their 4 outer corner
bits free, and all 16 corner patterns occur (96 internal variants each). Datatoms joined side by side meet
corner-to-corner (the two middle bits on each side are already used inside).

* **Chains with 2 corners facing out exist.** A join pairs one corner pair if only one of the two facing corner
  pairs is opposite. Homochain test (3 datatoms in a row): 8 of the 16 corner patterns (768 datatoms) join with
  exactly one pair per join and keep the other side's two corners free, e.g. top corners opposite (0,1) with
  bottom corners equal (0,0) or (1,1); 4 patterns join with two pairs per join (all corners used, nothing faces
  out); 4 don't join (0 pairs). These 8 are the backbone monomers. In a mixed chain the rule is: top corners
  opposite across each join, bottom corners equal across each join, so the face reads about 1 bit per datatom.
* **But the backbone join is the weaker one.** A backbone join is 1 corner pair; a partner datatom on the free
  face pairs both free corners, 2 pairs. Pairing comes out 2x stronger than the backbone: the wrong way round.
* **What's missing:** the fully bound datatom has only one class of free bits (its corners), and each corner sits
  on two sides, so the same bits have to do both jobs. A backbone stronger than pairing needs a second class of
  free bits used only for joining, e.g. free middle bits on the left and right sides (a datatom that is less bound
  inside, -4 instead of -6, and so only a thermal minority), or a geometry where joins and faces use different
  bits.
