# Strand census: can backbone vs pairing asymmetry emerge from digiton makeup? (analysis only)

Code: datatomics/strand_census.py. Records: strand_census.json. For strands of 3-5 triangles along a row and a
column, every digiton assignment was scored; for the strongest-bound templates (sample of 48) the best
partner strand of the same shape (sample of 256 strongest-bound) was placed on the adjacent face.
Backbone = a strand's own energy; pairing = duplex energy minus both strands' own energies (negative = binds).

| Rule | Backbone per internal bond | Pairing (best duplex, n = 4-5) | Strong inside, weak outside? |
| --- | --- | --- | --- |
| edge | -2 | -4 (= -2 per facing edge) | No: a backbone bond and a pairing bond are the same edge contact, equal strength |
| lean | -2 | **+7 to +9 (repulsive)** | No: the seam between two strands fills six-way points, which turns on the core and rim switch and frustrates the duplex |
| pair (U = sum abs q) | **+1.25 to +1.5 (a bare strand costs energy)** | -2 | No: strands are not stable on their own (odd vertices along the edges) |
| pair + core 3 | +1.25 to +1.5 | -11 | Reversed: pairing much stronger than backbone, because the seam is all six-way cores |

Single digitons on a template (TC1) do bind complementarily, but whole strands either pair as strongly as their
backbone (edge), repel (lean), or pair more strongly than their backbone (pair+core). No rule gives ~2x.

## What is missing

Nothing in the bit rules tells a backbone contact from a pairing contact: every contact is the same two-bit
event, and the only extra scale (the six-way core) sits exactly on the pairing seam, so it helps the wrong side.
A second energy scale has to come from the digitons themselves. Two bedrock-flavoured candidates: (1) a
per-digiton valence (each digiton can fully bond on at most two edges, so interior strand digitons are
saturated and their exposed face bonds weakly); (2) a whole-digiton charge interaction (Q_A x Q_B, already
derived in the dossier as the group form of the bit rule), which would make alternating +3/-3 backbones much
stronger than face contacts between mixed digitons. Both are rules to test, not results.
