# TC1 report: template copying, existence test (designed template, lean rule)

Pre-registration: results/TC1_PREREGISTRATION.md. Records: TC1.json. Code: datatomics/run_tc1.py. 4 seeds.

## Verdicts as pre-registered

* **T1, templating: FAIL on the data rule, though the signal is strong.** The pre-registered pool only kept
  censuses where the template was >= 90% unchanged, and that left 12 observations (bar 20). In those 12, every
  occupant was a full complement (aligned 100% vs 24% against shifted positions). My "intact" test counted a
  template digiton as broken whenever it turned or flipped in place, which happened often, so the filter threw
  away most of the data. That was a flaw in my definition.
* **T2, release: NO.** No linked copy strand (3+ consecutive complements joined by pieces beside them) formed
  in any seed during the cold phase, so there was nothing to release. The hot phase also wrecked the template
  itself (0-19% of its digitons unchanged afterwards).

## Exploratory

* Pooling all censuses of the second half of the cold phase regardless of template integrity (489 site
  observations, many of them the same occupant seen repeatedly): 86% of occupants were full complements of the
  template bits at their own position, against 22% for the same occupants checked against shifted positions.
  The template's exposed bits clearly pick their partners, so step one of copying (complementary pieces lining
  up) happens.
* Step two (the pieces linking into a strand of their own) did not happen at density 0.03 in 100k ticks, and
  the pieces on the template were 2-5 in a row at best.
* Release looks blocked by the physics as well as by time: copy-to-template bonds and copy-to-copy bonds are the
  same kind of edge contact, so heat has no reason to break one before the other.

## Reading

Templated *recognition* exists in the lean rule: the template's bit sequence selects complementary partners.
Templated *copying* does not yet: no strand forms and nothing peels off. That would need the pieces to link
along the template (more matter or longer runs), and a reason for template-copy bonds to be weaker than copy
bonds (in DNA, base pairing is much weaker than the backbone).
