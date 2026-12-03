
s = open('KKM.md').read()
s = s.replace("Consequently: **the rule of frame V fails on K at level T (every b and closed cells) iff it fails on some 10-point subset {x_s, y_s} ⊆ K.**",
              "Consequently: **the rule of frame V fails on K at level T (every b and closed cells) iff it fails on some subset {x_s, y_s : s = 0..4} ⊆ K of at most 10 points.**")
s = s.replace("for K′ = {x_s, y_s} we have", "for K′ = {x_s, y_s : s} (at most 10 points; they need not be distinct) we have")
s = s.replace("10-point blocking set (one far pair per cell at a common b*) exists.", "blocking set of at most 10 points (one far pair per cell at a common b*) exists.")
s += '''
## Review
- 2026-12-03 ≈01:40 UTC, fresh pi reviewer (KKM (i)–(iv), Consequence, PowK, verifier; reran kkm_verify.py -O: 12 VERIFIED; independent
  check of T2 = 1 and contacts/R matching low5's files): (A) OK, (B) OK, (C) OK; one wording GAP: "10-point subset" must read "at most 10
  points" (example: simplex vertices + centre, 6 points) — fixed above. No gap in KKM or PowK.
'''
open('KKM.md', 'w').write(s)
