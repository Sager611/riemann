# Brief geo5 — n = 4, Open5: geometric realisability of minimal inconsistent list-colour constraint sets

## Context
Read Borsuk/agents/t4dep/o5/SEP.md and STATUS.md (rule SEP-1c, Lemma R, S0–S4); agents/crit5/NOTE.md (Theorems NR, K); agents/open5/NOTE.md and KKM.md; agents/open5b/STATUS.md; agents/low5/exact/README.md; Borsuk/LEDGER.md.
- **Open5** (Lean): five contacts, 3/10 ≤ r < 3/8. On paper the open residual is 0.3042 < r < r_B ≈ 0.3745.
- **Dead or parked rules:** power diagrams (PowK), canonical and aligned fans (EQ, EQ+, AL-R5, ATLAS2), reducible-configuration lemmas (NR, K).
- **SEP-1c** (separator = the contacts, clustered; anchored colours; list extension of G_T − contacts):
  - colours all 95 exact blockers and the Petersen set numerically;
  - Lemma SEP is open;
  - the contacts force only vertex-level restrictions.

## Goal (review 2026-12-04_0013, START 3)
Translate a failure of list extension (SEP-1c at T = 0.99, or plain 5-colourability with margin) into a MINIMAL inconsistent set of colour constraints: a list-critical subgraph together with its lists. Then test whether its required distances (≥ T on edges, ≤ 1 everywhere, contacts on the sphere, the admissible ball and contact conditions) admit a rank-4 positive-semidefinite Gram matrix.
- Start from the structures the Petersen and aligned-fan blockers suggest (R086, R092).
- If the minimal inconsistent systems up to some size are provably NOT realisable, give an exact certificate (SDP/SOS or exact infeasibility); that is a lemma toward Open5.
- If one is realisable, it is an admissible set defeating the rule: certify it exactly.

## Method
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes; label what fails (rule, relaxation, candidate, family).
- Get fresh reviewer verdicts; use exact or interval certificates.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes; the box is being booted now and may need ~10 min).
- Window: until 2026-12-06 10:00 UTC.
