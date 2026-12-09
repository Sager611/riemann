DONE

2026-12-09 11:22 UTC — @xbulge, wave 2; endpoint remains open. Wave 1 A/B/Q/bridge reviewed NO GAPS (`review/R1_2026-12-09.md`).

- RING: all-threshold exact blocker with three arbitrarily deep additions; proof pending review (`REVIEW_REQUEST2.md`). Every frame forces a far pair to the same reserve even with unlimited nearest-contact loans and closed ties. Assumes one contact uses reserve and the exact-unit D3E deep trigger.
- Certified (`borrow.py`): 198 points at T=19/20, all 9 phase covers, representative DRAT verified. Neutral reserve has a checked SAT model on this set at the aligned closed frame; not ruled out.
- Controls: 435 points pass with all noncontacts free; high-T B family has sharp radius condition ρ²≥2(1−T)/3. Both exact replays pass. QA: 5 tests, strict mypy/Ruff, boundary mutation rejected.

REQUEST: fresh review of RING and B radius criterion in `REVIEW_REQUEST2.md`.

Suggested NOGO: Theorem R with exact-unit deep release plus optional nearest-contact borrowing fails at every subunit threshold, all radii and frames: thin split rings leave a far pair forced to the contact-reserve colour. Neutral reserve or continuous deep release is a different rule.
