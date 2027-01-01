# Blocked: resource gate

**Not certified in this run.** Non-cache RAM stayed above 80%; no replay ran. The predicted ~.106 squared-score gap and ~.8768967 maximum remain unchecked. The result in `../arcrule/RESULT.md` is for another body and does not verify either number.

**Checker:** `check.py` reads `../arcunit/witness.json` exactly, encloses the 24 midpoint-normalized pairs, checks their windows and clearances, then compares every nearest owner and every within-owner distance before and after normalization, including the three fixed contacts.

**Error accounting (implemented, not replayed):** Rational Machin bounds enclose π. After quadrant reduction, exact Taylor sums at the interval midpoint have error ≤ 1/32! plus the argument radius. Integer bounds round outward on a 10⁻³⁰ grid, including square roots and normalization division. The owner-score differences cancel the equal contact norms; their lower bounds and the distance upper bounds are tested on the normalized coordinates directly. Bearing clearances include 400δ degrees per endpoint for displacement <δ=10⁻¹².

Replay from repository root after the resource gate passes:
- `python3 -B -O Borsuk/agents/helpers/arcunit/check.py`
- `python3 -B -O Borsuk/agents/helpers/arcunitqa/check.py`
- `python3 -B -O Borsuk/agents/helpers/arctable/check.py --check`
- `python3 -B -O Borsuk/agents/helpers/arcrcheck/check.py`
