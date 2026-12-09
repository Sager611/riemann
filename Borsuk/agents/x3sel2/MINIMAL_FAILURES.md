# Minimal failed extensions

No new adaptive failure. The first test, Crown(4,3,3), exhausts all independent sector/order/half masks; all 72 reserve-compatible triples are pure repairs. `crown.py:sample` gives exact coordinates in the Gram-1/3 frame, divided by 10⁸; contacts alone form the frozen exterior. All five actual colours survive at every patch point.

Negative control only: forcing all three poles into reserves fails on their triangle (indices 0–2). Its reserve-colouring obstruction needs all three poles; no actual deletions or loan conflicts. Free the pole placements: the checker verifies `(4,3,2,0,4,3,2,3,1,4)` in file order, with no exterior changes or loans. `--mutate` forces the removed restriction and fails at the repair test. No new fixed-pair failure or unrestricted obstruction claimed.

Cross-read `q9swap2/MINIMAL_FAILURES.md` and `q10deep3/MINIMAL_FAILURES.md`: their frozen-list, batch and trimming barriers are not tests of Open3.

## Wave 8 — every first pair fails unsigned span, not selector

[RR2 §1](REVIEW_REQUEST2.md#1-exact-lower-obstruction-to-the-unsigned-bound-not-the-selector) gives exact coordinates. In `intermediate.py:lower(3)`, normalized radius squared is 32001745004947/99877837614063, with three contacts frozen. No actual colour deletions. Each first fan reserves one vertex of each label from its three equilateral phases; its neighbours in an adjoining last owner include two phase rays exactly 120° apart. Thus both reserve forbidden spans are at least 120° for every first pair and last owner. Every single patch deletion restores a strict-span option with some owner last (diameter and lists recomputed). The 4–6 lifts are not asserted minimal; on the six-vertex middle owner both spans are strictly larger than 120° for all first pairs.

**Allowed repair:** Match equal phase across owners (three-phase masks, no loans). Example for `lower(3)` in patch file order: `(3,0,4,3,2,4,3,1,4)`. The right reserve order aligns the two shifted forbiddens, so there is a legal third gap despite the span sum. All lower-band tests covered all angular masks with both orders. No adaptive failure.

**Upper control, not a minimal barrier:** `intermediate.py:upper(4–6)` gives exact fibre points and a frozen exterior unit witness at squared radius `(5771/10000)^2`; all lists full. For four third-owner vertices there are 710 reserve-compatible masks, 530 actual extensions including 378 with active loans. A pure repair in patch order is `(4,3,0,0,1,1,3,4,3)`; a live-loan repair is `(1,3,0,0,4,4,3,1,2)`. The other two sizes also repair with or without loans. The failing masks are not failures of the adaptive rule.
