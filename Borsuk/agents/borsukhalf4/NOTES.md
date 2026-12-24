# Working notes · three contacts at r = 1/3, colouring a half circle

Units scaled by √3. Proofs are in [REDUCTION.md](REDUCTION.md) (finite sets) and [CLOSED.md](CLOSED.md) (all compact sets). This file records corrections, numbers and dead ends. Everything in §2–3 is **numerical**.

## 1. Corrections to the starting idea
| Item | Verdict |
|---|---|
| Two reserve parts can take a closed half circle | right for non-contacts |
| "Points close to pₗ get colour l instead" | necessary, but it cannot simply be added to a rule at fixed (i, k, s). In the model with cells (cluster near pₗ) × (arc Aₙ), conflict iff both differ, no recolouring cell by cell leads from "own colours" to "one colour per arc" with five colours. The transition must use X near its contacts: CLOSED.md, cases 1–3 |
| If one phase admits a closed list colouring, X splits | right (compactness) |
| The six simple rules fail only with a unit pair Tᵢ ∩ A₁ – Tₖ ∩ A₂ | right. But one simple rule can fail at **every** phase: testsets.json, loop48a and loop48b (96 points, δ up to 0.26). So points of Tᵢ ∩ A₁ must be allowed to move to the reserve colour 4 |
| δ = 0: λ_y − λ_x ≥ log(4cos²φ) | right. The claimed bound on the length of climbing chains was not proved and is not used |
| "What is left": interior points blocking three colours | does not occur: interior points of A₁ simply take i |

For δ = 0 one simple rule already works at some phase: P·e(η) ≤ κ makes P the support function data of a convex curve, which cannot turn the same way all round.

## 2. Least violation against the number of phases (normalised pairing, unit pair = 0)
Paths w–x–y for one pair (i, k) at N equally spaced phases, 100 to 200 starts each:

| N | 4 | 5 | 6 | 8 |
|---|---|---|---|---|
| parameters bounded (near-contact points excluded) | feasible | 2.4e-3 | 1.0e-2 | 1.4e-2 |
| near-contact points allowed | feasible | 5.7e-4 | 1.3e-3 | 8.1e-3 |

Paths at phases 0°, 15°, …, 180° exist (violation 2e-11), so no argument inside a half turn of phases can work without the choice of the base point of least R.
Simple rule without shift, one pair (i, k): N = 6, 8, 12 pairs around the circle leave 4.4e-3, 2.4e-3, 9.5e-4; N = 48 is feasible (2e-15).

## 3. Routes that did not work
- One extremal point (least R, largest |P|, …) together with one or two paths: always feasible.
- Relaxations that drop the scale S or the clause on α in Lemma 8 (A): the backward recursion survives to 170°. With the clause it dies between 120° and 140°.
- Near the contacts, a cut by one level of a convex function (support function of a cluster): fails when points near the edges Tᵢ far from the contacts take part. Replaced by the rotation through scales in CLOSED.md, case 2.
- For the no-coexistence lemma points with a large third coordinate had to be removed first; they take colour j during a step.
