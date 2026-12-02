# Brief low5 — n = 4, Open5 bottom: five contacts with r ∈ [3/10, 3/8]

## Context
Read Borsuk/LEDGER.md, Borsuk/agents/p7cert/STATUS.md, R5_reduction.md and DR_note.md, Borsuk/agents/lean6/Route6.lean (definition of Open5), and Borsuk/agents/crux3/lemmas.md.
- **Open5(0.3795)** (Lean): every compact K ⊂ ℝ⁴ of diameter 1 whose smallest ball B̄(o, √r) has 5 affinely independent contacts with positive weights, no 3- or 4-contact representation, and 3/10 ≤ r < 0.3795, splits into 5 parts.
  - Agent dr5 owns (3/8, 0.3795).
  - **You own 3/10 ≤ r ≤ 3/8.**
- **Known there:**
  - T4h′ (proved): r ∈ (77/208, 3/8] with λ_min ≤ λ*(r), where λ* runs from 0 at 0.3702 to 2/27 at 0.3727.
  - Lemma P (η-reduction).
  - Contact cells fail below 0.3807 (exact falsifier).
  - No contact-cell rule works when a contact weight can vanish (r ≤ 3/8).
  - powd:β and the merged-pair cap fail at r = 0.372/0.374 with p7cert's present cover.
  - Central simplex cones work for r < 3/10 (Lean, BorsukCone.low_regime).
  - cex4 barriers (Borsuk/agents/cex4/barriers.md): the diameter graph is K₄-free for r < 3/8; B4 gives χ_f ≤ 5 for r ≤ 0.32978.
- **Compactness principle** (agents/open3/CRUX_AFTER_X.md §4): Open5 ⟺ there is T < 1 such that every finite set in the regime has a 5-colouring whose monochromatic pairs are all ≤ T apart.

## Goal
A structural reduction of five-contact sets with r ∈ [3/10, 3/8], in the style of Corollary M5: proved lemmas that split all but an explicit residual family, ideally with configuration-dependent rules. For example:
- central cones adapted to the contact simplex near r = 3/10;
- four-contact (T4-type) rules when one weight is small;
- power diagrams with configuration-dependent weights.

Or an exact admissible obstruction for each candidate rule.

## Method
- Falsify first: exact adversaries (diameter-1 sets, not relaxed bodies).
- Prediction and stop trigger before every computation; reviewer verdicts; compact bridge stated.
- AWS via Borsuk/.scratch/aws_run.sh (at most 12 processes).
