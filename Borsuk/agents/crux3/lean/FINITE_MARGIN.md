# FiniteMargin.lean — finite uniform-margin form of Open3/Open4/Open5 (agent a research track, 2026-12-02)

PROVED (Lean; Lean v4.35.0-rc2, Mathlib 065356127b; `lake env lean` rc 0, 31 s, ; axioms propext, Classical.choice,
Quot.sound only — FiniteMargin.axioms.txt; no sorry). Definitions E, Splits, IsMinBall, ContactRep, Open3, Open4, Open5 are
textually identical to Borsuk/agents/lean6/Route6.lean (defcmp.py: all IDENTICAL).

- `splits_of_finite_margin`: K compact, η > 0, every finite F ⊆ K has a 5-colouring with monochromatic distances ≤ 1 − η
  ⟹ Splits K (finite (min(η,1)/3)-net, thicken the classes).
- `isMinBall_of_contactRep`: F ⊆ B̄(c, R) and m ≥ 1 contacts of F on S(c, R) with positive weights for c ⟹ B̄(c, R) is a smallest
  ball of F (Σ w_a |p_a − c′|² = R² + |c − c′|²).
- `open3_of_fin`, `open4_of_fin r₄`, `open5_of_fin r₅`: Open3Fin η → Open3, Open4Fin r₄ η → Open4 r₄, Open5Fin r₅ η → Open5 r₅
  for η > 0, where OpenkFin quantifies over FINITE F (Finset E) with diam F ≤ 1, IsMinBall F c R, the same R² bounds, the same
  contact-representation conditions, and asks for a 5-colouring of F with margin η.
Use: with lean6's Settle4.borsuk4_iff_open_final, Borsuk(4) ⟸ Open3Fin η₃ ∧ Open4Fin (369/1000) η₄ ∧ Open5Fin (759/2000) η₅ for
some η's > 0 — finite statements only. The converse (compact ⟹ finite with a uniform η) is the compactness principle of
agents/open3/CRUX_AFTER_X.md §4 (prose; not formalised here). Margin calibration at the regular four-contact point:
m4_structure.md §H (fixed rules: margin < 5.001 % certified).
