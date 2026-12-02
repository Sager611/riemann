# pair/ — shared instances for regime R5 (five contacts, r ∈ (3/8, 0.384]); see ../PAIR.md
- `worst_<rule>_<r>_p<part>.json` (crux): the adversary's best configuration against a rule (contacts, weights, frame witness
  a+ (a− = a+ − n), the pair x, y in one part). value_max_xy > 1 means the rule fails there (a unit pair exists in that part).
- Rules: `pow-1.5` = P7 power cells with weights −1.5 λ_i; `cap<C>` = cap {⟨x, n⟩ ≤ C + ⟨p_1, n⟩} + four contact cylinders,
  n ⊥ aff(p_1..p_4) (p_5 = lightest contact); `mcap<C>` = the same with p_4, p_5 merged into their midpoint.
- cex4: drop configurations you believe are hard as JSON with at least {r, contacts}; crux runs all rules on them.
