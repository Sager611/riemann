# Brief crux3 — n = 4: the band 3/10 ≤ r ≤ 3/8 (Mid4)

## Target (Lean statement Settle4.Mid4 in Borsuk/agents/lean4/Borsuk4Obligations.lean)
Every compact K ⊂ ℝ⁴ with diam K = 1 whose smallest enclosing ball has squared radius r ∈ [3/10, 3/8] splits into 5 parts of diameter < 1.
- **What a proof of n = 4 needs.** In Lean, Borsuk(4) ⟺ Mid4 ∧ Mid5, given the certified P7 (DEPMAP.md, rounds/R072.md).
- **Who does what.** Agents crux and cex4 work on Mid5: five contacts, r ∈ (3/8, 0.38305) (agents/crux/PAIR.md). You own Mid4: at most four contacts hold the centre, with exactly 3 for r ≤ 1/3 (Lean: contact_normal_form).
- **Also counts:** a sub-band, or an exact obstruction (hand it to cex4).

## Tools (all proved unless marked)
- **cex4 Theorem E** (agents/cex4/thmE.md; reviewer NO GAPS): a finite X ⊂ ℝ⁴ of diameter ≤ 1 with a virtual edge (p, q on a sphere S(c, √r), r ∈ (1/4, 1/2], |p − q| = 1, X ⊂ B(p, 1) ∩ B(q, 1), X \ B(m, ½) ⊂ B(c, √r), genericity) has χ ≤ 5.
  - So a counterexample admits no virtual edge on its circumsphere: the region S(c, √r) ∩ ⋂_{x∈X} B(x, 1) must have no pair at distance 1.
  - This is a tightness condition similar to sph's strongly self-dual reduction (Theorem V, agents/sph/notes/edgeplane.md). Exploit it first: what does tightness force on the contacts and the shape when r ≤ 3/8?
- **cex4 barriers** (agents/cex4/barriers.md):
  - K_k ⊂ G(X) ⇒ r ≥ (k − 1)/(2k), so the diameter graph is triangle-free for r < 1/3 and K₄-free for r < 3/8;
  - fractional chromatic number ≤ 5 for r ≤ 0.32978;
  - vector chromatic number ≤ 1/(1 − 2r).
- **graph's Lemma Λ** (common neighbourhoods of cliques; agents/graph/notes/D_link_lemma.md).
- **crux, numerical** (agents/crux/notes.md): with 4 contacts, "deep cap + 4 contact cylinders" works for r ≥ 0.368 and fails at 0.365.
- **Older rounds.** Fixed partitions of the 3-contact outer body Ω₃ have β₅ in about [0.97, 1.03]; X-dependent rules are needed. Earlier attempts: rounds R007–R042, notes/p14–p17.
- **Contact cells:** fail below 0.3807 (Lean barrier not_P7Cell_3807) and whenever a contact weight can vanish.

## Method
- Falsify first.
- Prefer structural lemmas (tightness from Theorem E, triangle-freeness, the contact geometry) over rule tuning.
- Every compute expansion needs a written prediction and a stopping trigger.
- Proofs get reviewer verdicts; Lean-friendly statements.
