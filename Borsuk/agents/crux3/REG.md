# REG — set-dependent rules at the regular four-contact configuration crux4 (r = 1/3)   (agent crux3; 2026-12-03 05:28 UTC)
Review 0413 asks for a rule whose choice depends on the set K, with a uniform margin, at crux4: contacts q_i = ⅓(±1,±1,±1,0) (even
signs), R² = 1/3, outer body Ω = B̄(0,R) ∩ ⋂ B̄(q_i,1). Margin η on X: every part has diameter ≤ 1 − η.

## 1. Ceiling ladder at crux4 (certified unless marked)
| rule class | best possible margin | evidence |
|---|---|---|
| T_d-equivariant relaxed covers | none (a part of diameter ≥ 1.009) | C1, symcert_check |
| colourings of fixed classes (SQ, SQ′) | none | K6, k6check |
| fixed rules (one map Ω → {1..5}) | < 3.001 % | band 0.97 (2,200 points), cert4_check; also on the circumsphere alone |
| any rule, set by set | ≤ 9.94 % | 886 exact points, far graph at 9006/10⁴ not 5-colourable (um_crux4_0900) |
Fixed-rule obstructions are FAMILIES of two-point admissible sets {q₁..q₄, x, y} (band graph); a set-dependent rule needs no
consistency between different sets, so only the last row binds it.

## 2. Candidate: CF0₄ (central simplex fan at the circumcentre, rotation chosen for the set)
Value on X: t_CF(X) = min over rotations of the max same-cell distance (20,000 Haar rotations + Nelder–Mead; evalrule.py); margin
1 − t_CF(X). Tests on exact adversaries (NUMERICAL):
| set (exact) | n | certified T* (no colouring better) | t_CF | P_good(0.95) | E(0.97) | E(0.99) |
|---|---|---|---|---|---|---|
| um_crux4_0900 (grow-and-lift) | 886 | ≥ 0.9006 | 0.9205 | 0.073 | 1.26 | 0.41 |
| um_crux4_0875 | 168 | ≥ 0.875 | 0.8751 | 0.447 | 0.43 | 0.13 |
| um_crux4_085 | 238 | ≥ 0.85 | 0.8703 | 0.427 | 0.35 | 0.12 |
| open4_crux4_E1exact (UB adversary) | 263 | — | 0.8049 | 0.203 | 0.82 | 0.34 |
| open4_crux4_E0999 | 172 | — | 0.7584 | 0.254 | 0.70 | 0.30 |
| k6_exact (kills fixed classes; contacts included) | 34 | — | 0.7493 | 0.917 | 0.035 | 0.009 |
| 6 E_T-greedy sets (ub4, T = 0.95–0.97) | 208–309 | — | 0.75–0.85 | 0.13–0.21 | 0.89–1.19 | 0.29–0.40 |
For comparison at r = 1/3, near-degenerate configuration: 1,206-point set T* ≥ 0.9094, t_CF 0.9216.
Reading: on every exact adversary CF0₄ keeps a margin ≥ 7.9 % — above both fixed-rule ceilings (3.001 %, 5.001 %) and within 2 % of
the any-rule ceiling (9.94 %); on the certified obstructions the central fan is nearly optimal (t_CF − T* = 0.0001–0.02).
Adversary limits: the obstruction machinery (dcegar + lift) stalls at T* ≈ 0.90–0.91, and a direct fan-lift (fanlift.py) did not raise
t_CF; so sup_X t_CF(X) ≥ 0.9205 is the only bound known — whether CF0₄'s uniform margin exceeds 5 % is OPEN (numerically plausible).

## 3. Proof obligations and what is ruled out
- First-moment union bound UB(T): E_T < 1 for all crux4 sets gives margin 1 − T. It fails at T = 0.97 (E = 1.26 on the 886-point set,
  1.19 on greedy sets) and holds numerically only for T ≳ 0.99 (E ≤ 0.44): UB can certify at most ≈ 1–2 % — BELOW the fixed-rule
  ceiling. Beating fixed rules needs a statement about P_good (the fraction of good rotations: ≥ 0.073 on every set at T = 0.95), not
  about its first-moment proxy E_T.
- UB(1) + compactness (lemmas.md L13, no fixed members): some non-explicit uniform margin follows from E₁ < 1 on all crux4 sets
  (numerically ≤ 0.27: ub38's polar stars; 0.21 ours) — the global capacity inequality (agent cap).
- Finite families of fans (first member that splits X; famblock.py CEGAR at crux4): blocking sets exist up to |F| = 8 (re-check with
  1,000 tries) — no small family works.
- Pole-fan hybrid (ub38): useless here — at crux4 the pole fan's north cell has X-free diameter 1.035 even on Ω ∩ {x4 ≥ −0.2}
  (halfbody.py); pole fans are a top-of-row device (0.997 at r = 0.365).
- Contact-aligned rotation measures and random apex shifts raise E₁ (m4_structure §J): keep the Haar measure and the circumcentre apex.

## 4. Suggested next steps (for whoever proves)
- A lower bound for P_good(T) at T ≈ 0.95 over crux4 sets (second-moment / Bonferroni with the cell-pair structure, or a structural
  covering argument) would give CF0₄ a uniform margin ≈ 5 % — beyond every fixed rule.
- A mixed rule: t4dep's configuration-dependent fixed rule where it has margin, CF0₄ elsewhere (L13 with the fixed rule as F₁) — the
  union-bound obligation then shrinks to the sets that defeat the fixed rule.

Files: evalrule.py, fanlift.py, halfbody.py, famblock.py, famblock2.py, famseed.py, e1cegar.py; certified sets in cert/; adversaries in
ub_exact/ and aws/cf4_*_best_X.npy.
