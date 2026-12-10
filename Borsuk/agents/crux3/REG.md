# REG — set-dependent rules at the regular four-contact configuration crux4 (r = 1/3)   (agent a research track; 2026-12-03 05:28 UTC)
Review 0413 asks for a rule whose choice depends on the set K, with a uniform margin, at crux4: contacts q_i = ⅓(±1,±1,±1,0) (even
signs), R² = 1/3, outer body Ω = B̄(0,R) ∩ ⋂ B̄(q_i,1). Margin η on X: every part has diameter ≤ 1 − η.

## 1. Ceiling ladder at crux4 (certified unless marked)
| rule class | best possible margin | evidence |
|---|---|---|
| T_d-equivariant relaxed covers of the whole body Ω (ambient, not set by set) | none (a part of diameter ≥ 1.009) | C1, symcert_check |
| colourings of fixed classes (SQ, SQ′) | none | K6, k6check |
| fixed rules (one map Ω → {1..5}) | < 5.001 % (B95, 1,200 points) and < 3.001 % (band 0.97, 2,200 points) | cert4_check; also on the circumsphere alone |
| any rule, set by set | ≤ 9.94 % | 886 exact points, far graph at 9006/10⁴ not 5-colourable (um_crux4_0900) |
A band edge (x, y) gives the admissible set {q₁..q₄, x, y}; the whole band set need not be admissible. Non-colourability of the band
graph forbids ONE map from working on all these six-point sets; a set-dependent rule colours each set separately, so the band
obstructions do not constrain it — among the rows above only the last binds it. (Doing better than the fixed-rule ceiling on tested
sets is not a uniform statement.)

## 2. Candidate: CF0₄ (central simplex fan at the circumcentre, rotation chosen for the set)
Value on X: t_CF(X) = min over rotations of the max same-cell distance; we report t̂(X) = the best rotation FOUND (20,000 Haar
rotations + Nelder–Mead; evalrule.py, float cell tests), so t_CF(X) ≤ t̂(X) and CF0₄ attains margin ≥ 1 − t̂(X) on X (up to the float
verification of that rotation's closed cells). Tests on exact adversaries (NUMERICAL):
| set (exact) | n | certified lower bound L ≤ T* (no colouring better) | t̂ | P_good(0.95) est. | E(0.97) est. | E(0.99) est. |
|---|---|---|---|---|---|---|
| um_crux4_0900 (grow-and-lift) | 886 | ≥ 0.9006 | 0.9205 | 0.073 | 1.26 | 0.41 |
| um_crux4_0875 | 168 | ≥ 0.875 | 0.8751 | 0.447 | 0.43 | 0.13 |
| um_crux4_085 | 238 | ≥ 0.85 | 0.8703 | 0.427 | 0.35 | 0.12 |
| open4_crux4_E1exact (UB adversary) | 263 | — | 0.8049 | 0.203 | 0.82 | 0.34 |
| open4_crux4_E0999 | 172 | — | 0.7584 | 0.254 | 0.70 | 0.30 |
| k6_exact (kills fixed classes; contacts included) | 34 | — | 0.7493 | 0.917 | 0.035 | 0.009 |
| 6 E_T-greedy sets (ub4, T = 0.95–0.97) | 208–309 | — | 0.75–0.85 | 0.13–0.21 | 0.89–1.19 | 0.29–0.40 |
| polar stars at r = 1/3 (ub38 onesided38b; floats; E₁ 0.27) | 1,624 | — | 0.8187 | 0.138 | 0.88 | 0.47 |
For comparison at r = 1/3, near-degenerate configuration: 1,206-point set T* ≥ 0.9094, t_CF 0.9216.
Reading: on every tested set CF0₄ attains margin ≥ 7.95 % (worst: the 886-point set, t̂ = 0.9205) — above the fixed-rule ceilings
(3.001 %, 5.001 %) and 1.99 points below the any-rule ceiling 9.94 % there. On the certified obstructions the gap t_CF − T* is at most
t̂ − L = 0.0199 (886), 0.0001 (168), 0.0203 (238): the central fan is close to the best colouring. Certified: sup_X t_CF(X) ≥ 0.9006
(so CF0₄'s uniform margin is ≤ 9.94 %); the lower side is numerical only.
Adversary limits: the obstruction machinery (dcegar + lift) stalls at T* ≈ 0.90–0.91, and a direct fan-lift (fanlift.py) did not raise
t̂; whether CF0₄'s uniform margin exceeds 5 % is OPEN (numerically plausible).
EXACT split certificates (splitcert.py; cert/splits/): the best rotation's five directions rounded to rationals define a 5-cone
partition; exact Fractions check every same-cone squared distance. Certified margins: um_crux4_085 12.97 %, um_crux4_0875 12.49 %,
open4_crux4_E1exact 19.51 %, open4_crux4_E0999 24.16 %, k6_exact (with contacts) 25.07 %, and the certified 886-point obstruction
um_crux4_0900 7.95 % (largest same-cone distance 0.920534, exact) — so on that set the gap between the best colouring (≥ 0.9006 forced)
and an explicit central fan is at most 0.0199.
Combinatorial adversary (fansat.py; SAT over a pool, CEGAR over rotations; float geometry): with the 2,828 adversarial crux4 points
pooled (the three certified obstructions and six E_T-greedy sets), the SAT instance is UNSAT at t = 0.95 against 300 random fans: every
admissible subset of that pool is split at 0.95 by at least one of those 300 fans (a finite statement about this pool). With 3,000 extra
random near-sphere points (pool 5,828), a subset blocks every SAMPLED fan at t = 0.92 and its best rotation found has t̂ = 0.9205
(the 886-point set plus points); at t = 0.925 and 0.93 every candidate found so far is split by some other fan (t̂ ≤ 0.905 after 10
rounds, 1,274 rotations). Nothing here extends to untested sets.

## 2b. Separation on the fixed-rule obstruction itself
The certified band-0.97 set (2,200 exact points of Ω, cert4_band_097: its band graph [0.97, 1] is not 5-colourable, so NO fixed rule has
margin ≥ 3.001 % on the six-point sets it spans) is not an obstacle for set-dependent fans: with the pool = this point set (+ contacts),
fansat/sepcert find no admissible subset that defeats all of 300 random central fans at t = 0.95 (UNSAT): every admissible subset of
the very point set that kills all fixed rules is split by one of 300 explicit fans with every part of diameter < 0.95 (margin > 5 %).
Exact certificate (sepcert.py: integer geometry, rational fan directions, closed cones; kissat + drat-trim) and independent re-check
(sepcheck.py: Fractions, regenerated CNF, sha256, drat-trim): t = 96/100 CERTIFIED (sha256 9dadcd31…, sepcheck VERIFIED 08:19 UTC); t = 95/100 CERTIFIED (sha256 67b10768…, sepcheck VERIFIED 11:47 UTC). This is a finite statement about one point set
(the pool), not a uniform margin; it shows that the fixed-rule ceiling is not a ceiling for set-dependent rules.

## 3. Proof obligations and what is ruled out
- First-moment union bound UB(T): E_T < 1 for all crux4 sets gives margin 1 − T. The estimated E_{0.97} = 1.26 on the 886-point set
  (1.19 on greedy sets), if verified, rules out this criterion for every T ≤ 0.97, i.e. for margins ≥ 3 % — the level of the fixed-rule
  ceiling (it does not imply P_good = 0; P_good ≥ 1 − E_T). For a uniform 5 % margin it suffices that every admissible set has SOME good
  rotation at 0.95 (estimated good fraction ≥ 0.073 on every tested set); no common lower bound on that fraction is needed.
- UB(1) + compactness (lemmas.md L13 with no fixed members): apply it to the Hausdorff-compact family of all COMPACT crux4 sets (finite
  sets are not closed under limits; their closure is). E₁ < 1 on every compact crux4 set gives one non-explicit uniform margin for all
  of them, finite ones included. Numerically sup E₁ ≈ 0.27 (a research track's polar stars; 0.21 ours) — the global capacity inequality (agent cap).
- Finite families of fans (first member that splits X; famblock.py CEGAR at crux4): the families built (up to |F| = 8) were all
  blockable (re-check with 1,000 tries); this does not exclude other families of that size.
- Pole fans (ub38): at crux4 the pole fan's north cell has ambient diameter 1.035 even on Ω ∩ {x4 ≥ −0.2} (halfbody.py), so the X-free
  half-body argument used at the top (0.997 at r = 0.365) does not apply here; this does not by itself rule out a pole-fan hybrid.
- Contact-aligned rotation measures and random apex shifts give larger sampled E₁ (m4_structure §J): weaker for the union bound; this
  says nothing about their margins.

## 4. Suggested next steps (for whoever proves)
- A lower bound for P_good(T) at T ≈ 0.95 over crux4 sets (second-moment / Bonferroni with the cell-pair structure, or a structural
  covering argument) would give CF0₄ a uniform margin ≈ 5 % — beyond every fixed rule.
- A mixed rule: t4dep's configuration-dependent fixed rule where it has margin, CF0₄ elsewhere (L13 with the fixed rule as F₁) — the
  union-bound obligation then shrinks to the sets that defeat the fixed rule.

Files: evalrule.py, fanlift.py, halfbody.py, famblock.py, famblock2.py, famseed.py, e1cegar.py; certified sets in cert/; adversaries in
ub_exact/ and aws/cf4_*_best_X.npy.
