# DEPMAP — Borsuk in ℝ⁴: settlement dependency map (agent lean4, 2 Dec 2026)

Labels: **Lean** = proved in Lean 4 + Mathlib, no sorry, axioms propext, Classical.choice, Quot.sound only;
**paper** = proved on paper (reviewer); **certified** = exact/interval computation with script; **open**.

## Top statement (Lean, `Borsuk4Obligations.lean`, namespace `Settle4`)
`Borsuk4 := ∀ K : Set E, IsBounded K → 0 < diam K → ∃ A : Fin 5 → Set E, K ⊆ ⋃ i, A i ∧ ∀ i, diam (A i ∩ K) < diam K`,
E = `EuclideanSpace ℝ (Fin 4)`.

**Lean:** `borsuk4_route : P7Cell (1957/5000) → Mid4 → Mid5 (1957/5000) → Borsuk4`, `borsuk4_of_P7_mid` (any r₀ > 3/8) and
`mid_of_borsuk4 : Borsuk4 → Mid4 ∧ ∀ r₀, Mid5 r₀`.
**O5 is now proved in Lean** (P7Cell r₀ for r₀ = 1957/5000, 193/500, 48/125, 767/2000, 7661/20000, 19151/50000; files p7lean/P7Cell_<tag>.lean; the certificate run is native_decide), so Borsuk(4) ⟺ Mid4 ∧ Mid5(19151/50000).
**O5' (power cells) is proved in Lean**: `P7Pow (759/2000) (1/4)` (p7lean/P7Pow_3795.lean; reduction `P7Red.P7Pow_of_dirGoodP` + checker, one native_decide run) and the Settle4 route `borsuk4_of_P7Pow_mid` (obl/pow_route.txt, standard axioms), so **Borsuk(4) ⟺ Mid4 ∧ Mid5(759/2000)**: the whole remaining gap is the band r ∈ [3/10, 0.3795). End to end in one file: Borsuk4_Pow.lean, `Settle4.borsuk4_iff_mid_pow : Borsuk4 ↔ Mid4 ∧ Mid5 (759/2000)` (compiles, 3233 s; axioms standard + one native_decide; reviewer FAITHFUL).

```
Borsuk4 ⟸ O1 ⟸ Borsuk4Norm (compact, diam ≤ 1)
   diam K < 1: trivial;  diam K = 1: O2 min ball (c, R), r = R²
   ├─ r < 3/10 ............ O4 central cones                       Lean
   ├─ 3/10 ≤ r ≤ 3/8 ...... O7a Mid4                               OPEN
   ├─ 3/8 < r < r₀ ........ O7b Mid5 r₀   (O3 gives 5 contacts)    OPEN
   └─ r ≥ r₀ .............. O6 ⟸ O3 (⟸ O3a) + O5 P7Cell r₀        Lean (O5 via native_decide), r₀ = 0.38302
                            O6' ⟸ O3 + O5' P7Pow r₀ (1/4)          Lean (O5' via native_decide), r₀ = 0.3795
```

## Steps
| id | exact statement (Lean name) | hypotheses | status |
|---|---|---|---|
| O1 | `Borsuk4Norm → Borsuk4`; `Borsuk4Norm := ∀ K, IsCompact K → diam K ≤ 1 → Splits K` (`borsuk4_of_norm`: K ↦ (diam K)⁻¹ • closure K) | — | Lean |
| O2 | compact nonempty K has a smallest enclosing ball: K ⊆ B̄(c, R), R ≤ R′ whenever K ⊆ B̄(c′, R′) (`exists_minBall`) | — | Lean |
| O3a | `CenterInHull`: c ∈ conv(K ∩ S(c, R)) (`centerInHull`: separation + moving c; conv of compact is compact via Carathéodory, `isCompact_convexHull_of_isCompact`) | K compact, (c, R) min ball | Lean (the contact lemma used in p7cert's Lemma C, cited there as ABPR arXiv:2610.39078 Lemma 2; Chalmers arXiv:2611.17375 eq. (1)) |
| O3 | r > 3/8, diam K ≤ 1 ⟹ 5 contacts p_a ∈ K ∩ S(c, R), w_a > 0, Σw = 1, Σ w_a p_a = c (`five_contacts`; Jung bound `jung_bound`: 2R² ≤ 1 − Σw_a²) | O3a | Lean |
| O3n | contact normal form: c = Σ_{a<m} w_a p_a, m ≤ 5 affinely independent contacts, w > 0, and 2r ≤ 1 − 1/m; so m ≥ 3 for r > 1/4, m ≥ 4 for r > 1/3, m = 5 for r > 3/8 (`contact_normal_form`); Jung in ℝ⁴: r ≤ 2/5 (`jung`) | K compact nonempty, diam K ≤ 1 | Lean |
| O4 | K ⊆ B̄(c, ρ), ρ² < 3/10 ⟹ Splits K (`Cone.low_regime`); cone ∩ B̄(c, ρ) has diameter exactly ρ√(10/3) (`BorsukCone.cone_ball_diam_eq`); key: \|x−y\|² ≤ 5/3(\|x−c\|² + \|y−c\|²) in one cone | — | Lean |
| O5 | `P7Cell r₀`: p : Fin 5 → E, \|p_a − o\|² = r ≥ r₀, \|p_a − p_b\| ≤ 1, o = Σw_a p_a, w > 0, Σw = 1 ⟹ diam {x : \|x−p_i\| ≤ \|x−p_j\| ≤ 1 ∀j} < 1 ∀i | — | **Lean** for r₀ = 1957/5000, 193/500, 48/125, 767/2000, 7661/20000, 19151/50000 (`P7Cell_final` in p7lean/P7Cell_1957/386/384/3835/38305/38302.lean = lean5's reduction P7Red + lean4's checker P7Chk; axioms propext, Classical.choice, Quot.sound + one native_decide run of the exact-rational certificate check; reviewer FAITHFUL); 0.38302 = p7cert's lowest certified r₀ (contact cells fail below r* = 0.3830014) |
| O5-reg | O5 at the regular configuration (all edges 1, r = 2/5): cell diameter² ≤ 41/50 (`BorsukREG.cell_sq`); corollary for bounded K ∋ unit regular simplex (`BorsukREG.reg_corollary`) | — | Lean |
| O5-bar | `¬ P7Cell (3807/10000)` (`not_P7Cell_3807`, p7cert's exact rational falsifier; `P7Cell.mono`) ⟹ O5 is false for every r₀ ≤ 0.3807 | — | Lean |
| O6 | r ≥ r₀ > 3/8, diam K ≤ 1 ⟹ Splits K by nearest-contact cells (`high_regime`) | O3a, O5 | Lean (from O5) |
| O5' | `P7Pow r₀ β`: hypotheses of O5 ⟹ diam {x : \|x−p_i\|² − βD_i ≤ \|x−p_j\|² − βD_j, \|x−p_j\| ≤ 1 ∀j} < 1 ∀i, D_a = Σ_{b≠a}(1 − \|p_a−p_b\|²) | — | **Lean** for (r₀, β) = (759/2000, 1/4) (`P7Pow_final`, p7lean/P7Pow_3795.lean: lean4's reduction pow_red.txt (reuses lean5's P7Red lemmas) + checker check_pow/sound_pow, 92,184-leaf certificate; axioms standard + one native_decide run; reviewer FAITHFUL) = p7cert's certified P7Pow(0.3795, ¼) |
| O6' | r ≥ r₀ > 3/8, diam K ≤ 1 ⟹ Splits K by power cells (`high_regime_pow`, `borsuk4_of_P7Pow_mid`; obl/pow_route.txt) | O3a, O5' | Lean (from O5') |
| O7a | `Mid4`: compact K, diam K = 1, min ball with 3/10 ≤ r ≤ 3/8 ⟹ Splits K | — | **open** |
| O7b | `Mid5 r₀`: same with 3/8 < r < r₀ (5 positive-weight contacts available, O3) | — | **open** |

## Uncovered cases
Exactly: compact K ⊂ ℝ⁴, diam K = 1, smallest-enclosing-ball radius² r ∈ [3/10, 759/2000) = [0.3, 0.3795) (Lean-closed above 0.3795 by power cells, above 0.38302 also by contact cells).
Known inside the band:
- Contact cells (the O5 rule): Lean-false at r = 0.3807 (O5-bar); numerical threshold r* = 0.3830014 (p7cert). So any rule for [0.3, 0.3807] differs from contact cells; between 0.3807 and 0.3914 contact cells may still work (AWS runs 0.388 … 0.384).
- Contact types (O3n, Lean): r ∈ [0.3, 1/3]: ≥ 3 contacts hold the centre; (1/3, 3/8]: ≥ 4; (3/8, 0.3914): 5.
- r ≤ 3/8: a contact weight can vanish (4 contacts); every contact-cell rule has worst value 2√r (R069, numerical). Deep cap + 4 contact cylinders: worst 0.978–0.990 for r ∈ [0.370, 0.375] (crux, numerical).
- Power cells (weights −1.5λ) reach r = 0.38 (R069, numerical).
- Spherical subcase (finite K on a sphere, agent sph, paper): open only for diametral angle θ ∈ [110.148°, 131.81°), i.e. sphere radius² 1/(2(1 − cos θ)) ∈ (0.300, 0.372]; not a regime lemma (general K are not spherical).
- K ∋ 5 mutually diametral points: r = 2/5, outside the band (O5-reg, Lean).

## Remaining Lean obligations
1. **O5 / O5' in Lean**: done for r₀ ≥ 0.38302 (contact cells; they fail below r* = 0.3830014) and r₀ ≥ 0.3795 (power cells, β = 1/4; p7cert: the single-simplex vertex method for power cells fails below ≈ 0.3792, numerical). Lower r needs new rules (p7cert R5 reduction, crux T4h); the Lean checker/reduction pattern (DirGoodP: per-vertex offsets, extra multipliers) carries over to any cell constraint affine in the squared distances.
2. **O7 (Mid4, Mid5)**: open mathematics. A solution must arrive either as a Lean proof or as a certificate with a Lean checker; the statement to discharge is exactly `Mid4 ∧ Mid5 (759/2000)`.
No finite-to-bounded or strict-margin gap remains on the proof side: O1 makes compactness free; every regime gives diam < 1 with an explicit margin.

## Review
Fresh reviewer subagent (2 Dec 2026, statement fidelity only): **FAITHFUL**. reg_corollary matches the brief exactly; no junk-value or vacuity loophole (bounded cells, nonempty K, R ≥ 0); P7Cell (1957/5000) is implied by p7cert's whole-cell certificate (affine independence follows from r > 3/8); the two route theorems give Borsuk4 ⟺ Mid4 ∧ Mid5(1957/5000) under P7Cell (1957/5000). Caveat: this rests on the certificate bounding the whole cell K′_i (P7_note §2: h(d) = max over K′_1), not only K ∩ C_i.

## Files (Borsuk/agents/lean4/)
- `Borsuk4Obligations.lean` (+ `.axioms.txt`): generated by `build_obligations.py` from `obl/part*.txt`, `BorsukCone.lean`, `falsifier_lean.py`.
- `BorsukREG.lean` (+ `.axioms.txt`): Lemma REG, Goal 1; `reg_cert.py` (sympy identities), `reg_falsify.py` (numerics).
- `BorsukCone.lean` (+ `.axioms.txt`): central cones, Goal 3; `cone_cert.py`.
- `falsifier_check.py`: exact re-check of p7cert's falsifier data.
Compile: `bash .scratch/lean4/leanrun.sh -- lake env lean Borsuk/agents/lean4/<File>.lean` (≈ 1–2 min, 2.6 GB each).
