# Theorem T4 in Lean (agent lean6)

**Result (Lean, native_decide for the certificate run).** `T4Cell_0369 : T4Red.T4Cell (369/1000) (-7/32)` (T4Cell_0369.lean; 1807 s, 2.86 GB; 0 errors, no sorry). Axioms: propext, Classical.choice, Quot.sound, `T4Chk.cert_ok._native.native_decide.ax_1_1`. Statement = crux's Theorem T4 on the outer bodies (T4_note.md): four contacts p : Fin 4 → E, |p_a − o|² = r ≥ 0.369, |p_a − p_b| ≤ 1, o = Σ w_a p_a (w > 0, Σ w = 1), n unit with ⟨p_a − o, n⟩ = 0 ⇒ diam capBody < 1 ∧ ∀ i, diam cylBody i < 1. Reviewer: FAITHFUL (REVIEW.md R1).

## Proof structure
| part | content | file | axioms |
|---|---|---|---|
| T4Red | T4Cell r₀ C ⟸ DirGood4 for all directions, both cells | T4Red.lean (t4_header.txt, t4red_body1/2.txt) | standard |
| T4Chk.cert_sound | certOK = true ⇒ DirGood4 on T(∂[−1,1]⁴) | t4chk_part1/2/3.txt | standard |
| cert_ok | certOK T3c (1653/16384) (−7/32) data = true | T4Cell_0369.lean (generated) | native_decide |

T4Red (crux's Lemmas D4, S4, V4, criterion (c), patches (g)), with three changes that remove E⁻¹ and square roots:
1. **No F = εᵀE⁻¹ε.** Lemma D4 is proved coordinate free (complete the square in x − o): Gb = (wᵀGw + 2Θ′Σ w_j G_jj + 4Θ′² r + ζ²)/(4Θ) + θ₀r + Θ′(1 − r) + μt·zt − μb·zb, w = d + ν − 2θ_{2..4}. Gb is affine in (G, r) with r-coefficient θ₀²/Θ ≥ 0 (crux: θ₀²F/(4Θ), F = 4r).
2. **Vertex bound for r.** r = Σ_{a<b} w_a w_b q_ab (Jung identity) is affine in s for fixed w, so r ≤ Σ_v β_v r_v with r_v = max over the simplex: 3/8 (regular vertex), (3 + D)/(4(2 + D)) (one short edge), by the SOS identity (3+T) − 4(2+T)((1 − Σw²)/2 − T w_a w_b) = ((2+T)(w_a+w_b) − 1)² + (2+T)(1−T)(w_a−w_b)² + (2+T)(w_c−w_d)² (py/sos_check.py); the same identity gives Lemma S4 (Σ s ≤ (3 − 8r₀)/(4r₀ − 1) ≤ D). These r_v equal crux's F_v/4 exactly (checked).
3. **Cauchy–Schwarz instead of √.** Per direction: c_v with c_vᵀ diag(E_v,1) c_v ≤ 1 and Gb_v⁺ + Gb_v⁻ < c_vᵀ diag(E_v,1) δ; averaging over the vertices (variance bound) gives |x − y|² < |x − y|.

T4Chk: rules affine in δ (ν_j = k_j − f_j d_j, μt = kt + ft d_z, μb = kb − fb d_z; θ constant); Gb is convex in the rule data (Jensen, explicit box weights), so the 8 corner checks bound the whole leaf box; validity (θ, ν, μ ≥ 0; Θ > 0 or crux's polyhedral rule w ≡ 0, ζ ≡ 0; CAP: ν = μb = 0) checked at the corners. n_v = (isqrt⌈N·4⁶⁴⌉ + 1)/2⁶⁴ ≥ ‖δ₀‖_v.

## Certificate
t4cert.c = crux's t4vert.c (make_t4cert.py patches it): same search and interval bounds, multipliers rounded to 2⁻²⁸ before every bound evaluation, winning pair of every accepted patch written out. r₀ = 0.369, D = 1653/16384, C = −7/32: ALL OK, 23,440 patches = 20,526 leaves + 2,930 nodes (cert/t4cert_0369.out). Exact Python re-check with the Lean semantics: t4cert_check.py EXACT CHECK OK, worst −2.11·10⁻⁶ (cert/t4cert_check_0369.out). build_t4chk.py converts the 8-way tree to binary splits and writes the Lean data.

## Reproduce (repo root)
```
uv run --no-project python Borsuk/agents/lean6/make_t4cert.py && clang -O2 -o Borsuk/.scratch/t4cert Borsuk/agents/lean6/t4cert.c -lm
T4CERT=Borsuk/.scratch/t4cert_0369.txt Borsuk/.scratch/t4cert < Borsuk/agents/lean6/cert/t4_0369.in      # 4 min
uv run --no-project --with gmpy2 python Borsuk/agents/lean6/t4cert_check.py Borsuk/.scratch/t4cert_0369.txt   # 2 min
uv run --no-project python Borsuk/agents/lean6/build_t4red.py && uv run --no-project python Borsuk/agents/lean6/build_t4chk.py Borsuk/.scratch/t4cert_0369.txt T4Cell_0369.lean
bash .scratch/lean4/leanrun.sh -- lake env lean Borsuk/agents/lean6/T4Cell_0369.lean                      # 30 min
```
