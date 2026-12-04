WORKING
2026-12-04 11:33 UTC (date -u)
Agent jointcap — n = 4, all rows: coupled balanced estimate for the union bound beyond r ≈ 0.31.

## Current claim (in progress)
PROVED (DERIV.md §1–4): Lemma J (exact capture identity m = 𝓜_σu + Aμ), frame/mirror form, Dm_K symmetric with spec ⊂ [−½,½],
θ-average identity (1/π)∫|det(A − J_θ/2)| = ¼ − det A. Checked numerically (t1_check.py, errors ≤ 4e−16).
PROVED (easy, to write): the EXACT first-order coupled event. If cell QC₀ captures a balanced unit chord, then w := Q⁻¹m_K(Qd_σ)
lies in 𝓕(r) = ∪_{balanced unit chords (x,y) of C₀∩B̄(0,R)} {w : |⟨w−z,d_σ⟩| + |w−z|² ≤ ¾, z = x, y} (4 distance constraints of K's
d*-chord vs (x,y)). Theorem L's layer (D1) and Lipschitz cap (D4) are relaxations of 𝓕 (Thales ball |w−m| ≤ |u−d|/2 + sandwich).

## Numbers so far (NUMERICAL; files below)
| r | ThmL, exact-chord consts | product N, Σ robust (max κ) | B = coupled 𝓕 + tube LP | coupled N on Σ (max |c|) | true E_Σ (κ=1) |
|---|---|---|---|---|---|
| 0.305 | 1.23 | 0.16 | – | – | – |
| 0.308 | 5.42 | 0.38 | – | – | – |
| 0.3101 | 17.9 | 0.59 | ≈ 1.18 (partial grid) | 0.25 | 0.024 (r = 0.31) |
| 0.3121 | 39.3 | 0.86 | pending | pending | – |
Reading: exact Lemma-C constants do not rescue Theorem L (×1.2 at 0.305); coupling layer+cap exactly (𝓕) gains ×15 at r_vf; the
remaining loss is the tube-capacity area (≈ 3× a great sphere). No Σ-set saturates (coupled N ≤ 0.25 ≪ 1).

## Decision experiment (written 10:46, unchanged)
Barred iff an exact admissible X has 15·P_X(N) ≥ 1 below 0.3121 for the coupled event 𝓕 (robust over completions).
Next test: zonal constant-width bodies h = ½ + φ(θ) with |φ''+φ|, |φ'cotθ+φ| ≤ ½ (several zero spheres, gradient ≈ 0.15–0.2, true E = 0)
— prediction: 15·P(N_𝓕) ≈ 0.5–0.8 at r_vf, ≈ 0.7–1.1 at 0.3121 (zonal.py). Stop trigger: 2 h on this search.

## Files (Borsuk/agents/jointcap/)
DERIV.md; jc.py; t1_check.py; consts.py (+consts_*.json, consts_a/b.out); nevent.py; sigma_exact.py; fset.py; psi.py (+psi_*.json/.out);
bound_star.py; zonal.py.

