# Lemma F — float comparisons in cut-and-project pools are exact

**Setting.** ω ∈ {φ, √2}, conjugate ω′ ∈ {1 − φ, −√2}.
- **Icosian window (D15).** x = (A + Bφ)/4 with A, B ∈ ℤ⁴, x* = (A + Bφ′)/4, constraints |x| ≤ R and |x*| ≤ R*. Then 16|x − y|² = p + qφ with p, q ∈ ℤ.
- **Octagonal window (D16).** x = a + b√2 with a, b ∈ ℤ⁴, x* = a − b√2, constraints |x| ≤ R and |x*| ≤ R*. Then |x − y|² = p + q√2 with p, q ∈ ℤ.
- **Thresholds.** Every threshold s is itself a squared distance of the pool.

**Lemma F.** Let d ≠ s be a pool squared distance and a threshold.
- In D15: |d − s| ≥ 1/(1024 R*²).
- In D16: |d − s| ≥ 1/(4 R*²).

**Proof.**
1. Conjugation is a field automorphism applied coordinatewise, so (d − s)* = d* − s*, where d* = |x* − y*|² and s* = |u* − v*|². Both lie in [0, 4R*²], so |(d − s)*| ≤ 4R*².
2. Write c(d − s) = Δp + Δqω, with c = 16 (icosian) or 1 (octagonal). The product (Δp + Δqω)(Δp + Δqω′) equals Δp² + ΔpΔq − Δq² or Δp² − 2Δq². It is a nonzero integer, because ω is irrational and d ≠ s.
3. Hence c²|d − s|·|(d − s)*| ≥ 1, which gives the bounds. ∎

**Consequence.**
- **Gap.** The recorded windows have R* ≤ 1.6 (icosian) and R* ≤ 2.5 (octagonal). So distinct values differ by at least 3.8·10⁻⁴ and 0.04 respectively.
- **Float error.** Double-precision distances computed from the float coordinates (|x|² ≤ 16) are off by less than 10⁻¹¹.
- **Exact classification.** The comparisons "= s" (|D − s| < 10⁻⁷) and "> s" (D > s + 10⁻⁷) in icosian_pool.py, ico_bnb.py, oct_pool.py and bnb_colour.py therefore classify every pair exactly.

So the D15/D16 results are exact-arithmetic exclusions (still solver logs, not certificates).

**Other families.** The same argument applies to the D1 orbits (ℚ(φ), ℚ(√2), rational scales): conjugate orbits are finite, so |d*| is bounded. It still needs each orbit's coordinate denominator and conjugate radius to be listed.
