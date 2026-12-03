# Band theorem B(r₁): four contacts, r ≥ r₁, contact-dependent power-diagram rules (agent t4dep)

**Lean (2026-12-03 05:28 UTC): B(0.365) PROVED IN LEAN** — T4P.T4Rule_365 : Settle4.T4Rule (365/1000) and
Settle4.borsuk4_iff_open_365 : Borsuk4 ↔ Open3 ∧ Open4 (365/1000) ∧ Open5 (3/8) (lean/LEAN.md; reviewer R3: no gaps). The Lean
proof re-checks regenerated certificates (candidates on the 2⁻⁴⁰ grid, dyadic r_v) whose exact re-check in the same semantics is
exact_check2.py (30/30 OK, aws/band0365/exact2_c*.log).

Status (2026-12-03 02:50 UTC): **B(0.365) CERTIFIED** — 30 canonical cone-simplices, constant 5-site rules (sites mode, all
same-colour pairs), each: t4pd.c interval certificate ALL OK (aws/band0365/c*.out) + independent exact rational re-check
EXACT CHECK OK with the exact cone check F/4 < 73/200 (aws/band0365/exact_c*.log; 496,480 leaves, worst exact margin −8.1·10⁻⁸)
+ exact cover check (cover_check.py: COVER CHECK OK, 30 certified leaves). Reviewer R1 (review/R1_band0365.md): items (A)–(F) OK,
no mathematical gap; (G) gaps = missing exact logs (now all 30) and an inexact threshold test in cover_check.py (now exact).

## Statement
**Theorem B(r₁).** Let K ⊂ ℝ⁴ be compact, diam K = 1, with smallest enclosing ball B(o, √r), r ≥ r₁, and four affinely
independent contacts p₁..p₄ ∈ K, |p_a − o|² = r, o = Σ w_a p_a with w_a > 0 and Σ w_a = 1 (o in the interior of the contact
tetrahedron). Then K is the union of five sets of diameter < 1. No upper bound on r is needed (the cones contain every configuration
with r ≥ r₁).
(Certified for r₁ = 0.365; r₁ lower: see STATUS.md.)  With T4 (r ≥ 0.369) this replaces T4Rule(0.369) by T4Rule(r₁), i.e.
Open4(0.369) ⟸ Open4(r₁).

## Proof
**(a) Labels and configuration.** s_ab = 1 − |p_a − p_b|² ∈ [0, 1) (edges ≤ diam K = 1; distinct contacts). Relabel so that
s₂₃ = max_ab s_ab and s₀₂ = max(s₀₂, s₀₃, s₁₂, s₁₃) (labels 0..3; the stabiliser ⟨(01), (23)⟩ of the edge 23 acts transitively on the
four side edges). Call such s canonical.
**(b) r as a function of s (crux, Lemma S4).** g(s) := max_{μ ∈ Δ₃} Σ_{a<b} μ_aμ_b(1 − s_ab) equals r for every configuration
(o ∈ conv, Jung identity). g is convex (max of affine functions) and non-increasing along every ray {ρŝ : ρ ≥ 0}, ŝ ≥ 0 (each affine
function is non-increasing in ρ). For any s with E(s) ≻ 0, g(s) ≤ F(s)/4 = circumradius² (smallest enclosing ball ≤ circumscribed ball).
**(c) Cover lemma.** Canonical s lie in the cone over the canonical face region {ŝ ≥ 0, Σŝ = 1, ŝ₂₃ ≥ ŝ_ab, ŝ₀₂ ≥ side edges}, which is
the union of the 30 face simplices Φ_π = conv{f₀..f₅}, π an ascending order of the five edges ≠ 23 with 02 last among the side edges,
f₀ = e₂₃, f_i = (e₂₃ + e_{π5} + … + e_{π(6−i)})/(1 + i) (the Kuhn triangulation of {0 ≤ u ≤ t}), and of the simplices obtained from them
by repeated bisection of an edge (each bisection splits a simplex into two whose union is the parent). For a face simplex Φ with
vertices f_i, the cone-simplex Π(Φ) = conv{0, v₀, …, v₅}, v_i = ρ_i f_i, ρ_i dyadic with F(v_i)/4 < r₁ (checked exactly), contains every
s in the cone over Φ with g(s) ≥ r₁: for s = ρŝ, ŝ ∈ Φ, the ray meets the facet conv{v_i} at f = ρ_f ŝ; g(f) < r₁ (convexity, (b));
if ρ > ρ_f then g(s) ≤ g(f) < r₁ (monotonicity), so ρ ≤ ρ_f and s ∈ Π(Φ).
**(d) Rule on Π (contact-dependent).** Coordinates as in T4: o = 0, H = span of the contacts, n a unit normal of H oriented so that
max_K ⟨x, n⟩ ≤ ½ (T4 (a)); x = (y, z), y = q₁ + Σ_j γ_j e_j, e_j = q_{j+1} − q₁. Π carries five sites (c_k ∈ ℝ³ constant on Π,
β_k(s), b_k(s) affine on Π: their values at the 7 vertices are given, interpolated by the barycentric coordinates of s in Π);
ℓ_k(x) = ⟨y, −Σ_j c_kj e_j⟩ + β_k z + b_k; cell k = {x : ℓ_k(x) ≥ ℓ_j(x) ∀ j}. Every x lies in the cell of argmax ℓ, so the five sets
K ∩ cell_k cover K (points on cell walls may be assigned to any one of their cells), and K ∩ cell_k ⊂ P_k := Ω ∩ {z ≤ ½} ∩ cell_k, Ω = B(0, √r) ∩ ⋂_a B(q_a, 1).
**(e) diam P_k < 1** for every s ∈ Π, by ENGINE.md: the generalized Lemma D4 bound G (dual multipliers θ ≥ 0 for the five balls,
μ ≥ 0 for the halfspaces), the vertex reduction (G is convex in s on Π: affine in s except θ₀²F/(4Θ) (matrix-fractional) and ζ²/(4Θ)
with ζ affine in s (β affine); −N_s convex; E ≻ 0 at the vertices), direction patches on the faces of [−1,1]⁴ (multipliers affine in
the direction; bound convex in the direction; Cauchy–Schwarz lower bound of N), certified by t4pd.c in outward-rounded interval
arithmetic and independently by exact_check.py in rational arithmetic. Diameter pairs need one face of each antipodal pair (width in
v and −v agree).
**(f) Conclusion.** For K as in the statement, s ∈ Π for some certified Π ((a)–(c)); the five sets K ∩ cell_k have diameter < 1. ∎
No finite-to-compact bridge is needed: the statement is for compact K and each part has diameter < 1 by a uniform certified margin.

## Reproduce (B(0.365))
```
uv run --no-project --with numpy --with scipy python Borsuk/agents/t4dep/band.py 0.365 CONE OUTDIR 3 T4PD   # rules (numerical) + certificate, CONE = 0..29
clang -O2 -o Borsuk/.scratch/t4pd Borsuk/agents/t4dep/t4pd.c -lm
T4PD_R1=0.365 T4PD_CERT=c.cert Borsuk/.scratch/t4pd Borsuk/agents/t4dep/aws/band0365/c07.in            # ≈ 4 min, "ALL OK"
uv run --no-project --with gmpy2 python Borsuk/agents/t4dep/exact_check.py Borsuk/agents/t4dep/aws/band0365/c07.in c.cert 0.365   # ≈ 4 min
uv run --no-project python Borsuk/agents/t4dep/cover_check.py Borsuk/agents/t4dep/aws/band0365 0.365
```
Inputs aws/band0365/c00.in … c29.in hold the cone vertices (hex) and the five contact-frame sites; certificates are regenerated
(16 MB each, not stored). bash exact_band.sh / aws_exact.sh run all cones.

## Generic reproduction
- cones (30 face simplices): band.py / band2.py r₁ CONE OUTDIR MAXDEPTH T4PD — rule optimisation (numerical, untrusted) + certificate.
- certificate: T4PD_R1=r₁ T4PD_CERT=FILE t4pd CONE.in  → "cone check … ok" and "ALL OK"; exact: exact_check.py CONE.in FILE r₁.
