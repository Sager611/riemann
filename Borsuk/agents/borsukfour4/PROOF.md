# Small radius: five parts for every contact type, r ≤ 0.314, and for four contacts, r ≤ 0.31675

**Theorem.** Let X ⊂ ℝ⁴ be compact with diameter 1 and let its smallest enclosing ball have centre o and squared radius r. X is a union of five compact sets of diameter at most **T = 0.9997** in each of the following cases.
- **(A)** 0.30922 ≤ r ≤ 0.314, any number of contacts.
- **(B)** 0.30922 ≤ r ≤ 0.31675, and o is a convex combination with positive weights of four affinely independent points of X on the sphere, or of three.

The sets are X ∩ K₀, …, X ∩ K₄. The K_k depend only on r and on three contact points; no other information about X is used. On completion of the numerical verification, together with [the reviewed theorem for r ≤ 0.30922](../radius4/REVIEW.md), every compact set of diameter 1 in ℝ⁴ with r ≤ 0.314 splits into five parts of smaller diameter.

| Part | Status |
|---|---|
| Lemmas 0–5, Proposition 6, conclusion | paper argument accepted in [R1](review/R1_2026-12-28.md); numerical repair below |
| Nonnegativity in Lemma 2 (c) | analytic proof below; redundant [rational check](design_check.py) |
| Conditions (C1)–(C5) for the 1,233 parameter boxes of [boxes.txt](boxes.txt) | [directed binary64](check1.cpp) and [integer](check2.rs) checks; full rerun passed, 28 December |
| The boxes cover all contact triples | exact rational check: [cover_check.py](cover_check.py) |
| Lemma 0 (sides), Lemma 1, two estimates of Lemma 2, Lemma 3, step (d) of Lemma 5, convexity in Proposition 6 | also checked in Lean, standard axioms: [Cells.lean](Cells.lean) |

The data of the boxes were found by numerical optimisation. Their origin plays no role in the proof.

## 1. Setting and choice of three contacts
Scale by √3 and move o to 0: diam X = √3, R² = ρ = 3r. A contact is a point P_i = R v_i of X, |v_i| = 1. From |P_i − P_j|² ≤ 3:

> v_i · v_j ≥ −m(r), m(r) = 1/(2r) − 1 ≤ 0.6171.

0 is a convex combination of contacts. Take a representation 0 = Σ w_i v_i, w_i > 0, Σ w_i = 1, with the least number n of points; these are affinely independent and 2 ≤ n ≤ 5. n = 2 would give two antipodal contacts and 4ρ ≤ 3, which is false. For three points a, b, c of the unit sphere let F(a, b, c) be the point of their plane nearest to 0.

**Lemma 0.** Let q be a point of the triangle v_i v_j v_k with |q| < 0.4375. Then F(v_i, v_j, v_k) lies in the interior of the triangle, and |F| ≤ |q|.
*Proof.* In the plane |x|² = |F|² + |x − F|², so |F| ≤ |q| and |·| does not increase on the segment from q to F. If F were not an interior point, this segment would contain a point y of a side, |y| ≤ |q|. But a point of a side [v_i, v_j] has norm at least |v_i + v_j|/2 = √((1 + v_i·v_j)/2) ≥ √((1 − m)/2) > 0.4375. ∎

**Lemma 1 (at most four contacts).** For n = 3 and n = 4 three of the v_i satisfy: |F| ≤ 1/3, F interior to the triangle.
*Proof.* n = 3: F = 0. n = 4: let w₄ be the least weight, w₄ ≤ 1/4. The point q = (w₁v₁ + w₂v₂ + w₃v₃)/(1 − w₄) = −w₄v₄/(1 − w₄) of the triangle v₁v₂v₃ has norm w₄/(1 − w₄) ≤ 1/3. Lemma 0. ∎

**Lemma 2 (five contacts).** For n = 5 three of the v_i satisfy: F interior to the triangle and |F| ≤ 1/√6. More precisely, a point q of the triangle can be chosen with one of the properties
- (a) |q| ≤ 13/37;
- (b) |q|² ≤ ⅓[1 − 2w − w² + mw(1 − w)] ≤ 1/6, and q has barycentric coordinates w, (1 − w)/2, (1 − w)/2 in some order, w ≥ 0.274;
- (c) |q|² ≤ 1/6, and q is the barycentre.

*Proof.* Let w₁ ≥ … ≥ w₅ and G_ij = v_i·v_j; then Σ_j w_j G_ij = 0 for each i. The bound |q|² ≤ 1/6 < 0.4375² allows Lemma 0.

(a) *w₄ + w₅ ≤ 0.26.* q = (w₁v₁ + w₂v₂ + w₃v₃)/(1 − w₄ − w₅) = −(w₄v₄ + w₅v₅)/(1 − w₄ − w₅), so |q| ≤ 0.26/0.74 = 13/37.

(b) *w₄ + w₅ > 0.26 and w₁ ≥ 0.274.* Let u_j = w_j/(1 − w₁) for j = 2, …, 5. Because w₂ = 1 − w₁ − w₃ − (w₄ + w₅) and w₃ ≥ w₄ > 0.13, u₂ < 1 − 0.39/(1 − w₁) < 1/2. Let f_j = 1/(1 − 2u_j), C = Σ u_j f_j, b_j = 2f_j/(1 + C). Choose a random pair {j, k} ⊂ {2, …, 5} with probability p_jk = u_j u_k (b_j + b_k) ≥ 0. Since Σ_{k≠j} p_jk = u_j[b_j(1 − 2u_j) + Σ_k u_k b_k] = u_j[2/(1 + C) + 2C/(1 + C)] = 2u_j, these are probabilities, and P(j is chosen) = 2u_j. Let q = w₁v₁ + (1 − w₁)(v_j + v_k)/2 and μ = w₁/(1 − w₁), x_j = v_j + μv₁. Then Σ u_j x_j = 0, q = (1 − w₁)(x_j + x_k)/2 and

> E|q|² = ¼(1 − w₁)²[2Σ u_j|x_j|² + Σ_{j≠k} u_j u_k(b_j + b_k) x_j·x_k] = ½(1 − w₁)²[Σ u_j|x_j|² − Σ b_j u_j²|x_j|²].

Here Σ u_j|x_j|² = 1 − μ² (because Σ u_j v_j = −μv₁), |x_j|² ≥ 1 + μ² − 2mμ ≥ 0, and Σ b_j u_j² = (C − 1)/(C + 1) ≥ 1/3, because u/(1 − 2u) is convex and so C ≥ 2. Hence E|q|² ≤ ⅓[1 − 2w₁ − w₁² + m w₁(1 − w₁)]. This decreases in w₁ and is < 0.16657 < 1/6 for w₁ = 0.274, m = 0.6171. So some pair has |q|² ≤ 1/6.

(c) *w₄ + w₅ > 0.26 and w₁ < 0.274.* Let f_i = 1/(1 − 2w_i), B = Σ w_i f_i, a_i = 6f_i/(1 + B), π_ij = w_i w_j(a_i + a_j) for i ≠ j. As in (b), Σ_{j≠i} π_ij = 6w_i, so the sum of π over the ten pairs is 3. For a pair {k, l} with complement {a, b, c} let

> p(k, l) = ½(π_kl + π_ab + π_ac + π_bc) − ½.

Take p(k, l) as proposed probabilities for the random triple S={a, b, c}. The sum of the ten numbers is ½(3 + 9) − 5 = 1. The proposed mass of i, j ∈ S is the sum of p over the three pairs in the complement of {i, j}; inserting the definition gives π_ij (this is the inverse of the adjacency matrix M of the Petersen graph, M² + M = 2I + J). The p(k,l) are nonnegative by the following direct argument, independent of [design_check.py](design_check.py). Write b(x)=x/(1−2x), t=w_k+w_l, D=b(w_k)+b(w_l), z=w₅. Summing w_i b(w_j)+w_j b(w_i) over pairs within the two groups gives tD+(1−t)(B−D)−Σ w_i b(w_i). Since Σ w_i b(w_i)=(B−1)/2,

> 2(1+B)p(k,l) = 2 − (6t−2)B − (6−12t)D =: N.

We have z≥.04/3 because the other four weights are at least .26−z. For z≤.13, the secant of convex b on [.26−z,.274] bounds the contribution from those four weights. Its slope is 1/[.452(.48+2z)], giving

> B ≤ b(z)+4b(.26−z)+(3z−.04)/[.452(.48+2z)] < 1.962.

Indeed the right side is b(z) plus a constant plus (2−.76/.452)/(.48+2z), hence convex; substitute .04/3 and .13. For z≥.13, the secant on [.13,.274] gives B≤5b(.13)+.35/(.74·.452)<1.925.

- For t≤1/3, B≥D and D≤t/.452 give N≥2−(4t−6t²)/.452>0.
- For 1/3≤t≤.48, convexity and the individual cap give D≤b(.274)+b(.206)<.957. Substituting B≤1.962 and D≤.957 gives an affine lower bound with minimum .04376 at .48.
- For .48≤t≤.5, D≤b(.274)+b(.226)<1.021. The analogous affine bound is ≥.0284 (minimum at .48).
- For t≥.5, D≥2b(t/2)≥1>B/2, so N≥2−B>0.

Thus P(i ∈ S) = 3w_i, and for the barycentre q of S

> E|q|² = (1/9)[3 + Σ_{i≠j} π_ij G_ij] = (1/9)[3 − 2Σ a_i w_i²] = (3 − B)/(3(1 + B)) ≤ 1/6,

because Σ w_i² f_i = (B − 1)/2 and, by convexity, B ≥ 5/3. ∎

(The regular simplex shows that 1/√6 is best possible.)

**Coordinates.** Let v₁, v₂, v₃ be the chosen contacts, E their plane, W a three-dimensional subspace that contains them. Write ℝ⁴ = W ⊕ ℝ, x = (x₁, x₂, x₃, h), and choose the axes of W so that F = (0, 0, −sin β, 0), sin β = |F|, and E = {x₃ = −sin β, h = 0}. Then v_i = (cos β cos φ_i, cos β sin φ_i, −sin β). F is inside the triangle, so the three arcs between neighbouring azimuths φ_i are smaller than 180°; let g₁ ≥ g₂ ≥ g₃ be these arcs, g₁ + g₂ + g₃ = 360°. Any two arcs have a common end. So after renaming, and a reflection of W if necessary, φ₁ = 0, φ₂ = g₁, φ₃ = g₁ + g₂. The triple is described by u = (r, β, φ₂, φ₃). It lies in one of the **regions**

> 𝒯_B: 0.30922 ≤ r ≤ 0.31675, sin β ≤ 1/3, φ₂ ≥ φ₃ − φ₂ ≥ 360° − φ₃, sin²β + cos²β cos g_i ≥ −m(r) for i = 1, 2, 3;
> 𝒯_A: the same with r ≤ 0.314, sin β ≤ 1/√6, and if sin β > 13/37, then sin²β + cos²β|Σ μ_i u_i|² ≤ 1/6 for u_i = (cos φ_i, sin φ_i) and weights μ as in Lemma 2 (b) or (c).

For sin β > 13/37 the weight in case (b) satisfies w < 0.33, because ⅓[1 − 2w − w² + mw(1 − w)] < 0.1226 < (13/37)² for w ≥ 0.33.

**Outer body.** X ⊂ Ω(u) = {x : |x| ≤ R, |x − P_i| ≤ √3 for i = 1, 2, 3}. Only this is used about X. Ω(u) is convex, contains 0 and is invariant under σ(x₁, x₂, x₃, h) = (x₁, x₂, x₃, −h).

## 2. Boxes and interpolation
A box 𝔅 is a product of intervals for r, β, φ₂, φ₃. Its corners are u_l, l = 1, …, 16. In the coordinates (R, β, φ₂, φ₃), R = √(3r), let w_l(u) ≥ 0 be the multilinear weights of u ∈ 𝔅: Σ w_l = 1, and Σ w_l f(u_l) is the multilinear interpolant of f. Objects with an upper index l belong to the corner u_l, and z(u) = Σ_l w_l(u) z^l is the interpolated object. R(u) = Σ w_l R^l is the true radius.

**Lemma 3 (moving half-spaces).** Let e^l, z^l ∈ ℝ⁴ and s_l > 0 with |e^l| ≤ 1, 0 < s ≤ min s_l, ē ∈ ℝ⁴, D ≥ max |e^l − ē|, and suppose for all l, m

> ½(e^l·z^m + e^m·z^l) ≥ ½(s_l + s_m) − (s/2)|e^l − e^m|² + (s/2)D².

Then for all weights w_l ≥ 0 with Σ w_l = 1 the vectors E = Σ w_l e^l, Z = Σ w_l z^l satisfy E·Z ≥ (1 + |E|²)/2 · Σ w_l s_l ≥ |E| Σ w_l s_l, and E·Z > 0.
*Proof.* Multiply by w_l w_m and sum. With V = Σ w_l|e^l|² − |E|² = ½ Σ w_l w_m |e^l − e^m|² this gives E·Z ≥ S − sV + (s/2)D², S = Σ w_l s_l ≥ s. V = Σ w_l|e^l − ē|² − |E − ē|² ≤ D², so E·Z ≥ S − (s/2)V. Also V ≤ 1 − |E|², hence E·Z ≥ S − (S/2)(1 − |E|²). ∎

**Lemma 4 (contacts).** Let P_i(u) be the contact and P̃_i(u) = Σ w_l(u)P_i(u_l). Let H_i be P_i without its x₃-component. If e·P_i(u′) ≤ 0 and e·H_i(u′) ≤ 0 for all u′ ∈ 𝔅, then e·(P̃_i(u) − P_i(u)) ≥ 0 for u ∈ 𝔅.
*Proof.* For a C² function f on [a, b] with linear interpolant Λf, Λf − f = ∫ G(·, t) f″(t) dt with the Green kernel G ≥ 0. P_i is linear in R, ∂²P_i/∂β² = −P_i, ∂²P_i/∂φ_i² = −H_i, and P_i does not depend on the other azimuth. Interpolate in one variable after the other; each interpolation is an average with non-negative weights. ∎

## 3. Coloured complexes
**Data of a box.** A finite set A₀ of *corners*; a set of *tetrahedra* τ, ordered 4-tuples of distinct corners; a colour c(τ) ∈ {0, 1, 2, 3} for each tetrahedron; a type t(a) ∈ {0, 1, 2, 3} for each corner. A set ρ of 2 to 4 corners of a tetrahedron is *mixed* if its types are pairwise different. Let A consist of the corners and of one *cut point* for each mixed set. The type set of a corner is {t(a)}, that of a cut point is the set of types of its corners. For a tetrahedron τ and a type t of one of its corners, the **piece** (τ, t) is the set A_{τ,t} ⊂ A of the ordinary corners of τ of type t and the cut points of mixed sets ρ ⊂ τ whose type set contains t. Its colour is c(τ).
Further: a subset A_h ⊂ A (the mirror points), points y_a^l ∈ ℝ³ × [0, ∞) for a ∈ A and each l, and vectors e_q^l, |e_q^l| ≤ 1, for each piece q and each l.

**Conditions.**
- **(C1)** For each piece q of type 0 and a ∈ A_q the hypothesis of Lemma 3 holds with z^l = y_a^l, s_l = R^l.
- **(C2)** For each piece q of type i ∈ {1, 2, 3} and a ∈ A_q it holds with z^l = y_a^l − P_i^l, s_l = √3; and e_q^l·P_i^m ≤ −0.7 for all l, m. The box has r₁ − r₀ ≤ 0.01, sides at most 6.1° in β, φ₂, φ₃, and β ≤ 24.2°.
- **(C3)** For each l: |y_a^l − σy_b^l| ≤ √3 T if a, b lie in pieces of the same colour k ≤ 2 (also a = b), |y_a^l − y_b^l| ≤ √3 T if a, b lie in pieces of colour 3, and |y_a^l| ≤ √3 T for **every** ordinary and cut point, including unused records.
- **(C4)** Every triangle (3-subset of a tetrahedron) lies in one or two tetrahedra. If in two, the induced orientations are opposite. If in one, its corners and the cut points of its mixed subsets belong to A_h, and y_a^l has height h = 0 for all a ∈ A_h and all l.
- **(C5)** For one l, the signed number of simplices of the subdivision in §4 whose cone contains a fixed direction n₀ with h(n₀) > 0 is ±1, and n₀ lies on the boundary of none of these cones.

## 4. Covering
**The map.** For a non-empty set σ′ of corners of a tetrahedron define its centre m(σ′): the barycentre of the points of its corners if they have the same type, otherwise the mean of the cut points of all mixed ρ ⊂ σ′ that have exactly one corner of each type occurring in σ′. For a tetrahedron τ = (a₁, a₂, a₃, a₄) and a permutation π the four centres of {a_π1}, {a_π1, a_π2}, {a_π1, a_π2, a_π3}, τ span the simplex s(τ, π), with the sign of π. For points y_a(u) = Σ w_l(u) y_a^l this gives simplices in ℝ⁴ for every u ∈ 𝔅.

**Lemma 5.** Let (C1), (C2), (C4), (C5) hold. Then for each u ∈ 𝔅 every x ∈ Ω(u) with h(x) ≥ 0 lies in conv({0} ∪ y(A_q)(u)) for some piece q, or σx does.
*Proof.* *(a) Pieces.* s(τ, π) ⊂ conv y(A_{τ,t}), t = t(a_π1): each of its four centres is a barycentre of corners of type t, or a mean of cut points whose type sets contain t.
*(b) Half-spaces.* Fix u, let E_q = Σ w_l e_q^l. For type 0 Lemma 3 gives E_q·y ≥ |E_q|R(u) and E_q·y > 0 for y ∈ y(A_q)(u). For type i it gives E_q·(y − P̃_i) ≥ √3(1 + |E_q|²)/2 ≥ √3|E_q|. The assumptions of Lemma 4 hold: for u′ ∈ 𝔅 there is a corner u_m within 3.05° in each angle and 0.02 in R, so |P_i(u′) − P_i^m| < 0.13 and e·P_i(u′) < −0.57; and |P_i − H_i| = R sin β < 0.411, so e·H_i(u′) < 0. Hence E_q·(y − P_i(u)) ≥ √3|E_q|. Moreover E_q·y ≥ √3(1 + |E_q|²)/2 − |E_q|R > 0 since R < √3.
*(c) Every direction is hit.* By (a), (b) all simplices avoid 0. Let z be the singular 3-chain Σ ± s(τ, π) in ℝ⁴ ∖ {0}. In ∂z the faces inside a tetrahedron cancel, those on a triangle of two tetrahedra cancel by (C4), and the rest lies in {h = 0}, where σ is the identity. So Z = z − σ_*z is a cycle. Its class in H₃(ℝ⁴ ∖ {0}) = ℤ does not depend on u ∈ 𝔅, because u ↦ y_a(u) is continuous and 𝔅 is connected. At the corner of (C5) the class is ±1: it is the local degree at n₀, and σ_*z, which lies in {h ≤ 0}, does not meet the ray of n₀. If the ray of some direction n met neither z nor σz, Z would lie in the complement of a closed ray, which is contractible, and the class would be 0. So every ray meets some simplex s(τ, π) or its mirror image.
*(d) End.* Let x ∈ Ω(u), x ≠ 0. By (c) x or σx, both in Ω(u), is λf with λ > 0 and f ∈ conv y(A_q)(u); call it x again. If λ > 1: for type 0, E_q·x > E_q·f ≥ |E_q|R, but |x| ≤ R; for type i, E_q·(x − P_i) = E_q·(f − P_i) + (λ − 1)E_q·f > √3|E_q|, but |x − P_i| ≤ √3. Both are impossible. So λ ≤ 1. ∎

## 5. The five sets
For k ≤ 2 let K_k(u) be the union of conv({0} ∪ y(A_q)(u)) over all pieces q of colour k and of the mirror images of these sets. K₃(u) is the same union for colour 3 without mirror images, and K₄(u) = σK₃(u).

**Proposition 6.** If (C1)–(C5) hold with T, then for every u ∈ 𝔅 the compact sets K₀(u), …, K₄(u) cover Ω(u) and have diameter at most √3 T.
*Proof.* Lemma 5 gives the covering. The distance of two points of polytopes is largest at vertices. The vertices are 0 and points y_a(u), σy_a(u). By convexity of the norm |y_a(u) − σy_b(u)| ≤ Σ w_l|y_a^l − σy_b^l| ≤ √3 T, in the same way for |y_a(u) − y_b(u)| in colour 3 and for |y_a(u)|. For k ≤ 2, |y_a − y_b| = |σy_a − σy_b| ≤ |y_a − σy_b| because both heights are ≥ 0. ∎

This is the reason for the construction: covering and distances are inequalities at the 16 corners of the box, without derivatives and without a remainder term.

## 6. The two certificates
**Data of one box.** [boxes.txt](boxes.txt) lists the 1,233 boxes, r₀ r₁ β₀ β₁ φ₂⁰ φ₂¹ φ₃⁰ φ₃¹ and a mesh number n. The complex is half of the 600-cell with every edge cut into n = 6 or 8 parts (about 65,000 or 154,000 tetrahedra). The points y_a^l and the vectors e_q^l are integer multiples of 2⁻²⁴. They are too large to store (25–55 MB per box). [replay.py](replay.py) rebuilds them from 620 numbers per box in [seeds.bin](seeds.bin): four polynomials whose largest value gives the colour of a direction at the centre of the box; the programs in [gen/](gen) triangulate, optimise the points and choose the half-spaces. Nothing in gen/ is trusted. The two checkers read only the data file and the box.

**Inputs.** Both checkers parse nonnegative decimals with at most nine fractional digits as integers in billionths, including box endpoints, width limits and the target. No floating conversion of a decimal is trusted. Put Q=2²⁴. Both check every point component in [−5Q/4,5Q/4] and every normal component in [−Q,Q] **before** squaring. A normal length is tested exactly against Q². Neither verifier calls library trigonometry. The π brackets below follow, for example, by enclosing each arctangent in π=16 arctan(1/5)−4 arctan(1/239) between the alternating sums of 16 and 17 terms (tangent addition proves the identity).

**Certificate 1** ([check1.cpp](check1.cpp)). Use IEEE binary64, round-to-nearest, gradual underflow and no contraction or reassociation. Radius and √3 intervals come from integer bisection on multiples of 2⁻⁴⁷, comparing the squared numerator times 10⁹ to the radicand numerator times 2⁹⁴. Reduce angles in integer degrees scaled by 10⁹ to the nearest quadrant, then use 3.141592653589793<π<3.141592653589794. With |x|≤π/4 the degree-20 cosine and degree-21 sine series have errors ≤1/22!<2⁻⁶⁹ by the alternating-series bound. Add that interval before the quadrant change. Every interval sum, product and positive division steps out by one binary64 neighbour, including the π division and the final contact products. For each radius, √3 and contact component, the program checks that the full enclosure is within ε=2⁻³⁸ of the value subsequently used, with the comparison endpoints rounded **inward**.

Normals are exact dyadics, including their 16-term mean. Put d=|e^l−e^m|² and D²=max|e^l−ē|²; both are ≤4. Replacing the exact contact and radius inputs in the Lemma 3 slack costs ≤3ε for the averaged dot products, ε for the average radius and ≤4ε for the two correction terms, including the minimum radius. The remaining arithmetic costs <10⁻¹¹: every intermediate in these short sums is <64 in magnitude, so each local error is ≤2⁻⁴⁷; the four squared differences for each norm incur at most 4·(2·2⁻⁴⁷) in total (the differences are exact), and taking a maximum does not amplify error. Each of the eight dot-product terms has a subtraction and a multiplication by a number of magnitude ≤1, with at most eight additions, and the two norm errors enter with coefficients ≤1. Even 200 such local errors cost <10⁻¹¹. The program requires slack ≥10⁻⁶+10⁻⁹ and e·P≤−.700000001, so the 10⁻⁹ guard covers both errors and threshold rounding. For the latter dot product the input error is ≤3ε. The squared distances in integer grid units are sums of four squares of differences bounded by 5Q/2, hence <2⁵³ and exactly represented. Comparison with 3T² uses integer cross multiplication. Floating square roots for printed statistics do not decide acceptance.

**Certificate 2** ([check2.rs](check2.rs)). Independent signed fixed-point intervals with G=2⁵⁴. Take 56593902016227522<πG<56593902016227523. Convert each unreduced angle to radians divided by 16 (argument ≤π/8), evaluate cosine through degree 18 and sine through degree 19 by nested integer interval operations, then double the angle four times using the product formulas. The remainders are <1/G since (π/8)²⁰/20!<1/G. Every division uses endpoint floors and ceilings. Integer square roots bracket √(n/10⁹) via floor(G²n/10⁹), splitting G² by quotient and remainder first. Each complete enclosure must lie within **one grid unit** 1/Q of the selected integer multiple of 1/Q.

For Lemma 3 take ē to be the componentwise grid-truncated mean (any centre is allowed) and D² its exact maximum squared deviation. Set s=min s_l. For the signed correction s(d−D²), use the rounded minimum minus one unit for nonnegative d−D², plus one for negative, then round the product down. This is a lower bound, not an approximation needing further slack. The remaining half-space slack can lose at most four units: three from contact components, one from radii. The threshold is **eight units** of 1/Q, not 32. For e·P the integer guard floor(.7Q)+5 exceeds .7Q by more than four units. Squared distances are exact grid integers, compared to floor(2.99820027 Q²). Floating conversions only print statistics.

**Range and degree.** The point and normal prechecks include signed 32-bit extremes, widened before arithmetic. Each grid dot product, difference of squared deviations or doubled half-space comparison fits signed 64 bits: the absolute terms together are <128 Q²; Rust uses signed 128 bits before shifting the correction. The largest centre sum has at most four points (one corner per type in a mixed subset), hence components ≤5Q. The ray components are <2¹⁴. Four-row determinants and their partial expansions are bounded by 24(5Q)⁴<2¹²⁷; the C++ integer separating forms are bounded by 10Q·2¹⁴. C++ skips a tetrahedron only when a linear form vanishing on the ray is strictly one-signed on all its centres. Rust tests the degree by minors. Cross products with decimal denominators and squared-root bounds in C++ are <2¹²⁶; Rust Q54 products are <2¹¹⁶ (the interval components stay below 4G: on the reduced argument the nested factors stay below 2, and each doubling propagates endpoint error at most eightfold plus four units). Angles times the π numerator are <2⁹⁶. Checked counts bound all indices and multiplicities. Rust is built with overflow checks enabled.

**Replay status.** T=0.9997, exactly 3T²=2.99820027. Only the completed R2 replay of every box counts. The old SHA list is a comparison manifest, not evidence of acceptance. The R2 replay is in progress; see §10 for its automatic verdict.

**R2 implementation audit.** Both checkers enforce |y|²≤3T² on every record at each box corner, independently of whether a piece uses it. The exact integer sum of four squared grid components fits in signed 64 bits; C++ scales the comparison in 128 bits, Rust uses the same floored threshold as for pair distances. The C++ piece and temporary arrays are value-initialized, including unused fixed-capacity slots. Input arrays are read in full or rejected before use. The generator's analogous piece record was also zero-initialized. With warnings as errors, the address/undefined sanitizer build passed certificates 75, 76 and 85. MemorySanitizer is unsupported on this target.

## 7. The boxes cover 𝒯
This is a statement about finitely many boxes and the explicit regions of §1. [cover_check.py](cover_check.py) proves it in rational arithmetic, by recursive subdivision of 0.30922 ≤ r ≤ r₁, 0 ≤ β ≤ 25°, 120° ≤ φ₂ ≤ 180°, 240° ≤ φ₃ ≤ 360° (g₁ ≥ 120° and g₃ ≤ 120° in 𝒯): each final cell lies in one box, or one of these conditions fails on the whole cell:
- sin β ≤ 1/3 or 1/√6;
- g₁ ≥ g₂ ≥ g₃;
- the angle condition for g₁, using that sin²β + cos²β cos g increases with β and decreases with g;
- in 𝒯_A for sin β ≥ 13/37: the balance condition for (1/3, 1/3, 1/3) and for (w, (1 − w)/2, (1 − w)/2) in all orders, w in 66 intervals that cover [0.274, 0.34].

Cosines are enclosed by Taylor polynomials with rational bounds for π. Output: 𝒯_B is covered for r ≤ 0.31675, 𝒯_A for r ≤ 0.314.

## 8. Conclusion
Let X be as in the theorem, u ∈ 𝒯 the coordinates of its triple and 𝔅 a box of the list containing u. By §6 and Proposition 6 X ⊂ Ω(u) = ⋃ (Ω(u) ∩ K_k(u)), and X ∩ K_k(u) is compact of diameter ≤ √3 T, that is ≤ 0.9997 in the original units. T is the same for all boxes. For four contacts Lemma 1 provides the triple. ∎

## 9. Points a reader may ask about
- **More than four or five contacts.** Any set of contacts with o in its convex hull contains one of the minimal sets of §1. The other contacts are not used.
- **The fourth contact is not used.** With four contacts its position only guarantees |F| ≤ 1/3. Using its ball as well lowers T (numerically from 0.998 to 0.992 at the regular tetrahedron for r = 0.319), but the parameter space then has six dimensions.
- **Boundaries.** All pieces are closed, and conditions (C3) hold for closed pieces. A point in several K_k may be given to any of them. Weights near 0, merging contacts and the ends of the r-range are inside closed boxes, so T is uniform.
- **Boxes that stick out of 𝒯.** There (C1)–(C5) are still proved, but not needed.
- **Why not beyond 0.31675.** Numerically the best partitions of Ω(u) of this kind reach T = 1 near r = 0.32, at the regular triple (β = 19.5°) and at the isosceles triple with two contact distances at the maximum. See [REST.md](REST.md).

## 10. Replay
From this directory (clang++, rustc, Python ≥3.11, NumPy, zstd):

~~~sh
./run.sh                          # fresh build, 2 shards at nice 15, automatic collector
cat work/r2/VERDICT
python3 collect.py > verified.log # optional repeat after PASS
python3 cover_check.py boxes.txt 0.30922 0.31675 4
python3 cover_check.py boxes.txt 0.30922 0.314 5
python3 design_check.py
python3 controls.py
~~~

[run.sh](run.sh) rebuilds the two generators and checkers; `./run.sh --resume` reuses a pinned build. Do not start a second driver during a run. The acceptance fingerprint covers the two checker binaries and their sources, boxes.txt and seeds.bin, not the generators or replay tooling. Each receipt records this fingerprint, both executable hashes, exits, output and raw and packed certificate hashes. [replay.py](replay.py) checks executable hashes before and after each run. A new certificate is compressed, decompressed and hash-checked before checking. Only after both successful exits, matching endpoints and atomic receipt publication may the file be discarded.

The cache keeps accepted indices divisible by 25 plus the 20 smallest reported margins so far (minimum of the C++ value and the Rust units divided by 2²⁴; ties by index). That is at most 70 accepted files, plus pending inputs. A 12 GiB free-space guard stops new work. [collect.py](collect.py) requires all 1,233 matching receipts, checks the pinned binaries, inputs, exits and endpoints, and verifies both packed and uncompressed hashes for the retained files only. Discarded certificates cannot be independently rehashed without regeneration. After both shards finish, automatic collection writes work/r2/cert.log and the driver writes work/r2/VERDICT. Only PASS confirms completion. The checked-in cert.log is a snapshot.
