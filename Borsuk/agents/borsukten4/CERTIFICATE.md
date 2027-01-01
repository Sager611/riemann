# The 25-direction mean-minorant screen

**Proof target.** At a frame Q the directions d are the five simplex vertices pᵢ and the ten normalized differences and ten normalized sums. Pull the support points back by Q⁻¹, and put

    A(d) = Q⁻¹x(Qd) − d/2 = f(d)d + ℓ(d),     f(d) = h(Qd)−1/2.

Here A is even, f odd, ℓ even and tangent, and ℓ is the spherical gradient of f. Indeed opposite support points differ by d in frame coordinates; each is unique, so the support function is differentiable. At each direction the two points are A(d)±d/2. For the circumradius R we have

    |A|² + |f| ≤ R²−1/4.

Let J be the maximum number of cells admitting simultaneous unit chords in B(0,R) whose endpoints and **all recorded support pairs** have mutual distances at most one. Require no compatibility with unrecorded contacts for J; contacts do pin R for the admissibility of A. The true count B≤J≤U (separate-cell envelope). Hence the easier pointwise target for a certificate is Ψ≤w(1−J), with

    w=clip(exp(1+20Σᵢ f(pᵢ)+40 minᵢ f(pᵢ)), 1/20,20).

If EΨ>0 for every body, W follows. Failure for J rules out this particular minorant approach for U as well. It is not a counterexample to W.

## Form I: quadratic contractions

Take a constant c plus linear combinations of all S₅ orbit averages of

    fᵢ,   fᵢ fⱼ,   ℓᵢ·ℓⱼ,   fᵢ(ℓⱼ·dᵢ),   (ℓᵢ·dⱼ)(ℓⱼ·dᵢ),

now indexed by the 25 directions. Reversing a difference changes f and d signs, not ℓ. Omitting zero and duplicate signed orbits leaves 2+11+15+19+11=58 columns, three of which vanish identically. This is not a claim to enumerate every invariant quadratic. A pointwise bound on a domain closed under relabelling can be symmetrized: simultaneous permutation of coordinates and labels preserves J and w. Odd permutations can be realized using a reflected body; the claim is for every body.

For odd k put K(t)=Uₖ(t)/(k+1), the normalized Gegenbauer polynomial in dimension four, and λ=k(k+2). The harmonic Haar row at t=dᵢ·dⱼ, b=1−t² is respectively

    0,   K,   (2+t²)K′−tbK″,   bK′,   b²K″−tbK′.

To verify: normalized Haar covariance of each degree-k harmonic is K times its spherical L² mass, by invariance and the zonal addition theorem. Distinct degrees are orthogonal. Differentiating the kernel tangentially in both arguments u,v gives

    K″(Pᵤv)(Pᵥu)ᵀ + K′ PᵤPᵥ,     Pᵤ=I−uuᵀ.

The trace and contraction against v,u give the two gradient entries; one derivative gives the mixed entry. This includes coincident directions by polynomial evaluation. In particular K′(1)=λ/3. Passage from finite expansions follows in H¹ since f is C¹ and all expectations are bilinear in the field and first derivatives with finite second moments. The first means vanish by averaging f and its gradient. See [independent kernel checks](../helpers/rotmeans/NOTES.md).

Write F for these 58 features and Hₖ for their Haar rows. Require c>0 and Hₖβ≥0 separately at every odd k, sufficient since EΨ=c+Σₖ‖fₖ‖²Hₖβ. This sufficient cone is stronger than merely EΨ>0 on the target radius range. In particular the following obstruction test does not require that artificial spectral masses be realizable by a single body.

**Dual criterion.** Suppose admissible rows i have J≥jᵢ. If nonnegative yᵢ,zₖ satisfy

    Σyᵢ=1,   ΣyᵢFᵢ=ΣzₖHₖ,   Σyᵢ wᵢ(1−jᵢ) ≤ 0,

then c≤Σyᵢ(c+Fᵢβ)≤Σyᵢ wᵢ(1−jᵢ)≤0. Only finitely many k are needed in this witness; no truncation assumption is needed to rule out the full cone.

**Rational form.** Use sum-zero coordinates, D=Peᵢ, eᵢ−eⱼ, P(eᵢ+eⱼ), and d=D/|D|. If A is rational, then ℓ=A−D(A·D)/|D|² is rational. Multiply the five feature types respectively by |Dᵢ|, |Dᵢ||Dⱼ|, 1, |Dᵢ|², |Dᵢ||Dⱼ|. These scalings are constant per orbit. Both the features and Haar rows become rational: K,K″ are odd polynomials, K′ even, t² rational and |Dᵢ||Dⱼ|t=Dᵢ·Dⱼ. Thus strict LP infeasibility can be replayed as a finite rational check once the local witnesses are verified.
### Form I obstruction (submitted for independent review)

There are 49 rows with strictly in-band squared radii and a dual witness at k=1,3,5,7,9,23,25. All weights are strictly positive. Exact rational balance gives **c<−1.79991484**, even for J. No minorant satisfying these 58-column requirements exists.

Geometry and algebra must use **the same** midpoint array and multiplicities. With raw integer five-vectors q, set A=(1−10⁻⁸)Pq/10¹⁴. For each row the checker verifies the following two different extensions of X={A(d)±d/2}:

1. X together with points √r v/|v| for the supplied nonzero integer v has diameter ≤1 and lies in the claimed ball; these v sum to zero. The weights proportional to |v| balance the contacts, so the minimum radius is exactly √r. Adjoin the concentric radius-(1−√r) ball and take a Euclidean completion, which stays inside the same outer ball. Thus X really is the support data of a centred width-one body in the band: its prescribed pairs already expose unit projection differences.
2. X separately admits jᵢ disjointly labelled chord witnesses in the same outer ball: each raw pair is farther than one, with all other distances ≤1. Shorten each segment to unit length by convex interpolation. This preserves the ball, all cross-distance bounds and strict cell membership. This is precisely the J test; it need not respect the **unrecorded** contacts from (1). A certificate explicitly retaining those contacts has not been ruled out.

Solve the rationalized equations for 49 data masses and seven spectral masses. A strictly positive solution matches every column, even dependent ones. An outward bound on the clipped exponential uses the lower weight for jᵢ>1 and upper for jᵢ=0. The sign proves the obstruction; a successful floating LP solve alone would not.

Replay from the repository root with `python3 -B Borsuk/agents/helpers/rotpack/check.py` (standard library; assertions enabled). [Checker and mutations](../helpers/rotpack/check.py), [input conventions](../helpers/rotpack/data.py), [geometry](../helpers/rotpack/geometry.py), [dual](../helpers/rotpack/dual.py), [midpoints](../helpers/rotpack/raw.json), [counts](../helpers/rotpack/inputs.json), [witnesses](../helpers/rotpack/witness.json).

## Form II: zero-mean cubic and quartic lifts

Retain the first cone and add signed orbit averages of exact zero-mean contrasts. The main new family is the 25-site data for G=f², ∇G=2fℓ. Every cross contraction of F=f with G has mean zero: replacing Q by −Q reverses both F and its pulled-back gradient and preserves G and its gradient. For G–G match two-site contractions with identical relative angle, reversing directions with the corresponding signs. Also include single-site equal-mean contrasts of the fourth powers, tangent projections with isotropic means and pairwise scalar products fᵢ³ fⱼ, fᵢ² fⱼ² at matched angles. At a fixed pole the tangent space is three-dimensional: E[(ℓ·v)⁴ | pole]=|ℓ|⁴/5 for unit tangent v. See [the complete feature definitions](../helpers/rotlift/METHOD.md).

**Numerical barrier, not a proof.** On the same 5,376 interior rows, 230 columns give optimal c≈−.81936 even after relaxing to the degree constraints up to 41. The numerical dual uses 169 rows and seven odd degrees (1,3,5,7,9,11,19); minimum masses 5.55·10⁻⁵ and 3.01·10⁻⁷. The 230-column balance residual is <10⁻¹². This is substantial evidence against this enlarged ansatz, not an exact exclusion. [Saved dual](../helpers/rotlift/gg_mixed.json) and [program](../helpers/rotlift/lift.py). No claim that every possible higher-order certificate fails.

## Positive case: the zonal cubic

Let h(u)=1/2+T₃(q·u)/16 for fixed unit q and T₃(t)=4t³−3t. This is a genuine width-one support: in the meridional and transverse directions the curvature radii of the homogeneous extension are (1−T₃(t))/2 and (1−t³)/2 respectively, both nonnegative. It is convex on every line off 0 and also through 0 by the width identity. Its support points are

    x(u) = (1/2−t³/2)u + (12t²−3)q/16,    t=q·u.

Their squared norms are (81−8(T₃(t)−1)²)/256. The contacts at t=1 and t=−1/2 surround zero, so R=9/16. This one profile has a positive axis-polynomial minorant even though the **uniform** contractions above fail.

For the axis q expressed in sum-zero coordinates relative to the simplex frame, write Pⱼ=Σqᵢʲ. The proposed minorant is

    D = −4.69 −11.142483330 P₃ +9.470155073 P₄
        +26.502146701 P₅ +12.084855770 P₃².

The spherical moment tensor gives E P₄=2/5 and E P₃²=3/40. For the latter, pair the six factors: terms with a single cross contraction sum to zero since the sum-zero projector P has zero row sums; the other terms give 6ΣPᵢⱼ³/(4·6·8). All odd means vanish. Thus E D=177048478/40000000000=.00442621195. This proof uses a known body and axis, not an inference reconstructing q for an arbitrary body.

The [integer enclosure](../helpers/rotcubic/cover.cpp) checks D≤C(1−U), hence also ≤C(1−J). Sort the axis coordinates to a tetrahedral chart. For each subcell, Taylor bounds on the polynomial and support values give the number of labels that must be discharged. The local diameter test cuts a simplex in cone coordinates by outer rational halfspaces for B(0,R) and the 50 support-centred unit balls. Bounding the surviving polytope diameter by its vertex distances is valid for each axis in the subcell. If too few labels are discharged, bisect the chart. The reported complete cover has 55,371 nodes, 27,686 leaves and maximum depth 22, using arguments `39 -4690000000`. Independent inspection: [check notes](../helpers/rotcheck/RESULT.md). [Full second replay and exact moment check](../helpers/rotreplay/RESULT.md), same source SHA-256 `9d33f87dc038c5bf890d71e860d167b5f158a9ab71879e6e6873bd7bd30123b5`. An additional instrumented run hit a time limit before completion; neither signed errors nor success inferred from that partial run.

### Midpoint check

A simpler observation settles **true** B on the cubic, without settling the stronger 25-site test. For a unit chord with midpoint m sharing a cone in dimension four,

    1 ≤ |x|²+|y|²+(4/3)|x||y| ≤ (5/3)(|x|²+|y|²),

by the [cone angle lemma](REVOLUTION.md#small-radius-elementary-endpoint). Thus |m|²≥1/20. On the cubic |m|²=(9−8T₃²)/256≤9/256. On the smooth [non-axial example](ASYMMETRIC.md) the unperturbed midpoint has length ≤3·99/1600 and the perturbation adds at most (4·9/16+3)/16000. Both are below threshold. The mixed example on the same page has a strict positive-measure bad event.
