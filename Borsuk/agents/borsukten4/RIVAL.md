# A rival label cannot tie at both ends

Fix a label i, rival j and a unit chord x,y in a common simplex cell Cᵢ in sum-zero ℝ⁵. Set A=xᵢ−xⱼ, B=yᵢ−yⱼ and let R bound both endpoint norms. Here is an auxiliary tool for the rotation-hull transfer. The [full extremal calculation](../helpers/rotfaces/REVIEW_REQUEST.md) uses only the cone and radius constraints, not prescribed supports.

**Sharp bound.** For R≤1.0001/√3,

    A+B > .12482,      (1−p)A+pB ≥ min(p,1−p)·.12482     (0≤p≤1).

At R=1/√3 the exact lower bound on A+B is (√10−√(14/3))/8. Sharpness means that, given just this cone and ball, all the gap can be on the less heavily weighted endpoint of the second inequality. It does not assert such an orientation is a genuine diameter of a width-one body with specified rings.

## Derivation

Scale by R. Write x/R=−Pu, y/R=−Pv, with nonnegative u,v in ℝ⁵, uᵢ=vᵢ=0, uⱼ=a=A/R, vⱼ=b=B/R. For a+b≤7/25, the exact maximum squared physical distance with those two prescribed gaps is obtained by minimizing h=Pu·Pv over |Pu|,|Pv|≤1. The minimizing pair saturates both norms as proved below, so the distance is 2R²(1−h).

For one block at a time the problem is linear over an ellipsoid intersected with the positive orthant in the three free coordinates; arbitrarily small positive entries are strictly feasible. The norm KKT conditions at a joint minimum are

    (Pv)ₗ+λ(Pu)ₗ≥0,   (Pu)ₗ+ν(Pv)ₗ≥0,

with equality for positive uₗ and vₗ respectively, λ,ν≥0. Write T=Σuₗ, S=Σvₗ. Here T,S sum all coefficients, including the prescribed gap. With p=1 or 2 equal nonzero free entries, fixed gap z and unit norm, the coefficient sum is

    Tₚ(z)=5z/(5−p)+√(5p/(5−p))√(1−(4−p)z²/(5−p)).

Both functions increase over [0,7/25]. Disjoint singleton and doubleton free supports therefore give h≤ab−1/√6<−3/8. Summing the first KKT equation against the free entries yields

    λ(|Pu|²−a(a−T/5)) = −h + a(b−S/5) > 3/8−7/25 >0,

since S/5≤1. Thus λ>0, the first norm is one and λ≤(2/3+49/2500)/(1−(7/25)²)<1 by the [cone angle lemma](REVOLUTION.md#small-radius-elementary-endpoint). Similarly 0<ν<1 and the other norm is one.

A common positive free position would have both centred coefficients zero. Vary that entry by +1 in u and −1 in v to first order. This direction is tangent to both unit spheres even with zeros fixed. Each sphere has nonzero gradient on the positive free support: moving all those entries to zero strictly decreases squared norm to a value <1, hence has strictly negative directional derivative. Therefore the tangent is realized by a feasible smooth curve by the implicit function theorem. Its second-order Lagrangian form is (4/5)(λ+ν−2)<0, impossible at a minimum. An unused free index would violate the first KKT inequality. Thus the supports partition the three free indices into a singleton and doubleton; each support has equal entries by stationarity.

Put F(a,b)=T₁(a)T₂(b)/5−ab. Then −h is the larger of F(a,b) and F(b,a). On a+b=z≤7/25 the second derivative of F(a,z−a) is >.3, using T₁<3/2, T₂<7/3, |T₁″|<1, |T₂″|<4/3 and 0<Tₚ′≤5/(5−p). These bounds follow by substitution at the right endpoint and concavity. Thus the maximum occurs at one end. There F(z,0)≥F(0,z), because after multiplying the difference by 5 the positive linear coefficient exceeds .4 and the negative radical contribution is smaller than z²/4 in magnitude.

The resulting maximum squared distance at total gap L=A+B≤7R/25 is

    2r+√(5rL²/6)+√((2r/3)(r−3L²/4)),     r=R².

It is increasing in L through 7R/25. At the largest permitted R this expression is <1 at L=.12482 and >1 at L=.124822. Hence the lower bound holds for every smaller radius by inclusion. The formula at R=1/√3 follows by substitution. Equality at the exact root uses a=L/R,b=0 and the stated disjoint support pattern, or its swap.

## Better control of displaced labels

For rotation-hull diameter D≤1.0001 put d=D²−1. Use the common transverse correction in [DEFECT §4](DEFECT.md#4-a-criterion-using-support-values-alone), with p=|U|/(|U|+|V|). Its displacement in an individual gap is at most ε(p)=√(2dp(1−p)). If |U|+|V|=0 both endpoints are axial, so a common cell is impossible. The corrected convex combination with weights 1−p,p equals μq on the axis. Choose the sign of q to make μ positive. For a label i that wins at both original ends, each rival gap δ=qᵢ−qⱼ obeys

    h m ≤ (1−p)A+pB ≤ μδ + ε(p),   h=.12482,   m=min(p,1−p).

For the parameter range above, μ>.20 as in [DEFECT §2](DEFECT.md#2-clamp-projected-pairs-to-a-meridian), since the common transverse correction has size ≤√d/2<.008. Hence a rival can beat i at the pole only by

    −δ ≤ 5(√(2dm)−hm) ≤ 5d/(2h).

This is **linear** in D−1, not square-root. For a positive rival gap δ≥g>0 use μ≤R and ε²≤2dm to get

    ε(p)/δ ≤ min(√(d/2)/g, (d+√(d²+2hdRg))/(hg)).

The second expression follows from solving the quadratic and monotonicity in g. Each bound can be applied separately per rival rather than using the smallest gap at the pole.