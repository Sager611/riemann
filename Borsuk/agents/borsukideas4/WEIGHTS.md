# 3 · Maximizing summed support can force two bad cells

**Proof for review.** For the unit regular simplex vertices vᵢ∈ℝ⁴ define S(Q)=Σh_K(Qvᵢ), support function h_K(u)=max x·u, and B(Q) the number of closed winner cones containing a diameter. We construct a width-one K of squared circumradius .3136 for which **every maximizer has B≥2**, and so does a neighbourhood of the maximizers. Consequently exp(λS) weighting fails for all sufficiently large λ. This is not a counterexample to moderate weighting.

In sum-zero coordinates take vᵢ=Peᵢ/√.8, i=0,…,4, with P orthogonal projection. For a two-set A put u_A=−P1_A/√1.2. Take five tips .56vᵢ and the two pairs

    (t u₀₁, s u₂₃),      (t u₀₂, s u₁₄),
    s=.546,    t=√(1−5s²/9)−2s/3.

Here .546<t<.55 and each pair is a unit chord by the dot −2/3 for disjoint blocks. The only other disjoint combination is the short–short pair, strictly shorter. Intersecting blocks have positive dot. Tip–tip squared distances are .56²·5/2; all tip–endpoint distances squared are ≤.56²+.55²+2·.56·.55√(3/8)<1.

Perturb both directions of the first pair slightly toward v₄, both of the second toward v₃, normalizing each. Keep s and solve for t by the positive root of the unit-distance quadratic, separately per pair. All strict inequalities persist. These directions now have unique winners, respectively 4 and 3. Denote the resulting nine points by F.

To keep the tips the **only** contacts, for each unit direction u add −ρ(u)u where

    ρ(u)=min(.45, min_{x∈F} [√((u·x)²+1−|x|²)−u·x]).

All added points are mutually at distance ≤.9 and within one of every x∈F. Moreover ρ(u)≥.44, with equality only at a tip direction. In any maximal diameter-one extension, hence a constant-width body K, a point tu on a ray satisfies t≤1−ρ(u). Thus .56 is the outer radius, with exactly those five contacts, which span the origin positively.

Now S≤5·.56 with equality precisely for rotations permuting the five vertices. At each such rotation both unit chords still have unique winners in distinct cells. By continuity they persist on an open neighbourhood. Outside it S has a strict gap below its maximum by compactness, so the normalized exp(λS) mass there tends to zero (compare with any smaller-gap open superlevel). Hence liminf E[B]≥2.

**Numerical comparison.** [weighted.py](weighted.py) counts cells containing a pair of distance ≥.9999 in a common 512-frame panel. It also reports effective sample size for λ=20 and a clipped tilt min(10,max(.1,exp(20(S−2.5)))). These are finite samples, not estimates of the continuum extremum.
At 512 frames over 15 generated clouds and the 185 stored 8192-point profiles the largest empirical means were .82227 plain, 1.47492 at −20, .39326 at +20 and .51306 clipped. At 4096 frames on the 15 generated clouds plus one stored profile, the corresponding maxima were .79565, 1.31555, .23472 and .45080. Reproduce from here using NumPy and SciPy with `python3 -B weighted.py 512 1` and `python3 -B weighted.py 4096 999`. Columns: sample, count, qualifying pairs, six-bin histogram, unweighted/negative/positive means, positive effective sample size, clipped mean. High support tilts can be sample-poor; e.g., positive tilt uses only ~129 effective frames on the fine .366 opposite sample. These clouds are discrete, not full support functions of their completions.

Additional test, 2026-12-31: `python3 -B weighted.py 512 fixtures` on 29 lift, 21 cap and 8 arc blockers gave worst clipped means .04535, .06393 and .01672 respectively; raw maxima .13281, .08008 and .09570. No sample approached 1. Only the finite blocker points were scored, not their completions.

**Finite panel observation.** For N prescribed frames, any failure of the strict weighted inequality on a compact support body has a ≤15N-point witness: retain one support maximizer per vertex and one diameter per bad cell. All support sums and bad-cell counts are unchanged. Add ≤5 minimal contacts to preserve the enclosing ball. For a fixed finite panel, the stronger claim on all compatible point sets (not necessarily complete) could thus be tested by finite label enumeration plus real polynomial feasibility if the exponential is replaced by a rational weight. The converse to the reduction is not automatic: completing the retained points can change the support sums. There is no panel or tractability guarantee here.
