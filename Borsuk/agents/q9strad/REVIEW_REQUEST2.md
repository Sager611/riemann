# Q9 wave 2 — outward tails and two-sided spare-colour gates

**Status:** proof submitted; exact examples replay in `check2.py`. Unrestricted Q9 and the arbitrary-ninth near-max family remain open.

Let V be a unit regular 7-simplex in ℝ⁸. Write (μ,s) for projected barycentrics (Σμᵢ=1) and signed height. Set ℓ=min μᵢ, m=max μᵢ, and \(W=\bigcap_{v\in V}\overline B(v,1)\). Thus W gives ‖μ‖²+2s²≤1+2ℓ, m≤1, and m=1 only at s=0 (wave 1). Distances are d²=‖μ−ν‖²/2+(s−t)².

## 1. Uniform outward-tail extension

Choose a normal with s≥−1/2 on X (one exists if diam X≤1). Let

- T = W∩{s≥1/4}, with **no projection restriction**;
- B = W∩{−1/2≤s≤1/4, ℓ≥−1/32, (1/4−s)²+5 max(0,−ℓ)≤9/16}.

**Claim.** B∪T has a closed nine-cover with a uniform diameter bound strictly below 1. Hence so does any X⊂B∪T, including bounded or compact straddlers. In particular, below the cut it suffices to have ℓ≥0 for s<−3/8 and ℓ≥−1/32 for −3/8≤s<1/4. The older tail restriction ℓ≥−s/3 is not needed under these base hypotheses.

**Tail classification.** For x,y∈T with minima ℓ,k, expanding the dot product after subtracting the minima gives d²≤1+8ℓk−2st. If d²≥1, then ℓk≥st/4≥1/64. If both minima are nonnegative, ℓ,k≤1/8 forces both equal 1/8 and s=t=1/4, hence x=y, a contradiction. Thus both are negative and ℓ+k≤−2√(ℓk)≤−1/4. With w=(μ+ν)/2, summing the unit-ball inequalities gives

    2+2(ℓ+k) ≥ 2‖w‖²+d²+(s+t)² ≥ 1/4+1+1/4.

All inequalities are equalities: s=t=1/4, d²=1, w=𝟙/8, ℓ=k=−1/8. Equality in the dot-product bound gives disjoint supports of μ−ℓ𝟙 and ν−k𝟙. Thus the only ≥1 pairs are c_S,c_{Sᶜ}, where c_S has height 1/4, coordinates 3/8 on a four-set S and −1/8 elsewhere. Conversely these points and unit pairs are in T.

**Cross bound for a moved centre.** Write Bᵢ=B∩{μᵢ=m}; each has diameter ≤D=√(1783/1792) by wave 1's *base-cell estimate*, which does not use a tail assumption. Fix a receiver i, and consider c_S with i∈S. For z=(ν,t)∈Bᵢ write ℓ=min ν, m=max ν. Then

    d(c_S,z)² = 7/16+(1/4−t)²+(‖ν‖²−Σ_{j∈S} νⱼ)/2.

For ℓ<0, use νⱼ²≤(m+ℓ)νⱼ−mℓ and Σ_Sν≥m+3ℓ. The last term is at most (1+4m)(−ℓ)<5(−ℓ). Strictness holds because m=1 forces ν=eᵢ by the unit-ball moment bound (or its equality case), contradicting ℓ<0. The B assumption now gives d²<1. For ℓ≥0, ‖ν‖²≤m≤Σ_Sν and (1/4−t)²≤9/16. Equality d²=1 requires t=−1/2, every positive coordinate equal to m, and exactly one positive coordinate in S (namely i). Its support R has |R|≥2 by W at t=−1/2 (‖ν‖²≤1/2 when a coordinate is zero; the all-positive case cannot meet Σ_Sν=m).

**Non-nearest repair.** For each R⊂{0,…,7} with i∈R and |R|≥2, let y_R=(𝟙_R/|R|,−1/2) and choose k(R)∈R\{i}. Take η=1/1000 so D+2η<1. Remove the open η-balls about these y_R from Bᵢ, leaving Bᵢ′. Add their closed η-ball traces on B to the respective B_{k(R)}. Since y_R∈B_{k(R)}, each enlarged class has diameter ≤D+2η. This permits a genuinely non-nearest label for points near a tie but strictly nearest to i.

By the cross bound, the maximum distance D′ between Bᵢ′ and the finitely many c_S with i∈S is <1 by compactness. For 0<ρ<min(1−D′,(1−√3/2)/2), move the closed ρ-ball traces on T about those c_S to colour i, and remove their open balls from the ninth class T. Two moved centres share i and are at distance ≤√3/2, so colour i has diameter ≤max(D,D′+ρ,√3/2+2ρ)<1. The remaining ninth class is compact and has no complementary unit pair, so has diameter <1. All nine classes cover B∪T and overlaps can be assigned arbitrarily. Bounds depend only on the normalized regions, not on X; the receiver may be chosen using X. ∎

**Exact residual witness.** X=V plus c_S,c_{Sᶜ} at +1/4, y_{\{i,k\}} at −1/2 with i∈S, k∉S, and z=(9999y_{\{i,k\}}+vᵢ)/10000. The first three additions form a unit triangle. The perturbation z is strictly nearest to i and the patch gives it k. The top c points have ℓ=−1/8, outside the old tail condition in the positive orientation and outside the old base condition in the reverse. Both orientations are eligible; the new cover applies. No interpolation from finite unit graphs is used in the proof.

## 2. Exact blocker: bounded-displacement labels with one-sided ninth

**Family.** Pin the eight vertex colours on V. For each x allow every vertex label j with m(x)−μⱼ(x)≤Δ and allow the ninth. Assign arbitrarily using the whole set (in particular, not necessarily nearest). This includes choosing any maximal score after point- and set-dependent perturbations of oscillation ≤Δ. Ask whether the ninth can be confined to either side of V's hyperplane, or to any slab of height span ≤3/4. A 28-point exact residual set refutes both for every **0≤Δ<9/134**, including Δ=1/16.

**Coordinates.** At height +1/4 take c_S,c_{Sᶜ} with S={0,1,2,3}; at height −1/4 take their analogues for A={0,1,4,5}, Aᶜ. For each side and each j, let R be the high four-set containing j in that side's pair. Add a gate on the opposite side with height of magnitude b=26/67, coordinate m=103/335 at j, ℓ=−6/67 on R\{j}, c=161/670 outside R. Include V. Gate gap m−c=9/134, so for Δ<9/134 its only base label is j. The corresponding layer point's base list is R.

**Admissibility and edges.** Gates have Σμ=1 and ‖μ‖²+2b²=292120/448900<1+2ℓ; layer points satisfy W by direct substitution. Same-sign additions lie in a tail as in §1 and hence have distances ≤1. The balanced opposite layer supports intersect in two, giving d²=3/4. A gate is unit to its designated opposite layer point: substitute its q=156920/448900 and Σ_Rμ=13/335 in the cross distance identity above. The other opposite layer point instead uses Σ_{Rᶜ}μ=322/335, giving a strictly smaller distance. For gates of opposite signs, put a=c−ℓ=221/670 and d=m−ℓ=266/670. Their projection difference is a(𝟙_{Rᶜ}−𝟙_{Lᶜ})+d(eⱼ−eₖ) with j∈R,k∈L. The two summands have nonpositive dot product, and |R∩L|=2, so their squared spatial distance is at most 4b²+2a²+d²=438838/448900<1. This covers every pair. The gate on each lower side (relative to either eligible orientation) has s<1/4 and ℓ=−6/67<−1/32, so wave 1 does not apply.

**Forced span.** The top layer pair is unit, so one endpoint must take a base colour j∈R. Its opposite gate is unit to it and can only use j or the ninth; hence it uses the ninth. The bottom pair forces a gate of the other sign into the ninth. Thus its height span is at least 2b=52/67>3/4. Equivalently, any valid labelling with a narrower ninth must send some gate to a vertex label of barycentric deficit ≥9/134. This is a list/rule obstruction, **not** a non-nine-colourable set. Indeed all 16 gates can share the ninth (their mutual distances are <1 by the cross bound and same-sign classification); each layer point takes a high-coordinate label, choosing differently on each complementary pair.

**Smaller discriminator.** `robust()` gives a 16-point variant of the wave-1 blocker with two same-list unit endpoints at heights ±h, h<1/4, unique max separated by 1/14. Either oriented horizontal cut that catches either endpoint catches a whole unit pair at height +1/4 in that orientation. Even Δ=1/16 does not repair it. By contrast the original wave-1 example becomes colourable at Δ=1/16 with a cut. Both permit an unrestricted ninth.

**Endpoint (R2).** At Δ=9/134 the witness needs no ninth colour. Give the four layer points labels 0,4,0,2 in listed order; give each gate any label in Rᶜ∖{0,2,4}, at deficit exactly 9/134. Gates are strictly within unit distance of V and one another, and the two layers sharing 0 have d²=3/4.

**Scope.** Two-sided use of the ninth is forced on this witness only for 0≤Δ<9/134. Unrestricted necessity is not established. Residual after both extensions: a below-cut outward point exceeding the stated allowance in each eligible orientation.
