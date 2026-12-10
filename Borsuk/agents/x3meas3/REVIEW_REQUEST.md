# Open3: a geometric capacity bound for near-120° edges

**Review requested.** At `T=999/1000`, high-angle inputs with bounded profile complexity have positive uniform good measure, even with unbounded bearing multiplicity and unrestricted transverse supports. One profiled endpoint suffices per pair. Exact angular-grid limits need at least 80 profiles in **each** active owner (at the tolerance below). A separate exact calculation gives positive uniform measure on `[163/500,226000/679999]` for the two eight-point shapes. The unrestricted gate remains open.

Use the [fixed owners, frozen exterior and loan-free cutoff](../x3sel/REVIEW_REQUEST2.md). Angles below are in degrees; `L=120°`, `S=ℝ/360ℤ`. Write a patch as `x=(u_x,b_x v(θ_x))` in the contact and transverse planes, with `v` the unit direction. A profile is a closed Euclidean ball of radius `ρ` in the three coordinates `(u_x,b_x)`. It constrains neither the bearing nor the number of vertices. All geometric estimates allow closed depth `b_x≥1/4` and contact ties.

## 1. One profiled endpoint bounds a directed orbit

Suppose an edge `xy` is far, its minor bearing angle is `φ≤L+M`, and `y'` is any vertex with the same owner and profile as `y`. Rotate only the transverse part of `y` to the bearing of `y'`, giving a virtual point `y''`. Then `|y'−y''|≤2ρ` and `|x−y''|≤1+2ρ`. If the minor bearing angle of `x,y'` is `ψ`, subtraction of squared distances gives

\[
 2b_xb_y(\cos\phi-\cos\psi)\le (1+2\rho)^2-T^2.
\]

In particular `ψ<L+γ` if `cos(L+M)−cos(L+γ)>8((1+2ρ)²−T²)`. This uses the cap for the **actual** crossed pair `xy'`; it makes no assumption on `y'` being far or on the W profile of `x`.

Now fix one owner pair, one profile at one end, and one orientation (the signed minor angle from the unprofiled endpoint `x` to the profiled endpoint `y`). Consider the set of `x` bearings of far edges with `L−λ≤φ≤L+M`. Put `w=γ+max(λ,M)<30°`. No two such bearings have minor separation in `[w,L−w]`: order them counterclockwise across that separation; for positive orientation take the earlier source and the later target, and for negative take the later source and earlier target. The directed crossed angle has absolute representative between `w+L−λ≥L+γ` and `L−w+L+M≤360−(L+γ)`. This contradicts the preceding bound. Thus separation `<w` is an equivalence relation (`2w<L−w`); at most three classes, since four separated representatives require four gaps `>L−w>90°`. Each fits a closed arc of length `≤w`: unwrap about a member, then any two of the unwrapped bearings must be `<w` apart. This is the [owner rotation-capacity argument](../xcross/REVIEW_REQUEST3.md#1-whole-row-single-owner-fan) with the new one-sided cross cap.

**Grid corollary.** Take `ρ=1/10000`, `λ=M=0`, `γ=3/2°`. The cosine gap is `>(4/5)(3/2)(3/180)=1/50`, by `sin θ>4/5` on `[120,122]` and `π>3`; the required bound is `0.01919232`. (Use `sin θ≥sin58°>cos36°=(1+√5)/4>4/5`.) Each profile accounts for at most `3(⌊(3/2)/s⌋+1)` sources on a regular grid of spacing `s` for a prescribed directed +120° orbit. All `360/s` sources require `k≥120/(3/2+s)` profiles at the target, even if different witnesses at the same bearing are used. The inverse direction gives the same bound at the other owner when both signed orbits occur, as in the [angular grids](../x3sel9/REVIEW_REQUEST.md#3-all-order-obstruction-in-the-angular-relaxation). A full compact circle orbit requires at least 80 profiles at the target by length. This excludes lifting those grids with uniformly at most 79 profiles per chosen target as mesh goes to zero. No restriction on the number of profiles of an arbitrary geometric owner is claimed.

## 2. Explicit positive good measure

Assume all cross far angles are at least `L−λ`. Choose an ordering of owners, nominal start offsets `a_0<a_1<a_2`, and half-width `h>0`. Require every active pair's offset difference `d=a_j−a_i` to satisfy `d>λ+2h` and `L+d+2h<180°`. Use `M≥max(d+2h)` and the constants of §1. For each active pair select either endpoint owner and cover the types of its far witnesses in `[L−λ,L+d+2h]` by `k_ij` profiles of radius `ρ`. Empty pairs cost zero. Suffice that

\[
 \sum_{ij}3 k_{ij}(w+\lambda+d_{ij}+2h)<240^\circ. \tag{1}
\]

Indeed in a corresponding slot of the two fans, allowing drifts `±h`, the larger-offset owner's bearing must be the higher one: the reverse direction can have separation at most `L−d+2h<L−λ`. For base start `t` and unprofiled bearing `θ`, if the lower-offset owner is unprofiled then a clash requires

`t ∈ [θ−a_j−h−λ, θ−a_i+h]`.

If the higher-offset owner is unprofiled it instead requires

`t ∈ [θ−a_j−L−h, θ−a_i−L+h+λ]`.

These follow by requiring both vertices to fit the enlarged intervals and be at least `L−λ` apart. Each has length `d+λ+2h`. In either case only **one** signed class can clash; apply §1 then enlarge its at most three profile clusters by this length. The resulting union `B⊂S` over all pairs has length bounded by (1). The average number of marked starts among `t,t+L,t+2L` is `|B|/L<2`. Pick a `t` with at most one marked slot. That slot (any slot if none) gets each owner's own contact colour; the other two slots get corresponding reserves. All phase drifts in the product box pass, including closed cross tests. The inherited local purity and actual-list survival finish the finite colouring. The phase box and common reserve exchange have mass `≥(2h/360)^3/4`.

**Concrete constants.** Use `ρ=1/10000`, `λ=h=1/100°`, offsets `0,1/25,2/25` degrees, `M=1/10°`, `γ=8/5°`. The cosine gap exceeds `1/50>0.01919232`; the per-profile charge is at most `3·1.81°`. Thus `Σk_ij≤44` suffices throughout `[773/2500,226000/679999]`. With only one active pair, use offset difference `1/25°`, `M=3/50°`, `γ=3/2°`; the gap strictly exceeds `0.0192>0.01919232`, the per-profile charge is `3·1.63°`, and `k_ij≤49` suffices. The isolated owner's phase and sign are free, giving mass at least `1/648000000` in this case.

The uniform measure bound survives Hausdorff closure by the [padded-arc continuity lemma](../x3meas2/REVIEW_REQUEST.md#2-padding-and-equal-cost-exact-grid-compression). The same geometric proof works directly for compact lifted relations with those profile hypotheses. For compact partitions, fix owners and exterior labels, adjoin the supporting contacts to all finite samples, and apply colour compactness at `T<1`; class diameters are at most `T`, without requiring limiting fans.

## 3. Positive measure for the two eight-point shapes from 163/500

For two disjoint matched far edges through 90° whose first endpoints share an owner and whose second endpoints share another, a transverse crossed angle of at least 150° is impossible on `[163/500,226000/679999]`. `cube_cut.py` changes the left radius endpoint of the [reviewed signed-deficit verifier](../x3sel6/REVIEW_REQUEST.md#1-two-geometric-bounds); the feasibility, saturation and separation lemmas used there are valid for this whole band and at closed depth (the moderate-endpoint bounds and saturation were established for the entire row). Both children are closed, all arithmetic for acceptance is outward dyadic, and 68,575 nodes separate. No extra hypothesis of the shorter cross being far is used. The [lower four-point fixture](MINIMAL_FAILURES.md#the-unconditional-lower-turn-is-false) precludes a full-band extension of this cut.

Apply the [blocking-cube classification](../x3sel8/REVIEW_REQUEST.md#2-exact-template-for-a-blocking-cube) and the [paired cut](../x3meas2/REVIEW_REQUEST2.md#2-apply-the-cut-to-the-cube-templates). If `p,q≥30°`, the paired cut excludes the lift. If `p<30°`, set `a=s+p<90°`: the required matches `α₀β₁,α₁β₂` have angles `a,120−q≤a`, and crossed `α₀β₂` has angle `240−a≥150°`; apply the extended cut. If `q<30°`, instead use `α₁β₀,α₀β₃` through `s+q≤90°`, with crossed `α₁β₃` at `240−s−q≥150°`. Thus neither `(0,4,4)` nor `(2,2,4)` blocks in this band.

For these two shapes the measure bound holds **uniformly on the geometric compact closure**, not merely as half-open existence per finite input. For any converging sequence of relations with one of these two labelled shapes, fix the contact planes, take convergent coordinates and take a subsequence with fixed labelled far incidences. Edges survive the closed depth, owner, `T` and cap inequalities (extra equality edges are not needed). Contacts cannot degenerate for `r>1/4`. The strict `>60°` envelope on this band applies at closed depth; triangle-freeness follows from `3r<T²`. The angular classification tests labelled ties as well as distinct bearings, so it applies to the fixed far incidences on the limiting entries. Any cube it finds still admits the same witnessed-edge exclusions. Hence a half-open fan passes on the finite limiting relation. Shift each start slightly backwards to avoid its finitely many events while preserving assignments; the resulting fan passes the **closed** test. Compactness and measure continuity give the positive minimum. This claim is only for the stated sizes and band.

## 4. Residual gate

For a compact relation with floor `≥120°`, a zero-good limit has the following necessary cycle cover. At each common base `t` and each slot, draw `i→j` when the relation contains `i` on its lower boundary and `j` on its upper boundary. For **every** choice of two slots the union digraph must have a directed cycle. Otherwise choose offsets with `a_i>a_j` on its arcs, and make the two slots reserves. For arbitrarily small positive displacements `εa_i`, any obstructing pair would have a subsequential limiting pair at the two boundaries of one reserve slot, since its bearing separation is `≥L`. Its arc `i→j` instead gives maximum separation `L+ε(a_j−a_i)<L` for that pair, contradiction. A closed pass has positive measure. For one active pair this forces each signed 120° orbit to occur in at least two of three slots at every base (signed start-set length at least 240°). Thus a single active pair with floor `≥120°` and at most 53 profiles at one owner has positive uniform (non-explicit) measure: each signed start-set has length `≤53·4.5°<240°` by §1. Require the profiles to cover the active endpoints (or all endpoints in a fixed neighbourhood of 120°), so a compact limit retains witnesses and profiles by subsequences. The cycle cover is a necessary test, not a characterization when widely separated phases are allowed.

The remaining missing lemma is a **profile-free** geometric obstruction to those pervasive directed cycles, or an adaptive repair despite them; (1) supplies neither for arbitrary profiles. Angles below the high-angle band also remain open in general. The angular-grid pilot and the failed extension to `161/500` are not geometric exclusions; [controls and replay](MINIMAL_FAILURES.md).
