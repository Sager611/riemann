# Flexible guard in ℝ⁶: the forced-cone test

Wave 1 reviewed all ten claims (`review/R1_2026-12-09.md`). This file concerns the new rule only. No Lean claim. The adaptive question is unresolved unless explicitly marked otherwise below.

Use the contact coordinates of `REVIEW_REQUEST.md` §1. For a transverse tetrahedral frame the closed four cones are \(D_0,\ldots,D_3\), with \(D_0\) recycled. Fix \(s=5/32\). A low point (\(|b|\le s\)) or a point assigned to \(D_0\) uses its nearest contact. A high point assigned to \(D_j\), \(j>0\), may use either its nearest contact or the dedicated colour \(j\). Distinct palettes. At \(T^2=997/1000\), the reviewed low-point estimate excludes all conflicts involving a low point. Thus a *single* pair can make the Boolean system unsatisfiable only if both are high, forced to contacts, and share a nearest label. For tie-independent falsification it suffices to use two strict \(D_0\) points with the same unique nearest contact.

## 1. Exact six-point obstruction to each prescribed recycled cone

This is a **fixed-cone** obstruction; it does not invert the order of the quantifiers. In tetrahedral coordinates take unit rays \(r_i=-f_i\) for \(i=1,2,3\) of the given cone, where \(f_0,\ldots,f_3\) are the sites. Their pairwise dots are \(-1/3\); positive combinations are strict interior points (their three site-score differences are positive). Put \(t=1/100\), \(u=(r_1+t(r_2+r_3))/|r_1+t(r_2+r_3)|\); let \(v_0=(r_2+r_3+t r_1)/|r_2+r_3+t r_1|\). Then \(u\cdot v_0<-1/2\): the raw dot is \((7t-2-2t^2)/3\), and the squared norms are \(1-4t/3+4t^2/3\) and \(4/3-4t/3+t^2\), whose product is \(<4/3\). For example the raw dot is \(<-16/25\) and \((16/25)^2>1/3\).

Set \(\lambda=(51,49,0,0)/100\), \(\mu=(34,0,33,33)/100\), and \(\delta=\epsilon=0\). The lengths \(h^2=(1-|\lambda|^2)/2=2499/10000\) and \(k^2=(1-|\mu|^2)/2=3333/10000\) exceed \(s^2\). Define \(\gamma=-\lambda\cdot\mu/(2hk)\); it lies in \((-1/2,0)\), since \(\lambda\cdot\mu=1734/10000\) and \((1734)^2<2499\cdot3333\). The normalized segment from \(v_0\) to \(u\) is strictly inside the cone; by continuity some point \(v\) on it satisfies \(u\cdot v=\gamma\). Take \(x=((\lambda-\mathbf1/4)/\sqrt2,hu)\), \(y=((\mu-\mathbf1/4)/\sqrt2,kv)\). They lie on the prescribed sphere by the norm identity, all contact distances are ≤1 by nonnegative coordinates, and their squared separation is \(1-\lambda\cdot\mu-2hk\gamma=1\). The two unique nearest labels are both 1. The contacts plus these two points are admissible and force a conflict in the given frame for every \(T<1\), regardless of ties. Strict memberships persist in an open frame neighbourhood. This neighbourhood depends on the chosen pair; taking the union over rotated copies is not known to preserve admissibility.

For this same six-point set the adaptive rule succeeds: take the site of \(D_0\) to be \(u\); then \(x\) is strict in \(D_0\), while \(y\), having negative dot with \(u\), cannot be in \(D_0\) (largest site score is nonnegative). Give \(y\) its dedicated transverse label, \(x\) its nearest contact, and the contacts their own labels. The only nonsingleton part has squared diameter \(1-51/100\). In particular the fixed-cone proof is not an all-frame failure.

## 2. Restrictions on direct blockers

**Sharp obtuse angle.** Every same-nearest unit pair has \(b\cdot c/(|b||c|)\le-1/(2\sqrt3)\). For proof, let \(A=(\lambda+\delta\mathbf1)/(1+4\delta)\) and \(B=(\mu+\epsilon\mathbf1)/(1+4\epsilon)\), and expand into the common-maximizer prefix mixtures of wave 1. Then \(12(A\cdot B)^2\ge (1-|A|^2)(1-|B|^2)\): for prefix sizes \(a\le a', b\le b'\), the within-mixture prefix dots are \(1/a',1/b'\); the cross dots are at least \(m(i,j)/(ij)\) with \(m(i,j)=\max(1,i+j-4)\). Symmetrize the quartic expansion in \(b,b'\). The coefficient inequality, after multiplication by \(aa'bb'\), is

\[
6[m(a,b)m(a',b')+m(a,b')m(a',b)]-ab(a'-1)(b'-1)\ge0.
\]

Its row minima over \((b,b')\) in lexicographic order \(11,12,13,14,22,23,24,33,34,44\) are \(12,6,8,12,0,0,0,0,6,12\) for \((a,a')\) in that same order. Now \((1+4\delta)^2(1-|A|^2)=2(h^2+4\delta+6\delta^2)\) and similarly for \(B,k,\epsilon\). Cauchy–Schwarz in two coordinates gives

\[
 F\ge \frac{hk+\sqrt{(4\delta+6\delta^2)(4\epsilon+6\epsilon^2)}}{\sqrt3}-4\delta\epsilon \ge hk/\sqrt3,
\]

since \(4d+6d^2\ge(50/3)d^2\) for \(d\in[0,3/8]\). On a unit pair \(2b\cdot c=-F\) and both heights are positive by the low estimate. Equality with ties: \(\lambda,\mu\) uniform on a size-two and size-three set meeting only at the common maximizer, zero deficits, and heights \(1/2,1/\sqrt3\), with the given transverse dot; the contacts and this pair are admissible. This sharper angular inequality alone does not exclude capture in a regular cone (whose actual angular diameter is larger).

**Height restriction.** Define a contact conflict to be a pair at squared distance \(\ge997/1000\) with a common nearest contact (including ties). If \(h,k\le H=7/16\), no such pair can lie in a common **closed** transverse cone. In fact put \(D=\delta+\epsilon\). For \(D\ge1/8\), (2) in wave 1 gives \(F\ge47/192\). For \(D\le1/8\), (3) gives

\[
F\ge (79/128)^2/(5/4)^2-1/64=5841/25600.
\]

Either bound is \(>343/1536+3/1000\). The cone angle bound gives \(-2b\cdot c\le2H^2/\sqrt3<343/1536\), using \(\sqrt3>12/7\). The distance identity gives the claim. Thus any forced-edge obstruction needs at least one direction from the points with \(|b|>7/16\) in every possible recycled cone.

**Four-direction escape.** More generally, let \(U\subset S^2\) be any set of at most four directions hitting the endpoint directions of every high contact conflict, or just of every high contact conflict whose endpoints can share a closed transverse cone. There is a regular recycled cone disjoint from \(U\), hence free of forced edges at the target, even at ties. In particular this holds if the points with \(|b|>7/16\) have at most four distinct directions. If 0 is not interior to \(\operatorname{conv}U\), a separating unit normal \(n\) satisfies \(n\cdot u\le0\) for all \(u\in U\). Otherwise \(U\) is a tetrahedron and the smallest origin barycentric weight \(a_i\) is \(\le1/4\). For the outward unit normal \(n\) of the opposite face, the face level \(d>0\) satisfies \((1-a_i)d=-a_i(n\cdot u_i)\le a_i\), so \(n\cdot u\le d\le1/3\) for all \(u\in U\). In either case make \(n\) the recycled site. Its three unit extreme rays all have dot \(1/3\) with \(n\), so every unit direction in the cone has dot at least \(1/3\), with equality only at those three rays (triangle inequality on the nonnegative ray coordinates). Roll the fan around \(n\) to avoid the finitely many equal-height directions. If \(U\) is empty any frame works for this test.

For arbitrary \(U\), the same proof works if some normal has \(\sup_{u\in U}n\cdot u<1/3\), or if all such dots are \(\le1/3\) with only finitely many equalities. In particular an all-frame direct blocker requires the closure of the convex hull of the normalized directions of height \(>7/16\) to contain the centred ball of radius \(1/3\). This is necessary, not sufficient. Neither the cap criterion nor the four-direction result excludes longer contradictions in the full flexible guard.

## 3. Closed unit-edge dichotomy for the first test

A *closed forced unit edge* is a unit pair whose transverse projections lie in the same closed recycled cone and whose contact maximizer sets intersect. Both heights automatically exceed \(s\) by the reviewed low-point bound. Precisely one of the following alternatives holds:

**Escape.** Every admissible compact \(X\) has a frame without a closed forced unit edge. Then some common \(T_1<1\) suffices to avoid a closed forced edge of distance \(\ge T_1\) in a suitable frame for every admissible set. This only clears the one-edge test, not the other Boolean contradictions. To see it, for a fixed frame take the set of pairs in \(X^2\) in the closed recycled cone with a common contact maximizer and heights \(\ge s\). The constraints are closed (maximizer is a finite union of closed comparisons). If nonempty, its maximum distance is attained. In a unit-edge-free frame it is \(<1\). Choose a relaxed threshold strictly between that maximum and 1 (any positive threshold \(<1\) if there are no pairs). Keeping the same frame, the relaxed bound holds on a Hausdorff neighbourhood: otherwise violating pairs in a sequence converging to \(X\) have a subsequential limit in \(X^2\) with the same closed constraints. The hyperspace of nonempty compact subsets of the fixed compact outer body is compact; the conditions that the contacts belong and diameter is \(\le1\) are closed. A finite subcover and the largest threshold give \(T_1\), which can be increased to at least \(\sqrt{997/1000}\). Bounded nonclosed inputs are handled by closure. This does not assert the explicit working target \(\sqrt{997/1000}\) in general.

**Blocker.** Some admissible compact \(X\) has a closed forced unit edge for every frame. Then for each prescribed \(0<T<1\) there is a finite admissible set defeating **all** frames of the flexible guard at threshold \(T\), regardless of contact or fan ties. Strict edges on the original \(X\) are not needed. Indeed among *all* unit pairs of the outer body with a common nearest contact the minimum of their smaller heights exists by compactness and exceeds \(s\) (low-point bound). Choose \(\rho<1\) sufficiently near one so that \(\rho>T\) and multiplication by \(\rho\) retains high heights on those pairs. Choose \(\epsilon>0\) with

\[
\epsilon<\min\{(1-\rho)R,(1-\rho)(1-R),(1-\rho)/2,(\rho-T)/2\}.
\]

Then \(Y=\{p_i\}\cup(\rho X+\overline B(0,\epsilon))\) is admissible: norms are \(\le\rho R+\epsilon<R\), distances to a contact are \(\le\rho+(1-\rho)R+\epsilon<1\) by convexity of norm, and distances within the thickening are \(\le\rho+2\epsilon<1\). The norm bound applies to the added points, so the contacts are the only support on the minimum sphere. For each frame take its closed pair and one common maximizer \(i\). Move each contracted axial component slightly toward \(p_i\) (add a small positive multiple of \(p_i\)); that makes \(i\) unique. Move each contracted transverse component slightly toward the recycled site (add a small positive multiple), making it strict in the cone; perturbations can be arbitrarily small so heights stay high and each two-component displacement is \(<\epsilon\). The resulting pair belongs to \(Y\), its distance is \(\ge\rho-2\epsilon>T\), and it forces a conflict on an open neighbourhood of the frame. A finite subcover of \(O(3)\) gives the finite witness inside \(Y\), with the contacts included. If the original \(X\) already has strict high unit pairs with unique common nearest in every frame, skip contraction and thickening: the finite witness then uses exact unit pairs.

The alternatives are exhaustive by negation of the closed-edge statement, and incompatible by the finite conclusions. Thus the next all-frame **single-edge** construction may use closed cone memberships and tied barycentric maximizers; checking strictness on the initial compact model would be redundant.

For the positive endpoint, uniform strict \(T<1\) on all finite inputs gives a partition of compact/bounded inputs with part diameters \(\le T\): for a finite \(\varepsilon\)-net include the contacts, partition the net, and thicken parts by \(\varepsilon\), taking a Hausdorff-convergent subsequence of the closed parts as \(\varepsilon\downarrow0\) (pass to a subsequence where the empty-class pattern is fixed). The closed limits cover and may be made disjoint by assigning overlaps. This transfers a seven-part partition, not necessarily the same frame or guard choices at limit ties.

## 4. Clearing the one-edge test is not a sufficient condition in a prescribed frame

**Exact short path.** A three-edge implication chain can fail even when the direct-edge test passes. In the coordinates of a prescribed fan take the sites proportional to \((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)\), recycling the first. Let \(
 u=(0,-1,-t)/\sqrt{1+t^2},\quad v=(0,-t,-1)/\sqrt{1+t^2},
\) where \(0<t<1\) satisfies \(2t/(1+t^2)=1/128\). These are strictly in \(D_1\cap(-D_0)\), by the strict site-score inequalities. Use four added points \(x,y,x_0,y_0\) with transverse components \(2u/5,2v/5,-u/2,-v/2\), respectively. The latter two have axial part zero and are strictly in \(D_0\). For \(x,y\), prescribe the shifted coordinates \(M=\lambda+\delta\mathbf1\) to be \((a,b,0,0)\), \((0,0,a,b)\), with \(a=(11/10+\sqrt{31/200})/2\), \(b=(11/10-\sqrt{31/200})/2\), and \(\delta=1/40\). These are nonnegative and sum to \(1+4\delta\); \(a^2+b^2=273/400=1-2(2/5)^2+4\delta^2\), which gives the stated actual deficit and \(|w_x|^2=|w_y|^2=19/100\). Both contact constraints and norm bound follow. Their unique nearest contacts are 1 and 3.

The shifted-coordinate dot is zero, so \(|x-y|^2=1+4\delta^2-2(2/5)^2/128=1\). The squares \(|x-x_0|^2=|y-y_0|^2=19/100+(2/5+1/2)^2=1\); the other two mixed squares are \(3/5+1/320<1\). Also \(|x_0-y_0|^2=(1-1/128)/2<1\), and distances from either hub to the contacts have square \(5/8\). Thus the contacts plus these four points are admissible. The raw tied hubs can be made strict at any prescribed \(T<1\): contract the four added points and use the slack argument of §3 to add a sufficiently small axial multiple of \(p_1\) to the contracted \(x_0\) and of \(p_3\) to the contracted \(y_0\). Choose contraction \(\rho\) close enough to 1 that all four remain high and the three path distances are \(>T\); keep all transverse directions unchanged. In the prescribed frame both hubs are forced to use their unique nearest labels, forcing \(x,y\) both to use transverse label 1, which is prohibited.

Take the perturbations also sufficiently small that the two nonpath mixed distances and the hub-to-hub distance stay below \(\sqrt{997/1000}\). For these witnesses **no frame** has a closed forced-edge conflict at \(\sqrt{997/1000}\): each far same-nearest high pair is one of the two hub-to-matching-endpoint pairs, and each of those has antipodal transverse directions, which cannot lie in one pointed cone. The two path ends have different nearest labels. This only refutes the inference that clearing the direct-edge test makes *that same frame* satisfiable. In fact a frame with recycled site \((u+v)/|u+v|\) survives at the working target: give \(x,y\) their distinct nearest labels; both hubs are outside \(D_0\) (negative score at its site), so use dedicated labels. Their mutual distance is already below target. The general existential implication is open.

## Replay and scope

```sh
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 \
  UV_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  bash .scratch/memcap.sh 290 20 uv run --no-project --with numpy python -O Borsuk/agents/n6row4/check2.py
```

Checks scalar identities, the 100 prefix coefficients via row minima, and SCC against brute force on 4096 three-vertex formulas. `--mutate` replaces the §1 ray coefficient \(t=1/100\) by \(1/2\) and must reject. Geometry and compactness are paper arguments for fresh review, not supplied by the script.

`grid2.py` is a bounded numerical pilot, not mathematical evidence of an adaptive frame. At denominator 4, use integer `(λ,√2 b)` numerators on the unit sphere in \(\mathbb R^7\), with nonnegative λ summing to 1 after scaling; nonnegative Gram entries are exact admissibility and zero entries give unit chords. For the contact edge screen permit every shared maximizer (stronger than fixing ties); use 128 sign-corrected QR frames. No complete sampled blocker: among 128 compatible cliques, largest failure count 50/128. The targeted `--force-cover` variant stopped after 128 restarts, best 15/128 forced-edges capture (seven pairs). The pilot tests exact unit edges but uses floating cone scores; it does not at any point exhaust the frame space or all admissible sets.
