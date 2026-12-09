# Open3: actual loans and a contact-sector obstruction

**Fresh review requested.** Across the full row, short same-owner clashes inside any 120° b-sector have two flexible endpoints. For sufficiently large W components, their outward loans even survive every rigid neighbour in that sector. But the contact colours alone cannot colour every such sector: 17 exact admissible points give a simultaneous exterior pin obstruction. The actual five-colour extension works on that set; general PLE remains open.

## Setup and inputs

Use `open3b/PLE.md`: finite diameter-≤1 X in B(0,√r), 1521/5000 ≤ r ≤ 1/3, three equal-radius contacts p_i in the plane W enclosing 0, x=(u,b) in W⊕Π. Exterior |b|≤1/4 is frozen to any nearest-contact W label; patch |b|>1/4; far means distance ≥ T=999/1000. Write C(x)=L(x)∩{0,1,2} for the actual contact colours, i.e. subtract frozen colours of all far exterior neighbours. Rigid means |C(x)|=1. L1/L2′: 3,4 always survive, as does each contact within 1/20 of the minimum **squared W-distance** to the contacts. Thus every closed owner survives, a rigid point has a unique owner, and every other score gap at a rigid point is >1/20. In particular the proposed two-list odd cycle is impossible even at one vertex.

Put R=√r, c=1/(2r)−1, M=arccos(−c), ε=1−T². Cyclic contact gaps lie in [2π−2M,M]: each is ≤π by centre containment, ≤M by the contact distances, and their sum is 2π. A closed owner cone is between the adjacent angular bisectors, of span ≤M. The contact triangle cannot degenerate on this row: a segment supporting 0 would require antipodal contacts at distance 2R>1. No contact-weight lower bound is used.

## 1. Small W ⇒ two contact choices (paper proof)

For x of owner i and a=|u_x|≤73/1000, choose its adjacent contact j on the same side of the ray p_i as u_x (either if on the ray or zero). In coordinates at the ray, oriented toward j, u_x=(h,t) with 0≤h,t≤a. The W bearing of an exterior point e frozen to j is in [0,3M/2], by adding the gap i→j and half the next gap; a zero W vector needs no bearing. Hence its second coordinate is ≥−R(3M/2−π). The chord to p_i gives −(u_e)_1≤(1−r−s)/(2R), s=|e|². Since sin M>3/4 on the row, integrating dM/dc=1/√(1−c²) from c=1/2 gives 3M/2−π≤2(c−1/2).

Use |b_e|≤1/4 and |b_x|≤R. Then |x−e|²≤r+s+h(1−r−s)/R+4tR(c−1/2)+R/2. This is nondecreasing in s (h≤R), so take s=r and bound h,t by a. The result is ≤2R²+R/2+a(3/R−8R). The coefficient of a is positive; at a=73/1000 the expression increases over the row (derivative 4R+1/2−a(3/R²+8)>0). Its maximum 2/3+(1/2+73/1000)/√3 is strictly below T². Thus j survives all actual exterior deletions, as does i. `pins.py` checks the rational comparisons. Every rigid point has a>73/1000.

## 2. Rigid endpoints cannot occur in a 120° same-owner clash (paper proof)

For any same-closed-owner pair x,y let a,a′ be W lengths, b,b′ Π lengths, s,s′ squared norms, ω the W angle and φ the Π angle. Use the inherited identity:

    1−|x−y|² = (1+c)(2r−s−s′) + c[(a−a′)²+(b−b′)²]
               + 2aa′(cos ω+c) + 2bb′(cos φ+c).

If far and cos φ≥−1/2−γ, γ=3/10000, then c≤1/2+γ+8ε: when c>1/2+γ all terms are nonnegative and 2bb′>1/8. Thus sin M>σ=107/125. If x is rigid, use the boundary of the owner cone **away from** the W bearing of y, at angular distance θ from x. Then ω≤M−θ and cosω+c≥cos(M−θ)+c≥sin M sin θ. The competitor j across that boundary has gap g=2a|p_i−p_j| sin θ>1/20; the chord |p_i−p_j|≤1. Consequently the W angular term is ≥k a′ for k=σ/20. If a′=0, assign any bearing in the cone; the W inequality is 0≥0. The Π angular term is ≥−2γ/3, and the squared norm term is nonnegative. Hence

    ε+2γ/3 ≥ (a−a′)²/2+k a′ ≥ k a−k²/2 > k·(73/1000)−k²/2 > ε+2γ/3.

Thus a same-owner far pair touching a rigid vertex has cos φ<−5003/10000, with a uniform margin. Inside a 120° contact sector all same-owner far pairs join flexible vertices. Pinning rigid points within each owner's single such sector never deletes another contact-sector point's owner colour: a far pair with that owner would have φ<120°. This does not guarantee an unblocked non-owner choice.

## 3. Large outward loans are safe against rigid blockers in one sector (paper proof)

Suppose a same-owner far pair has φ≤120° and min(a,a′)≥A=3/25. Then c≤1/2+8ε, r≥1/(3+16ε), and every contact chord exceeds 49/50 by the gap lower bound and sin M>σ. For either endpoint x, the same outward boundary estimate gives g≤ε/(Aσ)<1/50, so its outward contact j is available. The bearing θ to that boundary is acute: sin θ≤g/(2a|p_i−p_j|)<σ, whereas sin θ≥sin M on [π/2,M]. On the boundary ray v and inward normal n of cell j, write u_x=d v−f n, 0≤f≤F=1/98, d≥a−F²/A.

If z is rigid of owner j, bearing η from v in its closed cone, its score gap across the opposite boundary is >1/20. The same angle estimate at that opposite boundary yields 2|u_z|(cos η+c)≥k. Since d≥0, the W angular term for x,z is ≥k d−2F|u_z| (use a≥d and sin η≤1). If their b-angle is ≤120°, the Π angular term is nonnegative. Putting a_z=|u_z| and m=2F gives

    1−|x−z|² ≥ (a−a_z)²/2 + k(a−F²/A) − m a_z
             ≥ (k−m)A − kF²/A − m²/2 > ε.

Thus z cannot bar the outward loan. This only protects against rigid blockers at b-angle ≤120°, not across arbitrary separated owner sectors or against non-rigid points fixed to their owners.

## 4. Exact 17-point sector pin (certified by replay)

At r=1/3 let (p₀,p₁,p₂) and (f₀,f₁,f₂) be centred equilateral triples in orthogonal planes with Gram diagonal 1/3 and off-diagonal −1/6. Add the six `PATCH` and eight `EXTRA` integer rows in `pins.py`, in basis (p₀,p₁,f₀,f₁). Before dividing by 10⁸ replace each integer v by ⌊999999v/1000000⌋ (inward rounding with exact postcheck). The squared distance for coordinate differences (a,b,c,d) is (a²−ab+b²+c²−cd+d²)/(3·10¹⁶). All points are distinct, in the prescribed ball, and pairwise distance ≤1. The unit contacts certify diameter one and the minimal ball: their mean squared distance to any centre z is 1/3+|z|². The patch is exactly the six designated points; the other eleven have strict nearest owners and proper frozen colouring. All six patch b-projections have coefficients c>0, d≥0, hence lie in [0,120°) measured from f₀.

Call the six points X,A₁,A₂,Y,B₁,B₂ in file order. Actual lists are full at X,Y and {i,3,4} at A_i,B_i for i=1,2. Far edges include XY, XB₁,XB₂, YA₁,YA₂. Using only contact colours forces X,Y both to 0, contradicting XY. Thus **arbitrary common-sector contact-only colouring fails**, even with full actual contact palettes at both ends of the offending same-owner edge. Removing the first EXTRA point restores contact-only colourability (exact mutation check). All actual lists extend with 3 on the first three and 4 on the last three: the checker tests the full patch graph. This does not refute adaptive rotations, PLE or Open3.

## 5. Remaining amalgamation: a binary loan criterion (conditional)

Choose one labelled half-open 120° fan per owner (choose a closed owner at ties). Designate its sectors R₃,R₄,C, and require each combined reserve class independent in the full patch graph. In each owner's C choose one 60° half; activate only vertices there with a same-owner far neighbour in C. The inherited >118.9° bound puts the two endpoints of every such edge in opposite halves, so every same-owner C edge meets exactly one active vertex. All inactive C vertices take their owners and are mutually proper. Every active point has a non-owner contact choice by §2. Delete choices that meet an inactive T-far vertex using that colour. Each active vertex then has at most two choices. A cross-owner active edge can share only the third contact colour, giving the single clause forbidding both ends to take it. Unit clauses encode singleton choices. This is exact 2-SAT for the stated one-sided borrowing rule with fixed fans; an empty domain is failure. A satisfying choice gives PLE at the original T, without freezing any extra exterior points.

**Missing lemma:** for every admissible X on the row, select the three rotations, reserve labellings and contact halves so that (i) the two shared classes are independent, (ii) no loan domain empties and no loan implication cycle forces both values. §4 shows one cannot infer (ii) merely from flexible endpoints even when the contact sectors coincide. `fans.py` exhausts the simpler owner/3/4 fans on the three inherited exact fixtures (event order is integer determinants modulo 120°); all three have compatible triples. No inference beyond those fixtures.

**Replay:** from repo root export `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1`, then `bash .scratch/memcap.sh 290 30 uv run --no-project --with numpy python -B -O Borsuk/agents/x3list/pins.py`; same for `fans.py`. Neither exact replay uses the numerical optimizer in `pin_pilot.py`. The obstruction is already compact. A uniform finite PLE theorem at this T would extend to compact X by adjoining the contacts and graph-colouring compactness (class diameters ≤T); C1 gives the proper exterior and the low-radius result covers below the row. That uniform inference still needs the missing lemma or another extension argument.
