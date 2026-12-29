# A finite margin for the endpoint theorem — proof for review

Use diameter √3 and the notation and geometry of [CLOSED](../borsukhalf4/CLOSED.md), [REDUCTION](../borsukhalf4/REDUCTION.md), including the independently checked closed (OSI) table. This is a quantitative extraction, not a practical size estimate. We specify the number by **finite recursions on integers and real algebraic numbers**. No search over input sets, no unspecified choice of a small number and no limit is part of the definition. See §5 for the final formula.

## 1. Conventions for finite tests

Use cap radii in ordinary Euclidean length. Call an edge bad at tolerance h if Q=3−distance²≤h. We may work on finite admissible X by compactness of graph colouring for the strict inequality Q<h. All auxiliary points must satisfy the closed Ω constraints. All points *of a given input* are pairwise compatible (Q≥0). Write b for transverse projection, r(x)=|b|, a_l=1−|x−p_l|²/3, τ_l=Σ_{j≠l}a_j and δ=Σa_j−1.

**Finite modulus operator.** For a specified finite semialgebraic bad test F(v), with algebraic constants, put
> D(F)=min(1,inf({0<v≤1:F(v)}∪{1}))/2.

This is an algebraic-number operation: eliminate the real quantifiers, isolate all real roots of the resulting univariate polynomials on [0,1], and take half the left end of the first true cell (isolated roots included; include 1). In particular no need to find an unknown termination time. Every use below proves D>0. Statements like “enforce for all errors ≤v” mean include those errors as quantified variables in the bad test. Scale thresholds may always be decreased. A Euclidean direction is a unit vector, rotations and short closed arc membership use products and determinants; fixed rational multiples of π have algebraic sines and cosines. No variable trigonometric operation is needed.

For caps of radii d_l put outside points at distance **≥** d_l from all contacts, inside points at distance **≤** d_l from their contact. In both cap rules in CLOSED §§1,3 the following finite reductions suffice. They apply also to arbitrary finite lists drawn from a set, and to limiting lists. Pairs in one cap cannot be bad at h≤1 when d_l≤1/4. Exclude bad pairs of outside points with b·b′≥0 by D on this two-point test (fixed positive radii): impossible at h=0 by (A). This also handles b=0. Following the colour assignments, the gapped rule can then fail only by (α),(β),(γ) of CLOSED §1 and the empty rule only by (J),(P) of CLOSED §3 with each edge bad instead of unit. Use the actual cap partners as variables. Impose the closures of arc constraints (allow b=0). Each individual colour failure uses at most six points and the contacts. Require all indicated points in arc classes to be outside all caps; closures of constraints allow ties. This distinction matters because (A) at a contact would not give strict transverse separation.

## 2. Two almost empty contacts: finite path test E(c)

Here 0<c≤1/16. We produce E(c)>0 such that either X colours at tolerance E(c) or for some l=i,k there is a point
> r(x)≥E(c),   τ_l(x)<c r(x).

We give all three finite moduli. They replace the order of the two limits in CLOSED §3. All nets of the phase circle below use the equally spaced N roots of unity and the tolerance parameter for their fineness is 1/N (chord error ≤7/N). Write v(s) for the corresponding unit vector.

### 2a. A finite incompatible table

A record consists of a phase, unit bearing vectors of x,w,y in their respective arcs A₁,A₄,A₂, and
> P, m, H=1/(1+R), p,q,e, p′,q′,e′.

Here η is the opposite of the y bearing and ω+90 is the opposite of the w bearing. We use letters e,e′ for the two scalar coefficients ε,ε′. Require:
- 0≤m≤1/2, 0≤H≤1, (1−2m)(1−H)=H(3|P|²+2m−m²), c/4≤|P|≤1/(2c), P points along x's bearing;
- both triples are nonnegative, p+q,p′+q′≥c, e≤p+q, e′≤p′+q′, p≥c/2, and all components ≤B=100/c⁴;
- 2P·v(η)≥p+em, 2P·v(ω+90)≥p′+e′m; also
> H(2P·v(ω+90)−p′−e′m)=q′(1−H).

These are the **local** tests. The **cross** tests from record a to record b at error v are
> 2P_b·v(η_a)≤p_a+e_a m_b+v,
> 2P_b·v(ω_a+90)≤p′_a+q′_a R_b+e′_a m_b+v   when H_b>0,
> 2(P_b−P_a)·v(ω_a+90)≤e′_a(m_b−m_a)   when H_b≥H_a.

Require H>0 and q≤v before taking limits. The last inequality uses subtraction within one row; it stays meaningful even if both R's diverge.

Choose a record of largest H as base. For **each** row of the [checked table](../borsukhalf4/table.txt) require one further record per direction β in that row, whose phase vector is within distance v of the rotation by −β of the base x bearing. Impose all ordered cross tests including self. Let d=D(existence of this finite array). All row directions in the table have rational direction vectors: the first two integers of each triple give tan(β/2) as their ratio. Order cells by centre angles 0°,10°,…,350°, with the left endpoint included and the right excluded. Angular positions modulo 360° used in these finite tests are unit vectors. 

**Why d>0.** Otherwise take limits of the bounded arrays as v→0. Pick the row certified for the limiting μ_base=1+m_base. The Y inequalities and equality at self are exact because q→0. For W we have equality at self if H>0 and an inequality ≥ otherwise. In the latter case q′=0 by the local equation. In either case the dot product at self is strictly positive by p′+q′≥c, R≥3|P|²>0 (or p′≥c). Hence the phase arcs have the strict endpoint properties of REDUCTION Lemma 4. We need only the records at the finitely many indicated directions, and we can reuse a previous record on its arc as in REDUCTION §4. In particular persistence is exact. The base has least R (allow ∞) among all records.

For clarity, these are **all** the comparisons used by REDUCTION §§4–5:
- Lemma 5 follows from Y with e/p∈[0,1]. This gives (T1), (F), and the projection comparisons in (A),(B).
- For a bound t with m_t≥m_base the last cross test with b=base holds along the sequence by the original base choice, even if both H tend to zero. It gives (T2) by Lemma 6. If m_t<m_base then H_t>0, H_base≥H_t and (T3) uses W only at finite R.
- The last clause of (A) is needed only when m_c<m_t (here c denotes the earlier record in that lemma). Then H_c>0. If H_t>0 all three H are positive, and the original proof applies. Otherwise q′_t=0, W at c and the local lower bound at t give 2(P_c−P_t)·v(ω_t+90)≤e′_t(m_c−m_t)≤0. Apply Lemma 6 and ν_t≥0, as in CLOSED §3.

Thus the closed OSI contradiction of REDUCTION Theorem 9 applies. No phase net convergence of the entire set of paths is assumed.

### 2b. Finite list of ordinary paths

Take N=ceil(10/d). An ordinary path row has one record for each of the N phases, all local tests with H>0, and, for all ordered pairs of records (also between rows), impose (y),(w) of CLOSED §3 **exactly**, including equality at self: the Y right side is now p+qR_b+em_b. Attach an underlying x∈Tᵢ with distances ≥ρ to pⱼ,pₖ and the exact coordinates P,m,H of REDUCTION. Require q≤2ρ. For fixed ρ, R is bounded above by
> U(ρ)=1+max R(x) on Ω∩Tᵢ at distances ≥ρ from pⱼ,pₖ

(use max 0 on the empty set). This is finite by Lemma 2 and is an algebraic operation by elimination.

Set l=d/(100B), M=1+(2+ceil(2B/l))^(20N). Use M rows with ρ₁=min(c/16,d/4), ρ_{j+1}=min(ρ_j/2,d/(20U(ρ_j))). Such a list cannot exist. Two rows agree within l coordinatewise in every record by the box principle. Take the earlier row. Its W tests and subtracted W comparisons are already exact within the row. For Y compare the later source to the earlier target. The term q_later R_earlier is ≤d/10 and replacing the source coefficients and direction changes the inequality by ≤(2+4B)l. Thus its cross tests hold at error d. Choosing the largest H in the earlier row and taking nearest phases for the table now contradicts §2a. 

**Important distinction:** W is always used *within* the earlier row, not transferred by continuity through a term with unbounded R. Only Y requires this duplication.


### 2c. Producing the list from failure of the colourings

All M radii and N phases are now fixed. Use raw data for an entire list: at each entry store x∈Ω∩Tᵢ separated from pⱼ,pₖ by the corresponding ρ, three unit bearings, and two triples (p,q,e),(p′,q′,e′). Demand b_x equals r(x) times the stored bearing, and the same closed phase sectors as above. Write Z=3x_j−δ_x and use P,m,R from REDUCTION Lemma 2. Require
- τₖ(x)≥c r(x), nonnegative triples, e≤p+q, e′≤p′+q′, p+q,p′+q′≥c, q≤2ρ;
- at self the two inequalities 2P·v(η)≥p+qR+em and 2P·v(ω+90)≥p′+q′R+e′m.

The modulus d₁ is D on the following test: two such lists agree coordinatewise within v, and **every source in the first** satisfies (y),(w) as upper bounds on **every target in the second**, including corresponding entries. As v→0 both lists have a common limiting list: x stays away from all contacts, so Z and x_j,x_k stay positive and R stays positive and bounded. The self lower bounds bound both triples and imply |P|≥c/4, while x_j≥c r(x) and x_j>δ give |P|≤1/(2c). Hence R≥3c²/16, so the triple bounds B follow too. In the limit equality holds at self, yielding exactly the impossible list in §2b. This proves d₁>0.

Take J=1+(2+ceil(2B/d₁))^(20MN). For the final finite test use positive variable v≤min ρ_j and J lists of actual failure witnesses. In list h=1,…,J use radius b_h=v^(3^h) at i and the listed ρ at j,k. For every entry demand one of:
1. a bad outside pair with transverse dot nonnegative;
2. (J) or either form of (P) in CLOSED §3.

For now demand **unit** edges and τ_l≥c r for all participating points for l=i,k. Require compatibility of the union of all lists. Put d₂ equal to D of this test, capped at half the least ρ.

To see d₂>0, suppose v→0. Type 1 is impossible by (A) at every positive radius. By the partner inequalities in CLOSED §3, (J) and the short form of (P) force τᵢ(y) or τₖ(x) below c times the corresponding r. Thus each entry has the path w–x–y. Pass to subsequences across the finite lists. Each x tends to a non-contact in Tᵢ, since x_i≤2b_h r(x) and the other radii are fixed. For z=y,w put
> (p,q,e)=(z_j,z_k,z_j+z_k−δ_z)/r(z),

using primes for w. All these r(z) are positive. As in CLOSED, min(x_j,x_k)(p+q)≤r(x) by (A), so the triples are bounded. Further p+q≥c, q≤2ρ for y, and the self lower inequalities hold in the limit since dropping 3x_i z_i from Q(x,z)=0 leaves a nonpositive expression. Thus each limiting list meets the raw requirements; in particular each component is bounded by B.

The essential cross check is **from an earlier list h to any later h′**. Since z lies outside the i cap,
> b_h²≤3τᵢ(z)=3(p+q)r(z).
Consequently x_i(later)/r(z)=O(b_{h′}/b_h²)→0. Dividing Q(x(later),z)≥0 by r(z) and taking limits gives both required upper inequalities. Two limiting lists agree within d₁ by pigeonhole in [−B,B]^(20MN), contradicting its definition. This proves d₂>0.

Finally set v=d₂ and take **E(c)** to be D on the same witness test with variable error h in place of exact unit edges (0≤Q≤h) and relax τ_l≥c r to τ_l≥c r−h. These are closed constraints on a fixed compact space; their exact limit is impossible. Thus E(c)>0. Absence of the point in §2 gives the relaxed inequalities everywhere at h=E(c), and a failure of all the indicated colourings would supply the forbidden witnesses. This proves §2.


## 3. A finite gap test G(c,z)

Use 36 half-open bearing cells of width 10°, numbered by their centres (multiples of 10°). For 0<c≤1/16 set ρ=c/16. On Ω∩Tᵢ with distances ≥ρ to pⱼ,pₖ let m₀ be the minimum of min(x_j,x_k), or 1 for the empty set. It is positive by Lemma 2. Put
> a(c)=c m₀/1000.

Suppose a witness q has r(q)≥z>0, τᵢ(q)≤a(c) r(q) and is in cell θ. Take σ=θ−110°, A₂=[σ,σ+90°], A₁=[σ−90°,σ]. Every A₁ bearing has dot product ≤−1/5 with the witness direction. A₂ meets only cells with centres 20° through 110° behind θ.

We claim G(c,z)>0 can be chosen so either the gapped rule works at that tolerance or there is a point in A₂ with
> r≥G(c,z),   τᵢ<c r.

Define b to be D on existence of a (β) or (γ) configuration from §1, with exact unit edges, cap radius v≤ρ at i, ρ at j,k, and the witness q (closed cell, all points compatible). Impose τᵢ(y)≥c r(y) on the A₂ point of (γ). Take the union over all 36 choices of θ. Cap b at ρ/2. Indeed as v→0 the x in A₁ tends to Tᵢ away from j,k. Dividing Q(x,q)≥0 at the limit by r(q) gives (2/5)r(x)≤3a(c), hence r(x)<c m₀/2. But in (β), x_j/2≤r(x) by (A); in (γ), min(x_j,x_k)c≤r(x) even **before** the limit by (A), as r(y)>0 for a non-contact unit pair. This proves positivity.

Fix the radii b,ρ,ρ. Define G by D on existence of a failure witness of §1 at tolerance h, with q as above and τᵢ(y)≥c r(y)−h for any indicated A₂ point in (α),(γ). If h tends to zero this is impossible by the choice of b, (A) for the outside pair, and 0<τᵢ(y)≤4ρ r(y) for (α). Absence of the claimed A₂ point supplies the relaxed constraint at h=G, proving the claim.

## 4. A finite density test

For a fixed list of positive query values t we ask for positive lower bounds w(t) on x_i,x_k whenever r(x)≥t. It suffices that, for each queried contact l=i,k, every bearing has a witness q within 70° of its opposite with r(q)≥z>0, τ_l(q)≤(t/16)r(q). Indeed
> 0≤Q(x,q)≤3x_l+3τ_l(q)−2 cos(70°)t r(q)

gives w(t)=tz/10. Apply this calculation at t/2 instead, requiring τ_l(q)≤(t/32)r(q) and giving **w(t)=tz/20** on r≥t/2. This buffered version is used throughout the construction. Use the same z for the two contacts at a given query. The witness requirement concerns the opposite of the bearing of x, not of its planar projection.

Use CLOSED §2 with r₀=1/10, ν₁=r₀²/6 and Δ=180°/1300. Query first t=β₁=1/20. Set β₂=(ν₁/2)min(β₁,r₀²/12,w(β₁)). Query β₂; put u₀=w(β₂)/2. Query u₀,u₁,…,u_{L−1}, using u_{n+1}=w(u_n)/2, L=20·1301·650. The values decrease strictly. Set u=u_L.

Let H be the minimum of u² sin Δ/2 and the following D on pairs in Ω. Require compatibility and Q≤h. Impose on both points all implications r≥t ⇒ x_i,x_k≥w(t), using their **closed strengthening for limits** as follows: at an equality r=t a limit of points with r<t may lose the bound. By the buffered version we may instead impose r≤t/2 or x_i,x_k≥w(t). This is closed and suffices at r≥t. The bad test is a violation of one of:
- b·b′<0 for both lengths ≥u;
- the partner conclusions r(y)>u₀ and r(y)>u_{n+1} of (U1) at β₂ and u_n for n<L;
- y_j<2β₁ r(y) for the partners in (U2) and in (U3) with h-index i or k, when r(y)≥u;
- a partner in (U3) lies strictly inside the designated ball, and for h-index j its transverse length is <β₁;
- no edge inside one B_l.

Use the closed antecedents in CLOSED, distance ≥r₀ for outside, and every possible smallest index in a tie. These violations are closed. At h=0 the proof of (U1)–(U3) and (A) excludes them (the proof even gives distance ≤r₀/2 in (U3)). Thus H>0. These are precisely the pair estimates used for the finite shell construction of CLOSED §2, including Q≤u² sin Δ in (2). The up/down-chain exclusion and 1301-type pigeonhole proof there need no limiting argument thereafter, and give the claimed colouring at H.


## 5. One number for all X

The following recursion is independent of X. Let C=2^108, n=2(L+2)+4. Define m₀=1, m_{j+1}=1+C m_j (these m's are integers, unrelated to §3), m=m_{Cn+1}. A colouring of the edges of a complete graph on m vertices with C colours has a monochromatic n-set: repeatedly retain the largest one-colour neighbourhood of the chosen vertex among the remaining vertices; among Cn+1 chosen vertices at least n have the same forward colour.

Start d₁=10⁻⁶, t₁=β₁. For b=1,…,m−1 let
> t_{b+1}=t_b d_b/10⁹,
>
> d_{b+1}=min(d_b/2, t_{b+1}/64, E(d_b)/2, a(d_b)/2, min_{1≤a<b} G(d_a,d_b)/2).

Omit empty minima. Use minima over all permutations of contact names if necessary. Build a finite list of positive numbers:
1. 1/100;
2. all E(d_a) and all G(d_a,d_b) with a<b;
3. all H of §4 using z's from every increasing subsequence of L+2 indices in 1,…,m (in index order).

Let h_* be the least of the list. Our explicit constants are
> **T₀=√(1−h_*/3),     η=h_*/100**.

In particular T₀ is a specified algebraic number, not an assertion that some successful stage of an unbounded enumeration exists. It is not evaluated in decimal. A rational-only output is obtained by taking b=1+⌈−log₂(h_*)⌉ and reporting 1−2^(−b)/6 and 2^(−b)/100 respectively. Computing b uses only integer bit lengths and comparisons: if an isolating integral polynomial for h_* has nonzero constant coefficient after stripping factors of X and sum of absolute coefficients V, then h_*≥1/V by the triangle inequality at this root in (0,1). Thus only exponents up to 2+bitlength(V) need be compared.

*Proof.* Colour an index pair a<b by 108 bits: for each contact and cell, whether X contains a point q of that bearing cell with r(q)≥d_b and τ_l(q)<d_a r(q). Pass to n homogeneous indices. Read the resulting 36 bits per contact as a cyclic set of occupied centres.
- Two empty contacts: apply §2 with the first two indices, since d_b≤E(d_a).
- A nonempty set has a gap between successive occupied centres **greater than 110°**, counting a singleton as a gap of 360°: take four homogeneous indices a<b<f<g and let θ be the centre after the gap. A witness from (b,f) meets §3 with c=d_a, z=d_f. The open requirement of that section on A₂ is impossible by (a,g), since all cells 20° through 110° behind θ are unoccupied and d_g≤G(d_a,d_f).
- Otherwise at least two contacts have maximum centre gap ≤110°. Each direction is within 55° of some occupied centre for each of these contacts, hence has a witness within 60°. Use successive disjoint pairs of homogeneous indices (a,b) for the queries, with z=d_b. At a query with argument t, d_a≤t/32: initially clear, and each new query is at least t d_b/10⁹ by the constants of §4 (including the special β₂ step). Hence the lower envelope t_a used in the recursion is valid by induction. This supplies all witnesses for §4, with room in the angular and radial tolerances.

At tolerance h_* this gives a five-colouring with no edge Q≤h_* for finite inputs. On arbitrary inputs the graph with edges Q<h_* has a five-colouring, proving the bound T₀. By [transfer](TRANSFER.md), or even the existing factor 1+(11/2)η, the whole band [1/3−η,1/3] has a common bound below 1 since (1+11h_*/200)(1−h_*/6)<1. ∎

