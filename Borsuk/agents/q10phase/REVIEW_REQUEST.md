# Q10: the aligned six-fan survives with an axial apex shift

**Claim for review.** On every admissible rotation-invariant input at the three-contact endpoint in ℝ⁵, the φ=0 aligned fan with apex \(q=(2/(5\sqrt3))c\) has six closed-cell traces of diameter ≤ one common \(M<1\). This works for **every** transverse frame, including ties. In fact the same bound works whenever the full transverse orbit completion is admissible, including finite subsets. The unshifted R105 obstruction does not extend to this rule. The conclusion does not cover general asymmetric inputs.

## Reduction and fan

Multiply coordinates by \(\sqrt3\): the ball radius is 1, the contacts are \(a_i\), and the diameter limit is \(\sqrt3\). Write \(x=(w,b)\), \(w=se+\sqrt3 hu\) in the contact plane, \(e=a_0\), \(a_{1,2}=-e/2\pm\sqrt3 u/2\), \(\rho=|b|=\sqrt3 k\). Write \(H=2/5\). The fan at \(Hc\) compares \(A_i=2a_i\cdot w+c\cdot b-H\) and \(B_j=-c\cdot b+H+2f_j\cdot b\), with \(f_j\) unit and 120° apart in \(c^\perp\cap\Pi\). A closed cell is where its score is maximal. Put \(m(v)=\max_j f_j\cdot v\) for \(v\perp c\), and \(L(w)=\max_i a_i\cdot w=\max(s,(-s+3|h|)/2)\). In particular \(m(v)\ge |v|/2\).

Every orbit satisfies \(0\le k\le1/2\) (diameter of orbit), \(s^2+3h^2+3k^2\le1\), and squared distance to each contact ≤ 3 (the same quadratic with \((s,h)\) translated by \((1,0),(-1/2,\pm1/2)\)). These give \(1-\sqrt3\le s\le1\) and \(|h|\le1/2\) (compare the h-coordinate to the opposite signed contact). For two orbits the squared maximum is
\[
D^2=(s-s')^2+3(h-h')^2+3(k+k')^2\le3.
\]
An actual pair at distance \(\sqrt3\) must attain that maximum. Thus its transverse components are \(\rho v,-\rho'v\) for some unit \(v\) (including when one or both radii vanish).

**Top cells.** By contact rotation take a common winner \(A_0\). Then \(s\ge|h|\), \(s'\ge|h'|\). Swap endpoints so \(z=c\cdot v\ge0\). From beating all bottom scores and \(m(v_\perp)\ge\sqrt{1-z^2}/2\ge(1-z)/2\), the two necessary inequalities are
\[
s+\rho(3z-1)/2\ge H,\qquad s'-\rho'(1+z)/2\ge H.
\]
In each of four closed bins \([j/4,(j+1)/4]\), use its upper endpoint in the first and lower endpoint in the second. Replace each signed \(h\) by its absolute value in the endpoint constraints (the contacts are symmetric), and bound the pair term \(|h-h'|\) by \(|h|+|h'|\). The checker excludes \(D^2\ge3\) under these relaxations, including zero radii and equality in any score.

**Bottom cells, positive radii.** At antipodal directions, the common winner \(B_j\) must beat all \(B_\ell\) at both signs of \(v_\perp\); all their dot products with \(v_\perp\) must therefore be equal. Their sum is zero and they span \(c^\perp\cap\Pi\), so \(v=\pm c\). Order the poles positive then negative. Beating all top scores requires \(L(w)+\rho\le H\), \(L(w')-\rho'\le H\). The checker excludes \(D^2\ge3\) for this case too.

**Bottom cells, a zero radius.** A unit pair in the original units with one zero transverse coordinate must include a contact (Lemma Q / P3; proof below). Each contact is a strict winner in its own top cell, since \(L(a_i)=1>H\). Thus no such pair shares a bottom cell.

### Exact zero-radius lemma (self-contained)

For each endpoint in the normalized coordinates, let \(d=(1-|x|^2)/3\) and \(\mu_i=(1+2a_i\cdot w)/3\), and use \(d',\nu\) for y. Then \(\sum\mu_i=1\), \(\mu_i\ge-d\) by the contact distances, and \(\|\mu\|^2\le1-2d\). The distance identity, using \(\sum_i a_i a_i^\top=(3/2)I_W\), is
\[
|x-y|^2/3=1-d-d'-\mu\cdot\nu-(2/3)b\cdot b'.
\]
We show \(d+d'+\mu\cdot\nu>0\) unless an endpoint is a contact. A coordinate 1 forces d=0, other coordinates 0, and the corresponding contact (its dot product with w is 1). At most one coordinate is negative since two force one >1. If one is \(-t\), the others have sum \(1+t\) and product ≥ \(t(2+t)\) by the norm bound and \(d\ge t\). In particular both are positive and each > t.

- No negative coordinates: equality requires d=d′=0 and disjoint supports. With three indices one support is a singleton (a contact).
- Only μ has a negative coordinate \(-t\) at i: the expression is at least \(t(1-\nu_i)>0\) unless y is a contact.
- Negatives at the same index: the dot product is positive. At distinct indices i,j, write \(\mu_i=-t,\nu_j=-s_0\) and k the remaining index. The expression is at least \(-2ts_0+s_0\mu_k+t\nu_k+\mu_k\nu_k>0\) by the preceding bounds.

At distance \(\sqrt3\) and \(b\cdot b'=0\) the distance identity requires equality, as claimed.

## Exact checker and uniform/finite bridge

Replay `uv run --no-project --with numpy python -O Borsuk/agents/q10phase/check.py` (stdlib only; workspace runner). No float operations or assertions. Each coordinate interval has integer endpoints in units of 1/S, S=1024. The roots cover the ranges above. A quadratic is rejected only if its distance-square lower bound from the coordinate intervals exceeds its bound. The A wedge and score tests use interval upper bounds and √3 enclosed by 1732/1000 and 1733/1000 with component signs accounted for. The B score tests use lower bounds; in particular \(2L(w)\ge\max(2s_{lo},-s_{hi}+3\min|h|)\). All cuts use strict comparisons. The D² upper bound uses coordinate maxima, including the sum of absolute h values for A. A box is closed only by a strict bound \(D^2<3\) or an infeasible endpoint; otherwise split into two closed children at the midpoint. Budget/unsplittable failures abort. A bin visits 2,219/6,083/3,973/2,981 boxes; B visits 35,971. Mutation `--mutate-b` changes H for the B test to 3/4 and must fail (unresolved box in replay).

For the fixed frame, all possible endpoint pairs with the quadratic, contact and orbit-compatibility bounds constitute a compact domain, regardless of the input cardinality. Restrict to the union of the six closed same-winner conditions; the distance maximum there is strictly below \(\sqrt3\) by the cases above. Divide by \(\sqrt3\) to obtain M; \((1+M)/2\) gives a strict uniform finite margin. Any tie-breaking is valid. The same M works in every frame by isometry fixing W. This directly covers the compact sets and every finite set satisfying self and pair orbit compatibility; no appeal to finite sampling.

## Phase and asymmetric scopes

For \(F(\phi)=\sup_X\inf_{q,\mathrm{frame}}\max_i\operatorname{diam}(X\cap C_i)\) on invariant compact X with the specified contacts, \(\inf_\phi F(\phi)\le F(0)\le M<1\). The invariant contact star from [P5](../rows58/N5END_proofs.md) gives \(F(\phi)\ge m_5\) for every phase (in fact for every six-colouring). The exact value of the infimum is not computed. The phase-dependent-apex family cannot be ruled out on this bed.

**Near-invariant asymmetric scope.** There is one ε>0 such that the same rule has a uniform subunit margin on admissible X whose orbit-completion diameter is ≤ 1+ε, even if X itself is not invariant. Otherwise take ε→0 and same-cell distances →1, fixing the frame by isometry. Extract a convergent subsequence of endpoint pairs and a constant cell index. The limit satisfies all original compatibility (including each self bound) and closed-cell conditions at distance 1, a contradiction. This is qualitative, not a computed ε.

**Asymmetric test (exact).** For any fixed frame add to the contacts the two points in \(\Pi\) (normalized coordinates) \(b_\pm=f_0/2\pm(\sqrt3/2)c\). They have squared norm 1, squared distance 2 to each contact, and squared separation 3. Both strictly win \(B_0\): gaps to other B scores are 3/2 and gaps to all A scores are \(2(H+1/2\mp\sqrt3/2)>0\). The orbit completion is not admissible. This defeats the fixed shifted fan irrespective of phase, not a per-set transverse rotation: choosing the new c to be the old \(f_0\) gives opposite nonzero perpendicular components and both points win distinct B labels (\(m\ge\sqrt3/4>1/2-H\)); the contacts still win three distinct A labels. General asymmetric inputs and the unrestricted Q10 row remain open.
