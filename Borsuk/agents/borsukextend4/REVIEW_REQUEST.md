# P6: global extension from a strictly split branch core

**Submitted for review.** For every compact $K\subset\mathbb R^4$ of diameter at most 1, let $B$ be the closure of the sites with two distinct unit partners in $K$. If $B$ has a strict five-cover, so does $K$. Restriction proves the reverse. No contact hypothesis or G5 is used.

## Exact scope

[Route6](../lean6/Route6.lean) and [the P6 equivalence](../t4dep/lean/T4PFinal.lean) require every compact diameter-one $K$, and every minimum ball $B(c,R)$ with $3/10\le R^2<3/8$, a positive affine-independent five-contact representation, and no three- or four-contact representation. Other sphere contacts are allowed. Translate $c$ to 0; diameter is already 1. Do not move the radius gates.

Let $\mathcal F$ be the corresponding finite family in the closed unit ball, and $\mathscr H=\overline{\mathcal F}$ in the space of **nonempty compact sets** with the Hausdorff metric. For a restricted range use its own $\mathcal F$. The exact [Guarded](../borsukbranch/Guarded.lean) premise is
$$
\forall K\in\mathscr H,\quad
(\exists S<1\;\exists c_B:\mathbb R^4\to[5]\;\forall x,y\in B,\ c_B(x)=c_B(y)\Rightarrow |x-y|\le S)
\Longrightarrow
\exists T<1\;\exists c_K:\mathbb R^4\to[5]\;\forall x,y\in K,\ c_K(x)=c_K(y)\Rightarrow |x-y|\le T.
$$
The colours and cutoff may be reselected for each limit; there is no obligation to extend a fixed colouring, even on $B$. The closed-ball inclusion is isometric and has closed image, so taking the branch closure there and extending a colour function outside the ball do not change the statement. Limits retain diameter 1 and minimum centre 0: for every fixed centre the maximum distance changes by at most Hausdorff distance, and diameter by at most twice that. Limits need not retain marked contacts, positive weights, their affine rank, minimal contact type, or strict radius endpoints. No arbitrary compact set is added to $\mathscr H$ merely by satisfying a closed radius inequality. Conversely every compact row member lies in $\mathscr H$ by finite nets containing the marked support and one unit pair: $\sum_i w_i|p_i-a|^2=R^2+|a|^2$ preserves the centred minimum ball, and restriction cannot create a smaller support. Thickening may lower the radius out of an inclusive lower endpoint; it is not used to justify these nets.

[Controls](CONTROLS.md) keep all true branches, coinciding roles, ties and the lower-type limit. They reject two-colour transfer and frozen/offset-only rules, not this premise.

## Proof

**1. Direction controls the endpoint.** Let $D\subset S^3$ be the compact set of ordered unit directions $u=x-y$. For a second edge $v=x'-y'$, put $w=x-x'$. The two crossed chords satisfy $|w+v|,|u-w|\le1$. Squaring and adding gives $|w|^2\le\langle w,u-v\rangle$, so $|w|\le|u-v|$. Thus the first endpoint $p(u)$ is unique and 1-Lipschitz; $p(-u)$ is its partner. The compact set $p(D)$ contains $B$. If $D$ is empty, compactness makes $K$ itself short.

We use one elementary null-image fact: any Lipschitz map from a subset of $S^3$ or $p(D)$ into $\mathbb R^4$ has four-dimensional measure zero. Cover $S^3$ by the eight charts $|u_j|\ge1/2$ of fixed sign. Recover the deleted coordinate by the signed square root; its Lipschitz bound follows by rationalization with denominator at least 1. In each projected chart a grid of side $h$ uses $O(h^{-3})$ cubes; the images of their intersections have diameter $O(h)$, so their total four-volume bound is $O(h)$. For $p(D)$ compose with $p$ on the relevant preimage.

**2. One choice on separated neighbourhoods.** Close the five branch fibres $A_i$ in $B$, preserving their common diameter bound $S<1$. Choose $\eta>0$ with $S+2\eta<1$. Put $h_i(z)=(1-d(z,A_i)/\eta)_+$, or zero for an empty fibre. Each positive support is a genuine short neighbourhood: the two endpoints of a unit edge cannot both have $h_i>0$. At each $z\in B$ at least one $h_i(z)=1$.

Choose $w_4=1$ and one vector $(w_0,\dots,w_3)\in(1,2)^4$ so that $f(z)=(w_i h_i(z))_i$ is never constant as a five-vector on $B$. If it were constant, the common value would be at least 1, so all $h_i(z)\ge1/2$ and $w_i=h_4(z)/h_i(z)$ for $i<4$. The joint ratio map is Lipschitz on that compact part of $B$; its image is null by §1. Choose the vector outside the image. Nothing is chosen per witness.

Let $V=\{a\in\mathbb R^5:\sum_i a_i=0\}$, and $G(u)=\pi_V(f(p(u))-f(p(-u)))$, where $\pi_V$ subtracts the mean. This field is odd and Lipschitz. If $z=p(u)\in B$, the difference has exactly the same max labels as $f(z)$: all its positive entries from $f(z)$ survive, and elsewhere it is nonpositive. If $f(z)$ has a zero entry, the difference is nonconstant because it also has a positive one; if all entries are positive the other endpoint has $f=0$, so nonconstancy follows from the joint weights. Thus $G$ is nonzero on the compact symmetric direction set $\Gamma$ of all edges incident to $B$, and its entire max-label set at a branch endpoint is independent of the partner.

**3. One relative odd perturbation.** If $\Gamma\ne\varnothing$, put $m=\min_\Gamma\|G\|>0$ and $\chi(u)=(m/2-\|G(u)\|)_+$. This even Lipschitz function vanishes on a neighbourhood of $\Gamma$; wherever it vanishes $G\ne0$. For empty $\Gamma$ take $\chi=1$. Fix a linear isomorphism $J:\mathbb R^4\to V$. Identify $\mathbb R^4$ with the quaternions and let $Q(u)$ be left multiplication by the unit quaternion $u$. Its entries are linear in $u$, it is orthogonal by multiplicativity of the norm, and $Q(-u)=-Q(u)$.

For one $a\in\mathbb R^4$ put $g(u)=G(u)+\chi(u)J(Q(u)a)$. A zero where $\chi>0$ requires $a=-Q(u)^{\mathsf T}J^{-1}G(u)/\chi(u)$. On each compact subset $\{\chi\ge1/n\}\cap D$ this bad-parameter map is Lipschitz. The union of its images for positive integers $n$ is null by §1. Choose $a$ outside it. Then $g$ is nonvanishing, odd and unchanged near every branch direction. This is a relative construction on the actual direction set, not a continuity assumption about the number of partners.

**4. All ties are safe.** For each label $i$ take $E_i=p(\{u\in D:g_i(u)=\max_j g_j(u)\})$. The $E_i$ are compact and cover $p(D)$. If an endpoint belongs to $E_i$, $i$ is maximal on **every** direction out of it: by §2–3 at a point of $B$, by uniqueness of the partner elsewhere. A unit pair in $E_i$ would then make coordinate $i$ both max and min of $g(u)$ by oddness. This makes $g(u)=0$ in $V$, impossible. Compactness makes each $E_i$ strictly short. Enlarge each slightly by open ambient neighbourhoods with short closures. Their complement in $K$ is compact and contains no unit endpoint, so its maximum distance to all of $K$ is strictly less than 1. Add that whole complement to one class and select a label from the finite cover. This also handles empty fibres and empty $B$.

## Consequences and limits

- Any failure contains an inclusion-minimal compact failure $L$ with $L=\overline{\operatorname{Branch}(L)}$, using partners **inside** $L$. A decreasing chain of failed compact sets has failed intersection: a strict cover of the intersection would extend to an open neighbourhood by bounded enlargement, containing some chain member by compactness. Apply the extension theorem to a minimal failure. Neither its contact type nor its radius is asserted to persist.
- [Guarded](../borsukbranch/Guarded.lean) then makes the paper reduction unconditional: $\exists T<1\,\forall\delta>0\,\exists t<1\,\forall K\in\mathcal F\,\exists c_K$ with cutoff $T$ on all sites having two partners at distances $\ge t$ and mutual gap $\ge\delta$, iff all of $\mathscr H$ has a common strict cutoff. Strict five-covering **at every limit** uniformizes; the unclosed parent row alone does not assert that.
- **Open:** G5 itself (or strict splitting of every limiting branch core); Lean formalization of the global construction; separate radius/range obligations and other P6 rows. No external radius certificate is used.
- [Extension.lean](Extension.lean) states the exact quantified premise and normalized family, and checks the direction estimate and label algebra; its strict replay and the separate strict Guarded, Thickening and Control replays passed with standard axioms only. The analytic null-image arguments, relative perturbation and topological readout above are not claimed as Lean theorems here.
