# Open3: three per owner on the upper band; exact lower controls

**Decision.** No exact adaptive obstruction. At \(T=999/1000\), every admissible configuration with at most three patch vertices per owner has a **pure** adaptive selector on \(226000/679999\le r\le1/3\). Below that cutoff the same holds unless some three-vertex owner has exactly equilateral bearings. All five admissible three-fork unions repair, for the reason in §1. Fresh review requested; the unrestricted selector is open.

Use the geometry and actual lists of [R1](REVIEW_REQUEST.md) and [R2](REVIEW_REQUEST2.md). Owners are fixed, possibly at closed-cell ties. Pure means every contact sector is independent and all loans stay inactive. Set \(L=120^\circ\), \(r_c=226000/679999\), \(\Delta=9r-3T^2\). We use the reviewed same-owner bound (far angles >118.9°), cutoff, and far triangle transport. In particular twins of the same far pair have squared distance ≤\(4\Delta\le 23988/10^6<1/8\), and each far triangle satisfies \(\|x+y+z\|\le\sqrt\Delta<39/500\).

## 1. A three-fork union always repairs under its specified edge rule

For each owner \(i\), put two leaves at \(\beta_i\pm\phi\), with common \(60^\circ\le\phi\le120^\circ\). For each \(j\ne i\), put a centre of bearing \(\beta_i\) in owner \(j\), far to both of \(i\)'s leaves. Assume **exactly** these edges. Choose each owner's leaves to occupy its contact sector and one reserve \(q_i\). Each centre from fork \(j\) must avoid \(q_j\) in its own fan.

Take all \(q_i\) equal first. A 120° reserve containing one leaf can avoid the two centre bearings unless **both centres coincide with the two leaves**: all interior bearings of a gap >120° are coverable by a sector avoiding its endpoints; the only other excluded bearings lie at the centres or in their closed shorter gap of length ≤120°. Two leaves at separation ≥120° both excluded must therefore be the two endpoints (also when both gaps are >120°). Coincident centres exclude only their one bearing. The other leaf is outside the chosen reserve, so label its sector contact.

If owner \(i\) has both coincidences, use \(q_i\) opposite to the other two. In owner \(i\) put one leaf in contact and the other in \(q_i\); the co-bearing centres avoid the opposite reserve. In each other owner \(j\), the centre from fork \(i\) now coincides with one leaf, by the common \(\pm\phi\) relation, and thus avoids \(q_i\) automatically. Choose a \(q_j\) sector containing a leaf and avoiding the remaining single centre bearing (always possible for at least one of the two distinct leaves). This proves the repair even under simultaneous coincidences. `mixfork.py`: ten exact candidates, five satisfy the cap with all 12 intended edges and no extras, with 18–310 compatible pure mask triples. The strict \(21/100\)-phase union has no pure common b-partition; the tight cyclic union tests the coincidence case.

## 2. Transport the crux polar bound to >83° on the upper band

Use the **orthogonal-pair polar bound**, not a diameter-limited corollary: [open3b/PATCH.md §9–10](../open3b/PATCH.md), `cert_u12.py` U2(1/4), states \(\|u-v\|^2+b^2+d^2<T^2\) for equilateral contacts at \(r_0=1/3\), with each point separately in the ball and the three contact caps, \(b,d\ge1/4\). It does not require a pairwise diameter cap. Only this input is computational in this proof.

All contact gaps are ≤\(M=\arccos(1-1/(2r))\) and sum to 360° (centre containment). For \(r\ge r_c\), \(M<2\pi/3+\delta\), \(\delta=1/180\) rad: \(\cos(2\pi/3+\delta)\le-1/2+\delta^2/4-(43/50)(\delta-\delta^3/6)<1-1/(2r_c)\). Gap errors are between \(-2\delta\) and \(\delta\); the three contact angle offsets from a reference equilateral triple have spread ≤\(2\delta\), since each pairwise offset difference is one gap error up to sign. Rotate by the midpoint, then move to the radius \(\sqrt{r_0}\). The resulting \(p_i^*\) satisfy \(\|p_i-p_i^*\|<D=1/240\) by \(\sqrt{r_0}\delta+(r_0-r_c)/(2\sqrt{r_c})<D\).

Map \((u,b)\) to \((\lambda u,b)\), \(\lambda=993/1000\). Norms stay in the crux ball; for \(s=\|(u,b)\|^2\), each new cap distance squared is at most

\[
1-(1-\lambda)(1-s-r)-(1-\lambda^2)\|u\|^2+(r_0-r)+2\lambda D\|u\|.
\]

Complete the square and use \(1-s-r\ge1/3\). The margin \((1-\lambda)/3-(r_0-r_c)-\lambda^2 D^2/(1-\lambda^2)\) is positive. The original pair at angle ≤83° has squared distance bounded by the transported **orthogonal** expression plus \((1-\lambda^2)\|u-v\|^2-2|b||d|\cos 83^\circ\). This correction is negative: \(\|u-v\|^2\le1\), \(2|b||d|>1/8\), and \(\cos83^\circ/8>1-\lambda^2\). Thus every upper-band patch far edge has b-angle **>83°**. `tripleqa.py` brackets the trig constants rationally, including the endpoint \(r=r_c\).

## 3. Triangle escape on an antipodal patch arc (arbitrary group size)

Suppose the other two owners have pure fans with sole reserve vertices \(y,z\). In the remaining owner a candidate pole \(x\) forms a far triangle with \(y,z\); its other vertices form an independent set \(A\) at b-angle **≥113°** from \(x\). Then choose a pure fan with \(x\) in contact, splitting \(A\) between the two reserves, without changing the other contact masks.

For any bearing \(t\) in that antipodal arc, it is **impossible** to have both angles from \(t\) to \(y,z\) >83°. Indeed unwrap all three triangle bearings in \([82°,278°]\) from \(t\). Their successive differences are >83°. The bearing of \(x\) belongs to \([113°,247°]\), so it cannot be first (last would exceed 279°) or last (it would exceed 248°). It is middle in \([165°,195°]\). Projecting the triangle sum onto \(t\) yields

\[
\langle x+y+z,t\rangle\le-\tfrac14\cos15^\circ+\tfrac76\cos82^\circ<-39/500,
\]

contrary to the variance bound. The strict inequality uses \(\pi<22/7\), \(\cos15^\circ\ge1-(\pi/12)^2/2\), \(\cos82^\circ\le8\pi/180\).

Now unwrap around the pole \(x\) at 0°; \(A\subset[113°,247°]\). For \(w=y,z\) the bearings in this arc that can hit \(w\) lie outside \([\theta_w-83°,\theta_w+83°]\). This interval lies in \([0°,360°]\), intersects the arc, and is longer than it, so its complement in the arc is at most one end sliver. Two nonempty slivers are on opposite ends by the no-overlap argument. The low sliver ends at ≤194°, the high starts at ≥166°. Choose their separating boundary \(s\) in \([166°,194°]\) (with only one sliver choose a cut beyond it on the appropriate side). The sectors \([s-L,s)\), \([s,s+L)\) cover \(A\) and avoid \(x\). Label each sliver's sector with the reserve not used by its potentially adjacent pole. Equality at a cut needs no special move: far angles are strictly >83°. The entire split is pure, since \(A\) was independent. No claims about arbitrary multi-vertex reserve sets of the other owners.

## 4. Three vertices per owner

A **safe pair** is nonfar and has b-angle <120°. If all points can go to contact, do so. Otherwise owners with ≤2 vertices or with a safe pair can choose one sole reserve vertex (put a safe pair in contact; the remaining point is outside, or all-contact was possible). Call the remaining three-vertex owners hard. Every pair in a hard owner has angle >118.9°, so cyclic gaps are in \((118.9°,122.2°)\). They can occupy three distinct sectors (for cyclically ordered bearings with gaps <240°, intersect the three start intervals \((\theta_j-(j+1)L,\theta_j-jL]\), \(j=0,1,2\)). Any permutation of the labels then works. Their bearings differ by ≤1.1° from the respective ideal rays of an equilateral triple: subtract \(jL\) and centre the resulting offset range, of width <2.2°.

**Upper band, some hard owner.** For two or three hard owners, treat each ideal triple as a phase modulo 120°, also including a single soft reserve bearing's phase if present. Cut at the largest phase gap: ≤3 phases fit in ≤80°. Represent them on that arc; shift all by a multiple of 120° to preserve the actual soft bearing. Matching the hard slots gives reserve bearings within \(80°+2.2°<83°\); a soft reserve uses just the matched first slot. For one hard owner and up to two soft reserve vertices, each soft vertex has a hard bearing within 83°. Use distinct such bearings if possible and distinct reserves. The only obstruction to doing that is that both soft vertices have the same sole available ray: then both lie within \(122.2°-83°=39.2°\) of that ray (otherwise the next ray qualifies), so they can use the same reserve without a far edge.

**Upper band, no hard owner.** Choose one reserve candidate in each relevant owner. A far triangle is the only failure. If an owner has two possible sole reserve vertices, those two have b-angle >118.9°: with three vertices the other two pairs are safe, and if the pair between candidates were also safe then all three angles <120° force a common contact arc and all-contact works. (Three such pairwise angles imply all cyclic gaps <120° or one >240°; the first is impossible.) With two vertices the separation was already proved in R2. Switch to break the triangle by the twin bound. If all three poles are unique, their owners have three vertices; the pole's angle to each remaining vertex exceeds 118.9°, since otherwise a safe pair involving the pole would give another candidate. The remaining pair is independent, so §3 repairs. `tripleqa.py --mutate` tests F9, where **every** one-reserve-per-owner pattern fails, a split succeeds, and all nine deletions repair the restricted rule.

**Lower band.** No far triangle and no short same-owner far edge. Thus the at-most-one-reserve choice works if no hard owner occurs, and the only hard owner of size ≤3 is an exact equilateral bearing triple. A single hard owner also works if each chosen soft reserve vertex misses some hard vertex: if both miss only the same one they are nonadjacent by triangle-freeness, and can then use that same reserve. F10 proves this nonuniversal-neighbour assumption is not automatic. The abstract disjoint two-star blocker (two bearings ≥120° in one owner, each universal to a different wide owner) is triangle-free and has no cross K₂,₃; each pole is forced to contact. No geometric realization obtained. `lensfit.py` screens K₂,₃, a split tied-ray version and the two-star blocker (12 starts each, best feasible squares about .9263/.9263/.9925); **not exclusions**.

## Review/replay and remaining scope

`PYTHONPATH=Borsuk/agents/x3list` and the cap/env in `../COMMON.md`; `uv run --no-project --with numpy python -B -O Borsuk/agents/x3sel/{mixfork,onenear,tripleqa}.py` (one script at a time; `--mutate` for the last two). For exploratory `lensfit.py` add `--with scipy`; modes default, `--split`, `--stars`. F9 and F10 exact coordinates and permitted repairs are in [MINIMAL_FAILURES.md](MINIMAL_FAILURES.md).

With fixed owners and ties, the finite three-per-owner upper theorem and its lower no-hard case pass to compact sets with the same restrictions by adjoining contacts and taking colouring compactness at the same T. F9–F10 refute only fixed restrictions, not the adaptive selector. **Missing:** below cutoff even the three-per-owner case with exact equilateral bearing owners still needs a geometric joint matching lemma; above cutoff for arbitrary owner sizes, the reserve selection and the two local loan-domain tests of R1 still need a joint existence proof. The upper bound and §3 remove loans only in the stated cases.
