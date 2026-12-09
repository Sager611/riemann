# Open3: eliminate the third fan's loan variables; fixed-pair obstruction

**Review requested.** The 98-patch-point shared-axis blocker admits packed halves; none of its compatible mask triples even has an active loan. Packing alone does not clear loans: 7 exact points give a packed opposing-pin edge. Freezing two contact sectors can defeat **every** third axis and either half, even with free reserve labellings, full actual lists and a nonempty reserve-legal angle interval (10 exact points). This does not refute adaptive choice of all three fans. Below is the exact remaining angle condition.

## Setup

Use the reviewed `../xcross/REVIEW_REQUEST3.md` and `../x3list/REVIEW_REQUEST{,2}.md`. Throughout, \(T=999/1000\), \(1521/5000\le r\le1/3\), and \(X\subset W\oplus\Pi=\mathbb R^4\) is finite, contains its three supporting contacts, lies in the ball of radius \(\sqrt r\), and has diameter \(\le1\). Exterior \(|b|\le1/4\) is frozen to nearest-contact labels; on the patch choose any closed owners. \(N(x)\) denotes far patch neighbours (distance \(\ge T\)); \(L(x)\) is the actual list after exterior deletion. It contains both reserves 3,4 and the owner. A fan has three consecutive half-open \(120^\circ\) sectors labelled \(i,3,4\) on owner \(i\). In its contact sector \(C_i\), activate vertices in the selected \(60^\circ\) half with a same-owner far neighbour in the opposite half. Let \(A_i\) be this active set, \(F_i=C_i\setminus A_i\) the vertices fixed to \(i\). Same-owner far angles exceed \(118.9^\circ\), so every contact-sector clash crosses the halves. Actives may only take their two non-owner contact colours, pruned against \(L\) and \(F\). After empty domains are excluded, under plus \(=i+1\) and minus \(=i-1\) mod 3, failure is a directed path from a plus to a minus pin, with arcs \(i\to i-1\) on far active pairs.

## 1. Exact completion with two fixed patterns

**Angle events.** Fix the two patterns (including halves) of owners 0 and 1. For the third, vary the start \(\alpha\) of \(C_2\), reserve order and half independently. A point \(z\) of bearing \(\theta_z\) belongs to the moving sector \([\alpha+a,\alpha+b)\) exactly for \(\alpha\in(\theta_z-b,\theta_z-a]\) modulo \(360^\circ\). With half indicator sets \(H_z^0,H_z^1\), the angle set for active \(z\) when choosing half \(h\) is

    A_z = H_z^h ∩ ⋃_{w∈N(z), owner(w)=2} H_w^{1−h}.

Thus fixed membership is the contact-sector interval minus \(A_z\). A third reserve placement is illegal exactly when a within-owner far edge shares a reserve or a third-owner vertex meets a far first-two vertex in its assigned reserve. These tests and the domain deletions are unions/intersections of half-open angle sets. Labels at a coincident event are the ones immediately *before* it; no isolated admissible tie is missed when scanning the right endpoints of event bins.

**Project the loan graph.** For arbitrary fixed first halves, write \(U=A_0\cup A_1\) and \(V=A_2(\alpha)\). Reject empty domains and opposing-pin paths inside \(U\) (at most one edge, from 1 to 0). On *all* owner-2 vertices precompute \(z\to w\) when there exist \(y\in A_1,x\in A_0\) with far edges \(zy,yx,xw\). Keep only its induced graph on \(V\). Positive sources there are its plus pins and vertices accessible from a plus pin in \(U\) through zero or one internal \(U\)-edge before entering \(V\). Negative targets are its minus pins and vertices reaching a minus pin in \(U\) through zero or one \(U\)-edge after leaving \(V\). The third angle succeeds iff reserves and domains pass and no source reaches any target in this projected graph (length zero allowed). Indeed, a path meeting \(V\) must traverse exactly \(2\to1\to0\to2\) between consecutive visits, and every projected walk expands to an original directed walk. Self-arcs are harmless. Only the *restriction* of this graph and its pins change with the third angle.

**Close-end reduction.** For any first two fan axes an endpoint of \(C_0\) is within \(60^\circ\) of an endpoint of \(C_1\): their possible oriented differences run through \(d,d+120^\circ,d-120^\circ\). Select their adjacent halves. Each active is in the \(1.1^\circ\) sliver at its selected endpoint. Every active also has \(|u|<8/25\) by the reviewed bad-edge bound. The first two active sets therefore have no far join: their b-angle is at most \(62.2^\circ<90^\circ\), giving \(d^2\le2/3+2(8/25)^2<T^2\). This argument, unlike packing, leaves the third end unrestricted. In particular the projected graph has no arcs at **any** third angle.

**Local test in the close-end case.** Let \(B_c(x)\) mean \(c\notin L(x)\) or \(N(x)\cap F_c\ne\varnothing\), evaluated at the third angle. Both first active classes default to colour 2 wherever available. Otherwise force owner-0 actives to 1 and owner-1 actives to 0; reject if this alternative is also banned. For each active \(z\in A_2\), reject exactly when *both* of these hold:

    B₀(z) or ∃y∈A₁∩N(z) with B₂(y);
    B₁(z) or ∃x∈A₀∩N(z) with B₂(x).

Using default 2 does not constrain any active third vertex, so no other choice at an unforced first vertex could rescue a rejection. Conversely the first choices are mutually proper (no active join), and every active third vertex may independently use a surviving 0 or 1 (same half). This proves necessity and sufficiency for these fixed halves. `third.py` implements it; the more general projection above does not require close ends.

**Range with no loan terms.** A same-owner clash inside \(120^\circ\) needs both \(s=|x|^2>.3284\) and \(|u|<.32\), by the reviewed bad-edge bound. So \(2|b||b'|>.452=113/250\). The reviewed norm identity with \(c=1/(2r)-1\ge1/2\) gives \(1-T^2>(113/250)(c-1/2)\) as \(\cos\phi>-1/2\) and all other terms are nonnegative. Hence no such clash exists for \(r\le226000/679999=1/(3+2(1-T^2)/(113/250))\), including equality. There the selector only needs reserve compatibility. The bound is uniform; no special contact weights or unique owners are assumed.

## 2. Fixed-pair noncompletion, even with reserve slack (exact)

At \(r=1/3\) use two orthogonal equilateral frames \(p_i,f_i\), Gram diagonal \(1/3\) and off-diagonal \(-1/6\); append the three contacts \(p_i\). Coordinates use basis \((p_0,p_1,f_0,f_1)\), divided by \(10^8\). Put \(Q=99950000,H=10000\). The six rows in `third.py:PATCH` are

| point | row | owner |
|---|---|---|
| X | \((-H,-H,Q,0)\) | 2 |
| Y | \((-H,-H,H,Q)\) | 2 |
| C0 | \((H,0,-Q+H,-Q)\) | 0 |
| R0 | \((H,0,-Q-H,-Q)\) | 0 |
| C1 | \((0,H,-Q+H,-Q)\) | 1 |
| R1 | \((0,H,-Q-H,-Q)\) | 1 |

The exact Gram check validates the ball, all distances, strict owners and the patch cutoff. The contact mean squared distance to any centre \(y\) is \(1/3+|y|^2\), and the contacts are mutually unit-distant. The exact far edges are \(XY\) and the eight pairs from \(\{X,Y\}\) to the last four rows; **no exterior deletion**. Fix first contact starts at the ray \(f_2\), putting C0,C1 in their respective contact sectors, R0 in reserve 3 and R1 in reserve 4 (the boundary twins straddle the left ray). The first two patterns are fully proper and have no actives for either half.

Both X,Y see both prescribed reserves. Thus a reserve-legal third fan must put both in \(C_2\). Their bearings lie at 0 and just below \(120^\circ\), so this can happen on the nonempty interval \((\theta_Y-120^\circ,0]\) of contact starts. But \(XY\) activates exactly one endpoint and C0,C1 block both its non-owner colours; changing the third half only changes the emptied vertex. No third choice works, packed or not. The checker confirms the two reserve-legal masks, all six deletion repairs with the same first two fans, and a proper shared-axis repair (start \(30^\circ\)) when those patterns can change. This fixture defeats *arbitrary fixed-pair extension*, not existential pair selection. Moreover for sufficiently small rational \(H>0\) the same mechanism persists with legal angular width tending to zero: at \(H=0\) non-contact ball, cutoff and far-versus-near inequalities are strict; distinct rows, strict owners and boundary signs hold for positive \(H\) near zero.

**Lock the reserve orders (10 points).** On the same fixed contact sectors, a single first reserve swap repairs the nine-point witness. To forbid this, replace R0 and R1 by \((H,0,-Q-2H,-Q+2H)\) and \((0,H,-Q-H,-Q+H)\). Add \(E=(H,0,-H,99859991)\) of owner 0. The exact replay checks the previous far graph and the extra E edges to X,C0,C1,R1 only, with all actual lists full. E and R0 lie in owner 0's preceding reserve, R1 in owner 1's preceding reserve. Their labels must differ by E–R1, so the only compatible orders are the original and its simultaneous swap. The previous noncompletion proof applies to both, regardless of the first two halves. Every single patch deletion now permits an extension with these two contact sectors unchanged and free orders; a shared start of 30° again repairs if they may change.

## 3. Packing pilot and minimal packed pin edge (exact)

`packed.py:fixture()` regenerates the reviewed deletion reduction of the two-leg tube, 98 patch points and the three contacts. For each owner and selected end \(e\) there are two types: contact sector starts at \(e\) or ends at \(e\). Sweep all b-rays rotated by multiples of \(60^\circ\) as above. On an event interval \((l,u]\) for \(e\), the admissible starts \(t\) of a closed packing window \([t,t+120^\circ]\) are exactly \((l-120^\circ,u]\) cyclically. Their endpoints are also event rays. Union these intervals for identical reserve/fixed/active masks; intersect the three owner's resulting sets for each reserve-compatible mask triple. Independent axes make that intersection criterion exact. The run has 234 global events, mask counts (222,210,138), and 9,488 compatible triples, all packed and all passing. **Every such triple has empty active sets**; the test supports packing on this fixture, not pin control. Counts concern distinct masks, not every choice of realizing angles.

Actual packed pin failure: use `packed.py:PIN_FOUR` (the four reviewed `phase_pilot.py:FOUR` rows with only coordinate 3 of U increased by 10). The strict owners of X,Y,U,V are (0,1,0,1); all five colours survive. Far edges are exactly XY, XU, XV, YU, YV. Let \(u\) be U's b-ray and \(R\) the \(+120^\circ\) turn. Take \(C_0=[u,Ru)\), \(C_1=[R^2u,u)\), activating X near \(Ru\) and Y near \(R^2u\), respectively. Both selected endpoints are in \([Ru,R^2u]\); owner 2 is empty, so its endpoint can be \(Ru\). The reserve classes are empty. U,V use 0,1 and leave both active domains \(\{2\}\): plus at Y, minus at X. Arc \(Y\to X\) fails. Flipping both halves selects \(u\) twice and activates the nonfar U,V, repairing. Every one-point patch deletion repairs with the original fans/halves; two distinct active owners need at least four patch points (one distinct same-owner partner each). Exact event replay also finds the packed failure. This kills no adaptive-half or adaptive-axis rule.

## Missing uniform lemma / bridge

The proof attempt through arbitrary reserve-compatible first pairs stops at §2: neither reserve nonemptiness nor the inherited small total bad-sector measure gives a point outside the pin intervals of that pair. To close: for each admissible X, choose first two reserve-compatible patterns so for some third reserve order and half the reserve-legal angle set is not covered by the empty-domain and projected-path failure sets in §1. It suffices to choose close ends and omit the projected graph, using just the two local tests. Already below \(226000/679999\) the unproved subproblem is nonemptiness of the common third reserve window for a suitably chosen pair. No such uniform selection nor all-pattern obstruction is claimed.

All obstructions are finite, hence already compact, and concern subrules only. If the uniform selector holds at this T, the reviewed loan reduction and C1 give finite five-colourings with the exterior frozen. Fix exterior ties globally, adjoin the contacts to each finite subset, and use colouring compactness (diameters \(\le T<1\)); the low-radius result covers below the row. Neither this bridge nor the local reductions settle Open3.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
export PYTHONPATH=Borsuk/agents/x3list
for f in packed third; do
  bash .scratch/memcap.sh 290 100 uv run --no-project --with numpy python -B -O "Borsuk/agents/x3sel/$f.py" || exit
done
```
