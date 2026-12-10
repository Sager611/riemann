# Failed extensions of the joint phase argument

## Adding one point can rescue fixed loan fans

**Exact, pending review.** At \(r=1/3\), an induced four-patch subinput fails the same fixed labelled phase selection for **every** half choice, although the five-patch input passes. This persists on an open product of phases. The exterior is just the three contacts, and every patch list is full.

Take orthogonal equilateral frames \((p_0,p_1,p_2)\), \((f_0,f_1,f_2)\), each Gram diagonal \(1/3\) and off diagonal \(-1/6\). The contacts are the \(p_i\). Put \(h=1/10000,\ q=9997/10000\), and take transverse vectors \(b_0=qf_0,\ b_1=qf_1+hf_0,\ b_2=qf_2+hf_0\).

| Patch point | W component | Transverse component |
|---|---|---|
| X | \(hp_2\) | \(b_0\) |
| Y | \(hp_2\) | \(b_1\) |
| A | \(hp_0\) | \(b_2\) |
| B | \(hp_1\) | \(b_2\) |
| V (added) | \(hp_0\) | \(b_0\) |

The contacts certify radius \(\sqrt{1/3}\) by their zero-sum mean-square identity and are mutually unit-distance. All patch norms squared are \(\le(h^2+q^2)/3<1/3\); depths squared are \(\ge(q^2-qh)/3>1/16\); the W components give strict owners. Patch–contact squares are \(\le((1+h)^2+q^2)/3<T^2\). Patch differences add W square 0 or \(h^2\) to the transverse squares \(0, q^2, q^2-qh+h^2/3\). Both nonzero values lie in \((T^2,1-h^2)\): the patch far graph is exactly all pairs of distinct bearing groups. This checks every distance and actual list.

In coordinates on \((f_0,f_1)\) start both owner-0 and owner-1 contact sectors along \((h-2q,-2q)\), and owner 2 along \((2q,-h)\). The exact determinant test against the start and its +60° and +120° rays puts A,B,X strictly in their first halves, V,Y strictly in their second halves. Both reserve orders are immaterial (reserves empty).

- Without V, A and B are inactive, taking 0 and 1. Either half at owner 2 activates one of X,Y; that vertex is far to both A,B, so its loan list is empty for either choice. Every single deletion from these four patches repairs the same fans. With reserves empty and full lists, at most three patches cannot give such a failure: only one owner can have a clash, and its selected-half borrowers can all take a colour of an absent owner.
- With V, select the first halves in owners 0 and 2. A activates via V and X via Y. Assign \((X,Y,A,B,V)=(0,2,1,1,0)\); equal-colour pairs share a bearing, hence are nonfar. All memberships are strict, so the failure and repair hold in a positive-volume neighbourhood with the same labels, not just at a boundary.

This refutes hereditary success for fixed phases with deterministic activation, even allowing all eight half choices. It does not refute existence, or show that total good measure increases under addition. Replay: `PYTHONPATH=Borsuk/agents/x3list python -B -O Borsuk/agents/x3meas/loan_control.py`; `--mutate` omits the trigger in the positive check and must reject.

## Local window sizes alone do not control cross compatibility

Use the [reviewed 98-patch shared-axis blocker](../x3list/REVIEW_REQUEST2.md#4-no-shared-axis-even-after-independent-labelling-exact). There are at most 98 distinct phase residues modulo \(L\); the largest gap has length \(\ge120^\circ/98>1.2^\circ\). When all three independent phases lie in this same open gap, the unlabelled slot masks of each owner are those of a single common start in the gap, up to cyclic slot relabelling. Thus all orders fail on this entire product, before or during the reserve tests, regardless of loans. Arbitrary allowed windows of mass \(>1/100\) per coordinate therefore need not give even one successful menu. This does **not** assert that the actual locally safe complements are those windows.

## A rejected ladder diagnosis

The [geometric ladders](../x3sel9/REVIEW_REQUEST.md#2-one-geometric-tile-needs-arbitrarily-many-points) need all \(2m+2\) patch vertices to fail one fixed order tile: deletion of either rung endpoint permits both starts at that rung residue, and deletion of either guard permits the corresponding extreme starts. This does not make the global good volume vanish. The [exact computation](REVIEW_REQUEST.md#1-exact-ladder-volumes) keeps eight passing orders in its large rectangle, with a uniform positive measure. The interval-mask mutation `ladder_measure.py --mutate` drops a guard incidence and must reject against the exact original edges.
