# Minimal failures — ℝ⁶, four contacts at squared radius 3/8

## Anchored fusion: no actual lists

The circle's exact coordinates are in [RR §1](REVIEW_REQUEST.md#1-fixture-and-the-circle-inequality). With all three original lenders even one candidate purely transverse vertex of height \(\sqrt{3/8}\) is incompatible, in any direction; remove the vertex and the circle module uses the inherited opposite-axis cover. The eight-anchor moment obstruction also holds for arbitrary ambient placement without the lenders, including small perturbations of all vertices. This latter test is an eight-vertex necessary-condition contradiction, **not** a claim of anchor-subset minimality. The cross geometry fails before any colour deletion.

## Four-point extension: a recycled loan forces a second reassignment

Append \(x,y,a',b'\) to the circle and its three actual lenders. Work in Cartesian \((w,b)\in\mathbb R^3\oplus\mathbb R^3\), seeds below divided by 1000. For \(d\in\mathbb Q^6\) set \(t=(d_1,\ldots,d_5)/(1+d_6)\), \(S(d)=(2t,1-|t|^2)/(1+|t|^2)\).

| Seed | \(1000w\) | \(1000b\) |
|---|---|---|
| \(x\) | \((33,16,-392)\) | \((-144,-127,298)\) |
| \(y_0\) | \((15,15,354)\) | \((21,463,37)\) |
| \(a_0'\) | \((138,-138,122)\) | \((319,306,-249)\) |
| \(b_0'\) | \((152,152,-136)\) | \((-281,-281,-240)\) |

Use \(y=x+S(y_0-x),\ a'=x+S(a_0'-x),\ b'=y+S(b_0'-y_0)\). The only unit edges touching these new sites are \(xa',xy,yb'\). In the frame \((-H_j)_j\) with recycler 0, respective lists are \(x:\{C_1,D_1\},y:\{C_0,D_1\},a':\{C_1,D_3\},b':\{C_0\}\). All labels are strict. `check.py` verifies geometry including continuous compatibility. The unique permitted repair ordered \((x,y,a',b')\) is \((C_1,D_1,D_3,C_0)\): \(b'\) deletes \(C_0\) at \(y\), which deletes \(D_1\) at \(x\), which deletes \(C_1\) at \(a'\). This kills no frame for the full rule. The original module keeps its opposite-axis colours and all new-to-original distances are subunit.

| Failed simplification | Minimal witness within this extension | Permitted repair |
|---|---|---|
| Dedicate by default | \(x,y\) demand one \(D_1\) despite edge \(xy\). | Contact \(x\); dedicate \(y\). |
| No dedicated edge can touch an actual recycled borrower | \(x,y,b'\): deletion at \(y\) above. Remove \(b'\), and \(y\) may contact. | \((C_1,D_1,C_0)\). |
| Dedicate all nonrecycled branches incident to same-contact unit edges | All four: \(xa'\) puts \(x\) in the rule's dedicated subset; \(yb'\) puts \(y\) there, exposed to \(xy\). Removing either outside neighbour clears this conflict. | The unique four-site repair above. Without \(a'\): \(x\) contacts, \(y\) dedicates. Without \(b'\): \(x\) dedicates, \(y\) contacts, \(a'\) contacts. |

All failed simplifications here use actual unit edges; no claim about an unrestricted seven-colouring obstruction or failure of any opposite-axis roll to admit a closed branch cover.

## Two pairs defeat one longitudinal cut

Same module, stereographic map \(S\) and frame as above. Seeds divided by 1000; use \(b=a+S(b_0-a)\), \(d=c+S(d_0-c)\).

| Seed | \(1000w\) | \(1000b_\Pi\) |
|---|---|---|
| \(a\) | \((173,-167,173)\) | \((-175,320,-174)\) |
| \(b_0\) | \((3,423,3)\) | \((140,-309,140)\) |
| \(c\) | \((329,161,185)\) | \((-62,433,-56)\) |
| \(d_0\) | \((-256,6,-183)\) | \((-69,-63,446)\) |

Actual strict lists in order: \(\{C_0,D_1\},\{C_0,D_2\},\{C_0,D_1\},\{C_2,D_1\}\). Only unit edges touching the four sites: \(ab,cd\). The cut sends both endpoints of \(ab\) to \(C_0\) for \(t\ge.17\) (both have \(q<.10\)). For \(t<.17\) it sends both endpoints of \(cd\) to \(D_1\) (both have \(q>.17\)). Each forced monochromatic edge is a two-site minimal conflict for its stated range. There is no actual loan deletion here: the scalar cut voluntarily deletes the alternatives. On these four sites alone, removing either \(ab\) endpoint permits \(t=1\); removing either \(cd\) endpoint permits \(t=-1\). These removal repairs concern the local two-edge certificate, not the entire circle module under the scalar cut.

A full-list repair on the complete input is \((D_1,D_2,C_0,C_2)\) plus unchanged circle/lens colours. This survives in the same alignment. `cuts_check.py` verifies every edge, list, longitudinal comparison and strict cross-distance. Neither the closed guard nor an existential frame selector is refuted.

## Same-contact triangle: no admissible failure

[RR2 §3](REVIEW_REQUEST2.md#3-exact-exclusion-of-every-same-contact-borrower-triangle) excludes the three unit edges jointly, with the circle and all three lenders present, before any forced deletion can occur. This includes added recyclers, every opposite-axis roll and all ties that retain one shared contact. Distinct-contact tied-hub and longer-path pilots supplied no exact witness, so there are no coordinates or recolourings to log for them.
