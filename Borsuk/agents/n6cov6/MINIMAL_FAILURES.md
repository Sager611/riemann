# Minimal failures — ℝ⁶, four regular contacts

## Two independent lenders defeat one opposite-axis roll

Include the four contacts, [full circle and all three original lenses](../n6cov5/REVIEW_REQUEST.md#1-fixture-and-the-circle-inequality). Append `(a,x,y,b)` from these rational seeds, each divided by 10⁶:

| Seed | Axial coordinates | Transverse coordinates |
|---|---|---|
| a₀ | (183451,183451,−182330) | (−243704,−244459,121201) |
| x₀ | (102214,102214,353553) | (282499,283619,−258106) |
| y₀ | (−119665,−118545,−215632) | (−246959,288644,287524) |
| b₀ | (−560,452722,−560) | (102392,−237609,−175318) |

For a seed difference d write `t=d[:5]/(1+d[5])`, `S(d)=(2t,1−|t|²)/(1+|t|²)` (zero-based indexing). Use `a=a₀`, `x=a+S(x₀−a₀)`, `y=x+S(y₀−x₀)`, `b=y+S(b₀−y₀)`. The only unit edges incident to the additions are `ax, xy, yb`, exactly. All branch labels below are strict.

Rotate the sites `−H_j` by −60° around `H₀=(1,1,1)` using the right-hand convention; recycle site 0. Actual lists in order: `{C₀}`, `{C₀,D₁}`, `{C₂,D₁}`, `{C₂}`. Forced `a:C₀` deletes `C₀` at x; forced `b:C₂` deletes `C₂` at y. The two borrowers cannot both use `D₁` across `xy`.

| Removed addition | Allowed repair on the remaining additions in order |
|---|---|
| a | `C₀,D₁,C₂` |
| x | `C₀,D₁,C₂` |
| y | `C₀,D₁,C₂` |
| b | `C₀,D₁,C₂` |

Thus the core is deletion-minimal on additions, not claimed minimal in the ambient input. No change to inherited colours is required. At roll zero the borrowers instead have dedicated colours `D₃,D₁`, so `(C₀,D₃,D₁,C₂)` repairs the whole input. This is not a failure of the axis or an arbitrary selector. Exact checks: `check.py`.

## Four consecutive forced deletions at roll zero; no contradiction

Same inherited module. Use the following seeds divided by 10⁶ and iterate `p₀=s₀`, `pᵢ=pᵢ₋₁+S(sᵢ−sᵢ₋₁)`.

| i | Axial seed | Transverse seed |
|---|---|---|
| 0 | (173343,145277,−121760) | (−281716,−275815,−204948) |
| 1 | (26175,26175,404235) | (215324,227554,227554) |
| 2 | (−6115,6115,−445779) | (−254691,7026,147021) |
| 3 | (−139272,139272,127042) | (487512,1165,−145408) |
| 4 | (328872,−322335,−297654) | (−120668,132898,−132898) |

Only consecutive unit edges. In roll zero the strict lists are `{C₀}`, `{C₀,D₁}`, `{C₂,D₁}`, `{C₂,D₃}`, `{C₁,D₃}`. The forced choices successively delete `C₀,D₁,C₂,D₃` at sites 1–4, leaving the unique repair `(C₀,D₁,C₂,D₃,C₁)`. Thus terminating forced paths before their second dedicated edge is false even in this roll. This input is not a bad roll for the full rule.

## Five-edge contradiction using three distinct contact labels

Same module and iterative stereographic construction. Seeds divided by 10⁶:

| i | Axial seed | Transverse seed |
|---|---|---|
| 0 | (152616,152616,−152540) | (−291440,−291440,−247846) |
| 1 | (38,38,468106) | (157798,157798,157874) |
| 2 | (13237,13161,−426827) | (−144823,−144865,282629) |
| 3 | (90908,−270896,90832) | (263338,263414,−275959) |
| 4 | (−43872,353553,−43872) | (−199076,321260,321184) |
| 5 | (−194726,−194650,−194726) | (104353,−208849,−208792) |

Only consecutive unit edges. At roll +60° the strict lists in order are `{C₀}`, `{C₀,D₁}`, `{C₁,D₁}`, `{C₁,D₃}`, `{C₂,D₃}`, `{C₂}`. From site 0 the choices `C₀,D₁,C₁,D₃,C₂` consecutively delete the matched colour at the next site, ending by deleting the only colour at site 5. Remove **any** one addition: the remaining sites in order permit `(C₀,D₁,C₁,D₃,C₂)` (left of the gap use forward forced choices, right use the backward ones). The module needs no change. No shorter contradictory subinput of this six-site chain exists at unit threshold.

Roll zero allows site 1 both dedicated branches 1 and 2; give them their respective dedicated colours. The other sites 0,2,3,4,5 can use `C₀,C₁,D₃,D₁,C₂`, respectively. This repairs all copies in the same axis. Opposite-axis angles ±60° differ by a cyclic renaming of dedicated sites. [All-frame replay](REVIEW_REQUEST2.md#1-exact-good-frame-predicate-including-ties) classifies the whole bad roll arc and all ties. Removing the module, quaternion `(1,−2,0,−2)` gives strict winners `(D₂,D₃,D₁,D₃,D₁,D₂)`. The resulting chain with any three further admissible sites still admits an escape frame ([RR3](REVIEW_REQUEST3.md)). No obstruction to a selector is claimed.

## Circle-free triangle: fixed-frame failure only

Retain the six-site chain. Let \(c=(.03H_0,.201H_0)\), \(Q\) be the quaternion rotation `(20,1,1,1)`, and \(u=7Q(H_1-H_2)/40\), \(v=(9,9,-18)/500\). Add \(y_\pm=c\pm(u/7,u)\) and \(z=c+p-2(p\cdot t)t/|t|^2\), where \(p=(0,-H_0/2)\), \(t=(H_0/10-7v,(1/2-L/50)H_0+v)\), and \(L=\lfloor10^{12}\sqrt{519}\rfloor/10^{12}\). All coordinates are rational. The three extras form a unit triangle, have strict nearest contact 0, and meet no unit edge of the chain. No full circle is included.

At \(Q\) both \(y_\pm\) are strictly recycled: the first forces `C₀`, deleting the only label of the other. Dropping either permits the survivor to use `C₀` and \(z\) to dedicate as `D₁`; the chain takes `(D₃,C₀,C₁,D₁,C₂,D₁)`. Dropping only \(z\) does not repair the pair. At opposite-axis roll zero the original chain is repaired as above (both tied copies included); extras use `(D₂,D₁,C₀)`. `triangle_fixture.py` checks every distance, these full lists and the deletion repairs. This actual placement is not a blocker of adaptive selection.
