# Exact controls

These test hypotheses and boundary behaviour, not every admissible input. All phase claims use the whole-circle distance formula; no sampling.

## Two centres, one actual lender to both circles

Take \(e=p_0/R\), fixed transverse \(n\), and any oriented perpendicular 2-plane in each block. Use \(O_0=O_1=I\), centres \(c_0=(2/25)e+(8/25)n\), \(c_1=(57/400)e+(8/25)n\), and
\[
 (\alpha_0,\beta_0)=(0,1/2),\qquad
 (\alpha_1,\beta_1)=(\sqrt{255}/256,127/256).
\]
Include the four contacts and \(y=(89/800)e+(8/25-\sqrt{767}/32)n\). The squared circle radii are \(1/4\) and the maximum cross distance squared is \(1/256+1/2+127/256=1\). The lender lies in the common centre plane, at squared distance \(3/4\) from each centre: its distance to **every** point of both circles is 1. Every noncontact is strictly nearest to contact 0: \(p_0\cdot e=R>.6\), the other contact heights are \(-R/3\), their planar norms are \(1/\sqrt3<.6\), and \(\alpha<1/16\). The incentive margin is at least \(4(.08)(.6)/3-(.6)/16>0\). The largest circle squared norm is \(1/4+(57/400)^2+(8/25)^2<3/8\); \(-.55<y\cdot n<-.54\) yields \(|y|^2<3/8\). Squared contact distances off contact 0 are bounded by \(3/4+2[(57/400)(5/8)/3+(.6)/16]<1\); contact 0 is closer. Thus all sites, including every lender witness, are in one admissible set.

A positive-axis recycler fails for **every roll**: choose an antipodal pair of the first circle at the midpoint of a gap between the six directions \(\{\pm f_j\}\). Its two planar maxima are \(\sqrt3/2\) times the planar radius, and \(2(8/25)^2>(3/4)(1/2)^2\), so both sites strictly recycle despite their common nearest label. The negative axis has no core recycler and dedicates the entire core for every roll, with \(y\) at its contact. In the projected kernel \(y\in Q\cap H\) forces every core site to dedicate simultaneously; there is no unresolved sign choice. No ball of radius \(1/2\) contains the core: each circle's antipodes require its own centre, and the centres differ.

## Actual endpoint return without jointly admissible full circles

Use slope zero, axial centre coordinate \(1/20\) along \(e=p_0/R\), and transverse centre coordinates \(1/6,-11/32\) along \(n\). Each complete circle is individually admissible with the contacts: squared norm \(\le(1/20)^2+(11/32)^2+1/4<3/8\), same strict nearest 0, and all contact distances squared \(\le3/4+2(5/8)(1/20)/3<1\). Their longitudinal separation is \(d=49/96>1/2\), so the full cross maximum exceeds 1. Put \(t=\arccos d<60^\circ\). About recycler \(n\), measure azimuth about one dedicated site's planar direction. Include only the respective arcs \([-t,-t+1/100]\) and \([t-1/100,t]\) (radians). Their cross separation is at most \(2t\), with equality at the marked endpoints only. The cross maximum squared on these actual arcs is \(d^2+(1-\cos(2t))/2=1\). Both arcs strictly win the same dedicated cone (\(d/2>\sqrt2/6\)) and contact 0; they are high. The marked pair therefore lies in \(E_C\cap E_D\) and gives real return arrows, but only at actual endpoints. The claim that individual support feasibility erases every dedicated transition would be false. This is a boundary control, not an all-frame obstruction.

## Active ties at the small-slope limit

For \(0<a\le1/6\) take two full circles with \(\alpha=a,\ \beta=\sqrt{1/4-a^2}\), centres \(\pm an\), and opposite axial maps \(O_+=I,\ O_-=-I\), plus the four contacts. Squared norms are \(1/4+a^2\le5/18\); contact squared distances are at most \(5/18+3/8+2(5/8)(1/6)<1\). Cross-circle maximum is \(4a^2+1/2+2(1/4-2a^2)=1\), with cross matching \(v=-u\). Matched sites have identical axial projections, hence share every nearest label, including ties. For \(a<1/6\) neither sign recycles any core point. At \(a=1/6\) either sign recycles exactly the three seam phases of the corresponding circle. Each is an actual endpoint of the common-nearest matching. These new pins in the compact limit are real, and the squared cutoff still applies.

[controls.py](controls.py) checks exact rational squared bounds and basic projected-witness controls. Lean is independent of this replay.
