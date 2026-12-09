# Compact hub-ring trial and exact escape

Fix transverse unit axis \(n\), \(t=\pm1\), and \(v\in S(n^\perp)\). Append all displayed points to the four contacts, using the original \((\lambda,b)\) chart. The axial part of a point is \((\lambda-\mathbf1/4)/\sqrt2\).

| Point | \(\lambda\) | \(b\) |
|---|---|---|
| \(x_t\) | \((1/2,0,1/2,0)\) | \(tn/2\) |
| \(y_v\) | \((0,3/4,0,1/4)\) | \(\sqrt3 v/4\) |
| \(q_{t,v}\) | \((1/2,1/2,0,0)\) | \(tn/4+\sqrt3 v/4\) |

All have zero deficit. The unit pairs among them: \(x_+,x_-\); every \(x_t,y_v\); every \(q_{t,v},q_{-t,-v}\); \(q_{t,v},x_{-t}\); and \(q_{t,v},y_{-v}\). Indeed the contact part \(\lambda\cdot\mu\) in the unit test \(\lambda\cdot\mu+2b\cdot c=0\) is respectively \(1/2,0,1/2,1/4,3/8\); the indicated pairs minimise their transverse dots, and two equatorial points have distance at most \(\sqrt3/2\). These checks also give admissibility; cross distances to contacts are \(\le1\) by simplex nonnegativity. The unit triples \((q_{t,v},x_{-t},y_{-v})\) exclude a radius-1/2 noncontact ball.

**Failure on the axial frame.** Set the recycled site at \(n\). Fix a dedicated site \(f_j\), and write \(v_j=(f_j+n/3)/(2\sqrt2/3)\). Then \(x_-\) is on all three closed dedicated cones, and \(y_{v_j}\) is strictly in \(D_j\). The hub \(q_{+,-v_j}\) is strictly in \(D_0\): its unit transverse direction \(n/2-\sqrt3 v_j/2\) has score \(1/2\) there, score \(-1/6-\sqrt6/3\) at \(f_j\), and \(-1/6+\sqrt6/6<1/2\) at the other two sites. The hub's two contact branches force \(x_-\) (nearest 0 branch) and \(y_{v_j}\) (nearest 1 branch) to the same dedicated label \(j\), prohibited by their unit edge.

**Exact tilted escape for the entire compact input.** In the frame with sites proportional to \((+++),(+--),(-+-),(--+)\), choose \(n=(4,4,-1)/\sqrt{33}\), which is just an orientation of the given axis relative to the fan. Then \(n\) is strictly in \(D_0\) and \(-n\) strictly in \(D_3\). For unit \(b\in D_0\), \(n\cdot b\ge-1/\sqrt{33}>-1/2\) using \(b_1+b_2\ge0\); for \(b\in D_3\), \(n\cdot b\le1/\sqrt{33}<1/2\). Thus lower hubs never recycle, and upper hubs are absent from \(D_3\). Also \(D_3\) contains no equatorial direction: in it \(b_1,b_2\le b_3\), \(b_1+b_2\le0\), so \(b_1+b_2=b_3/4\) would give \(b_3\le0\) and \(b_3/4\le2b_3\), forcing \(b=0\).

Contact for \(x_+\), dedicated for \(x_-\), and default guard (contact in \(D_0\), dedicated elsewhere) for both circles, on each closed branch. No hub–equator unit pair fits one cone (transverse cosine \(-\sqrt3/2<-1/\sqrt3\)); no opposite hub pair fits one pointed cone. The pole–hub exclusions above handle matching labels, and the equator avoids the dedicated pole's cone and does not share either contact label of the recycled pole. Each contact-to-high shared label has subunit distance by the low estimate. The compact parts cover all branches. Thus the analogous continuum mechanism is not an all-frame obstruction either.
