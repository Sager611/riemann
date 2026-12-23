# Exact controls

Use the contact and transverse coordinates from the [proof](REVIEW_REQUEST.md). These are actual admissible point sets, not unconstrained clause tables. Any completion gives compatible spherical support tables; escape for a displayed point set alone need not extend to its completion.

## A. Rank-three mixed obstruction in one frame, not all frames

At \(a=1/\sqrt8\) take the two-layer input with \(U=\{\pm e_1,\pm e_2\}\), \(n=e_3\). All noncontacts lie on the radius-\(R\) sphere. Within the first layer opposite pairs have squared distance \(1\), the other distinct pairs \(1/2\). The small layer's pair and every cross pair have squared distance \(1\); the contact formula in §2 checks the four contacts.

In the frame with sites \((\pm e_1\pm e_2\pm e_3)/\sqrt3\) of positive sign product and recycler \(+++\), all three positive axes are pinned at seams. Each antipode is therefore dedicated. The negative first and third axes share dedicated site \(-+-\), a unit conflict; the negative second and third share \(+--\). No \(C\)-edge is doubly pinned. The escape frame with \(+e_3\) dedicated passes by §2. This rules out counting one bad rolled geometry as all-frame failure.

## B. A genuinely hard forced edge

Put \(h=1/256\), \(S=1+4h\), \(\beta^2=1/4-2h-2h^2\), and \(\gamma=(1/4+2h)/(2\beta^2)\). Take two shifted contact vectors \(M_x=(S/2,S/2,0,0)\), \(M_y=(S/2,0,S/2,0)\). Let
\[
 b_x=\beta(-1,1,1)/\sqrt3,\qquad
 b_y=\beta(\sqrt3\gamma,c,-c),\qquad c=\sqrt{(1-3\gamma^2)/2}.
\]
Both have norm \(\beta\): \(0<\gamma^2<1/3\), and \(\sqrt3\gamma>c\) since \(9\gamma^2>1\). Recover \(w=(M-(1/4+h)\mathbf1)/\sqrt2\); the norm identity gives both defects \(h\) and contact distances squared \(1-M_i\). The two points share contact 1 and have squared distance \(1\) by the distance identity: \(M_x\cdot M_y-4h^2=1/4+2h=-2b_x\cdot b_y\).

Both directions satisfy the closed recycled \(+++\) inequalities \(x_1+x_2,x_1+x_3,x_2+x_3\ge0\), including exact zeros. Both heights exceed \(5/32\). Thus the frame fails with a double pin, and \(h^2>2^{-52}\) makes the edge hard for **every** axis. Recycling along \(b_x/\beta\) instead makes \(y\) strictly nonrecycled (its score along the recycler is negative); use \(D\) just on \(y\). This exact obstruction is to one frame only.

## C. Positive-defect soft unit link with far off-plane active endpoint

Take \(W=\{x,z\}\). Set \(M_x=M_{x'}=(1/2,1/2,0,0)\), \(\delta_x=\delta_{x'}=0,\ b_x=e_1/2,\ b_{x'}=-e_1/2\). Put \(h=1/256,\ S=1+4h,\ \beta^2=1/4-2h-2h^2\) as in B, and use
\[
 M_z=(0,0,S/2,S/2),\quad\delta_z=h,\quad b_z=\beta e_2,\qquad
 M_y=(1/3,1/3,1/3,0),\quad\delta_y=0,\quad
 b_y=-\frac{S}{12\beta}e_2+\sqrt{\frac13-\frac{S^2}{144\beta^2}}e_3.
\]
Use the same recovery of \(w\) with each point's own defect. All contact distances squared are \(1-M_i\). The distance identity gives squared distances \(1\) for \(xx',xz,x'z,zy\), \(2/3\) for \(xy,x'y\). Exactly \(xx',zy\) are common-nearest unit edges. The link \(xz\) is soft at \(n=e_3\) despite \(\delta_z=h\). The active \(y\) has \(|b_y\cdot e_3|>1/2\); \(B\) spans three. On \(|\theta-\pi|\le1/16\) both borrowers \(x,z\) have strictly negative recycler score (the two planar components of the recycler remain negative); hence they are unpinned throughout a \(1/8\)-radian interval. The soft roll deletion gives a joint passing frame. In fact any nonseam roll in that interval separates the two perpendicular \(W\)-directions in the planar quadrants.

The scalar fractions and finite sign transfer have [Lean source](DefectRoll.lean); the displayed embeddings, scores and cross-distance evaluations are exact paper controls.
