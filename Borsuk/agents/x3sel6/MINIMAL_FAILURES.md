# Exact failed subrules at T = 999/1000

## Frozen fork and irregular extension (not adaptive failures)

Use the [six patch rows, contacts, and scale of the four-blocker fork](../x3sel5/MINIMAL_FAILURES.md#four-essential-blockers-for-a-frozen-pair-not-the-adaptive-selector). For the extension append, before normalizing by \(\sqrt{99877701/10^8}\), the row \(((5069/10000)S_{1/40}E_0,(251/1000)S_{-1/500}E_1)\). It has owner 0, adds only far edge 06 and leaves the exact radius \(32001649/99877701\) unchanged. Owner 0 now has cyclic gaps \(\alpha,120^\circ,240^\circ-\alpha\), \(\alpha=2\arctan(\sqrt3/500)\in(0,90^\circ)\); no closed 120° arc covers its bearings.

Actual list deletions: none. Freezing the two singleton owners at 3 and 4 retains the inherited four-blocker failure. The new row is redundant; the minimal failed extension is the original six rows, whose single-deletion repairs are given in the linked table. No new minimal frozen failure. Unfreezing the anchors permits `(2,1,0,0,4,4)` on the fork and `(2,1,0,0,4,4,0)` on the extension. The owners of the two anchors can leave both reserves empty by giving each anchor its own colour; this works for arbitrary support of the third owner, not only the checked extension.

## Repeated same-signed 96° matches are possible (four patch vertices)

In the contact plane use orthonormal coordinates. In the transverse plane use the two equilateral basis vectors and \(S_t\) as above. Put \(c=(1-t^2)/(1+t^2),s=2t/(1+t^2),t=2811/5000\). Contacts are `(c,-s)`, `(c,s)`, `(-1,0)` with zero transverse projection. Set

\[
(a,x,y,b)=(7513/10000,447/1250,1651/2000,873/2000),\qquad v=bE_0,\quad w=S_{641/1000}v.
\]

Patch rows in order: `((0,-a),v)`, `((x,-y),S v)`, `((x,y),w)`, `((0,a),S w)` where \(S\) is the +120° rotation. Divide all rows by \(\sqrt{2(1+c)}\). The contacts balance with weights \((1,1,2c)/(2+2c)\), hence certify squared radius \(32901721/10^8\). Two contact pairs attain diameter one; all pair distances and depths are checked exactly.

Strict owners `(0,0,1,1)`; exact far edges `02 13`. The two matched angles are both \(\phi\in(90^\circ,96^\circ)\) with the same sign (positive spin), and the long cross 03 has angle \(240^\circ-\phi>144^\circ\). Thus the proposed 96°/96°/144° exclusion fails with exactly four vertices, the minimum for two disjoint matches. Actual frozen deletions: colour 1 at 0 and 1; colour 0 at 2 and 3; no other deletions. The fan `(0,4,1,3)` is admissible; it remains valid after any deletion with the same contacts. This bars the wide-cut shortcut, not the adaptive selector or actual-list colouring.
