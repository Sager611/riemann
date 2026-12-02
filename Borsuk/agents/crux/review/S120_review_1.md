# S120 review 1 (2026-12-02T05:26:29.304Z)

## Lemma D3 — NO GAPS

The algebra is correct:
\[
|y_W|^2=(1-\tau)^2+\tau^2-\tau(1-\tau)
       =1-3\tau(1-\tau),
\]
hence \(|\pi_y|^2=3\tau(1-\tau)\). Also
\[
\langle y_W,z_W\rangle
=1-\tfrac32(\tau+\tau')+\tfrac32\tau\tau',
\]
so
\[
\langle y_W,z_W\rangle+\tfrac12
=\tfrac32(1-\tau)(1-\tau').
\]
Dividing the compatibility inequality by the positive product of projection lengths gives exactly
\[
\cos\phi\ge
-\frac12\sqrt{\frac{(1-\tau)(1-\tau')}{\tau\tau'}}
=-\frac1{2\sigma_r(y)\sigma_r(z)}. \tag{C}
\]
Thus \(\phi\ge135^\circ\) implies \(\sigma_r(y)\sigma_r(z)\le1/\sqrt2\).

The angular assertions are correct for finite direction sets:

- Missing a **half-open** \(90^\circ\) arc is equivalent to a circular gap **strictly greater** than \(90^\circ\). A gap exactly \(90^\circ\) cannot accommodate such an empty arc: starting at its first endpoint includes that endpoint; starting later includes the second endpoint. Empty direction sets trivially satisfy the missing-quarter conclusion.
- If every gap is at most \(90^\circ\), every direction is within \(45^\circ\) of a set member. Apply this to the antipode of \(\pi_y\)'s direction to obtain separation at least \(135^\circ\).

All extrema exist and are positive. The three steps give
\[
s^*\le\frac1{\sqrt2u^*},\qquad
u^*\ge\sqrt2v^*,\qquad
v^*\ge\frac{\sqrt2}{s^*}.
\]
Consequently
\[
s^*\le\frac1{\sqrt2u^*}
\le\frac1{2v^*}
\le\frac{s^*}{2\sqrt2}<s^*.
\]
Every inequality direction and constant is correct.

## Theorem S120 — NO GAPS

D3 supplies precisely Tri120’s missing-quarter hypothesis. The assumed background lemma gives a proper five-colouring. The triangle ensures diameter \(\sqrt3\); finiteness ensures every nonempty colour class has diameter strictly smaller than \(\sqrt3\).

## Corollary — GAPS as literally worded: one repairable overstatement in (a′)

**All coordinate identities and the substantive extension are correct.** Since the contact Gram matrix is
\[
\tfrac12 I-\tfrac16 J,\qquad \sum_i\mu_i=1,
\]
we obtain
\[
\langle a,a'\rangle=\tfrac12\langle\mu,\mu'\rangle-\tfrac16,
\]
and therefore
\[
|x-y|^2=\tfrac12|w(x)-w(y)|^2,\qquad
|x|^2=\tfrac12|w|^2-\tfrac16,
\]
\[
|x-p|^2=\tfrac12(|w|^2+1-2\mu_p).
\]
Thus the ball condition gives \(|w|^2\le1\), and contact adjacency gives
\[
\mu_p=\frac{|w|^2-1}{2}.
\]
With \(\mu_p\ge0\), necessarily \(\mu_p=0\) and \(|w|=1\). Hence all contact neighbours are spherical. Restricting to the contacts and their neighbours, then scaling by \(\sqrt3\), legitimately applies D3 with unchanged direction sets. Two zero barycentric coordinates also give the required common-neighbour identities.

For arbitrary adjacent points,
\[
\langle w,w'\rangle=\frac{|w|^2+|w'|^2-2}{2}\le0,
\qquad
2\langle b,b'\rangle
=\langle w,w'\rangle-\langle\mu,\mu'\rangle\le0.
\]
So (b′) is correct.

**The overstatement:** (a′) says adjacency would force *both* endpoints to have \(b=0\). That does not follow. A contact \(p\), for example, is adjacent to
\[
z=(q+r)/2+b,\qquad b\in\Pi,\quad |b|=1/2,
\]
which is spherical and has \(b\ne0\).

**One-line repair:** If the original endpoint \(x\) has \(b(x)=0\), adjacency gives
\[
0\le\langle\mu,\mu'\rangle
=\langle w,w'\rangle\le0.
\]
Both \(w\)-norms must therefore equal \(1\). For \(x\), this means \(|\mu|^2=1\); nonnegative barycentric coordinates summing to \(1\) then force \(x\) to be a contact, contradicting its assumed non-contact status. No vanishing of the neighbour’s \(b\)-component is needed.

With that correction, planar non-contacts are isolated and Tri120’s colouring transfers. The spherical special case also holds: \(|w|^2=1\) and \(|x-p|^2\le1\) imply \(\mu_p\ge0\), cyclically.

**Overall verdict: D3 and S120 are gap-free; the corollary is valid after correcting the unnecessary “both endpoints have \(b=0\)” assertion in (a′).**
