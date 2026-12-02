# Lemma Q + Theorem R review 1 (2026-12-02T05:57:50.606Z)

**NO GAPS in Lemma Q, consequences (a), (b), or conditional Theorem R.** Interpret quarters as sectors of \(\Pi\setminus\{0\}\), since \(b=0\) is handled separately; “5 parts” means at most five nonempty parts.

## Preliminary identities — NO GAPS

The supplied identities give
\[
|w(x)|^2=1-2\delta_x,\qquad
|x-v|^2=1-\delta_x-\mu_v(x),
\]
and
\[
|x-y|^2=1-\delta_x-\delta_y-\langle w(x),w(y)\rangle.
\]
Thus admissibility implies \(\mu_v(x)\ge-\delta_x\), contact adjacency means equality, and an edge satisfies
\[
\langle\nu_x,\nu_y\rangle
=-\delta_x-\delta_y-\langle\mu_x,\mu_y\rangle.
\]
Also \(\langle\nu_x,\nu_y\rangle=2\langle b_x,b_y\rangle\).

## B1 — NO GAPS

Two negative coordinates force the remaining coordinate above \(1\), contradicting
\[
|\mu|^2\le |w|^2=1-2\delta\le1.
\]

## B2 — NO GAPS

Write \(a=\mu_p(x)\), \(t=\mu_r(x)\), and \(\mu_q(x)=-d<0\). Then \(d\le\delta\), \(a+t=1+d\), and
\[
(1+d)^2-2at+d^2
=a^2+t^2+d^2
\le1-2d.
\]
Rearrangement gives exactly
\[
at\ge2d+d^2=d(2+d).
\]
The positive product and positive sum imply \(a,t>0\). Each is at most \(1+d\), hence
\[
a,t\ge\frac{d(2+d)}{1+d}>d.
\]
Every inequality is valid.

## B3 — NO GAPS

A common neighbour of \(p,q\) has
\[
\mu_p=\mu_q=-\delta.
\]
If \(\delta>0\), B1 is contradicted. Therefore \(\delta=0\), \(\mu=(0,0,1)\), and
\[
|\nu|^2=|w|^2-|\mu|^2=1-1=0.
\]
The point is \(r\), which indeed neighbours both contacts. Relabelling gives the other two common-neighbour identities.

## Lemma Q

B1 makes the four cases exhaustive, allowing interchange of the endpoints and relabelling of contacts.

### (i) Both barycentric vectors nonnegative — NO GAPS

All terms in
\[
\langle\nu_x,\nu_y\rangle
=-\delta_x-\delta_y-\sum_v\mu_v(x)\mu_v(y)
\]
are nonpositive. Equality requires both depths zero and disjoint barycentric supports.

Both supports are nonempty subsets of a three-element set. Disjointness forces at least one to have size one. Its barycentric vector is \(e_v\); zero depth then forces \(\nu=0\), so that endpoint is a contact. Thus equality is excluded under the lemma’s hypotheses.

### (ii) Exactly one bulge point — NO GAPS

With \(\mu_p(y)=-d_y\),
\[
\begin{aligned}
\langle\nu_x,\nu_y\rangle
&=-\delta_x-\delta_y+d_y\mu_p(x)
-\mu_q(x)\mu_q(y)-\mu_r(x)\mu_r(y)\\
&\le-\delta_x-d_y(1-\mu_p(x))
-\mu_q(x)\mu_q(y)-\mu_r(x)\mu_r(y)
\le0.
\end{aligned}
\]
Here \(\mu_p(x)\le1\), while B2 gives \(\mu_q(y),\mu_r(y)>0\).

Equality forces
\[
\delta_x=0,\quad \mu_q(x)=\mu_r(x)=0,
\]
hence \(x=p\). More completely, equality also requires \(\delta_y=d_y\); the proof only claims necessary conditions, so omitting this additional condition is harmless. Equality is impossible for two noncontacts.

### (iii) Both beyond the same side — NO GAPS

B2 makes both remaining coordinates strictly positive at each endpoint. Consequently
\[
\langle\mu_x,\mu_y\rangle
=d_xd_y+\mu_q(x)\mu_q(y)+\mu_r(x)\mu_r(y)>0,
\]
which gives strict negativity of \(\langle\nu_x,\nu_y\rangle\).

### (iv) Beyond different sides — NO GAPS

Set \(a=\mu_r(x)\), \(t=\mu_r(y)\). Direct expansion gives
\[
\begin{aligned}
\langle\nu_x,\nu_y\rangle
&\le-d_x-d_y+(1+d_x-a)d_y+d_x(1+d_y-t)-at\\
&=2d_xd_y-d_ya-d_xt-at.
\end{aligned}
\]
B2 gives \(a>d_x\) and \(t>d_y\). In fact this yields the stronger bound
\[
\langle\nu_x,\nu_y\rangle
<2d_xd_y-d_xd_y-d_xd_y-d_xd_y
=-d_xd_y<0.
\]

The displayed common-\(c\) argument is also valid: take
\[
c=\min\left\{\frac{2+d_x}{1+d_x},\frac{2+d_y}{1+d_y}\right\}>1.
\]
Then \(a\ge cd_x,\ t\ge cd_y\), and \(2-2c-c^2<-1<0\). No equality case survives.

## Consequence (a) — NO GAPS

If a noncontact has \(b=0\), adjacency to another noncontact would contradict Lemma Q’s strict negative inner product. Adjacency to two contacts would, by B3 and relabelling, make it the third contact.

## Consequence (b) — NO GAPS

Two nonzero vectors in the same half-open quarter have angular separation strictly below \(\pi/2\), hence positive inner product. They cannot satisfy Lemma Q’s necessary condition for an edge between noncontacts.

## Theorem R — NO GAPS

Every proposed class is independent:

- **Class \(j\):** Its noncontact points lie in one quarter. Every neighbour of \(p\) in that quarter belongs to \(M_p\) and was removed.
- **Class \(j'\):** Identical argument with \(q,M_q\).
- **Other two quarter classes:** Their nonzero-\(b\) points are independent by (b).
- **Class \(5\):** Each of \(M_p,M_q\) is independent by (b); edges between them are excluded by hypothesis. Moreover,
  \[
  N(p)\cap N(r)=\{q\},\qquad N(q)\cap N(r)=\{p\}.
  \]
  Since contacts have \(b=0\), neither belongs to a quarter sector. Thus neither \(M_p\) nor \(M_q\) contains a neighbour of \(r\).
- **Added noncontacts with \(b=0\):** Their assigned colours differ from \(j,j'\), so those classes contain no contacts. By (a), these added points have no neighbours among any noncontact points, including one another.

The sectors partition all nonzero \(b\)-vectors, and all remaining points are explicitly assigned. Finally, admissibility bounds every distance by \(1\); independence excludes equality; finiteness makes the maximum distance strictly less than \(1\).

The \(M_p=\varnothing\) specialization follows immediately. The external D3/S120 identification and reported numerical experiment are not independently established by the supplied text; neither is needed for this conditional theorem.

**Overall: COMPLETE — NO GAPS in the requested proofs; universal existence of a cross-edge-free choice remains unproved.**
