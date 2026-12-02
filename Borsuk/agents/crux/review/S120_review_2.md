# S120 review 2 (corollary, fresh reviewer; 2026-12-02T05:27:54.811Z)

**NO GAPS.** The identities and the extension to non-spherical points are valid.

1. **Coordinate identities.** Since
   \[
   |p|^2=|q|^2=|r|^2=\tfrac13,\qquad
   p\cdot q=q\cdot r=r\cdot p=-\tfrac16,
   \]
   and \(\sum_i\mu_i=1\),
   \[
   |a(x)|^2=\tfrac12|\mu(x)|^2-\tfrac16,\qquad
   |w(x)|^2=2|x|^2+\tfrac13.
   \]
   Thus \(|w(x)|\le1\) on the ball. Differences of barycentric coordinates sum to zero, giving
   \[
   |x-y|^2=\tfrac12|w(x)-w(y)|^2.
   \]
   Also \(w(p)=(e_p,0)\), so
   \[
   |x-p|^2=\tfrac12\bigl(|w(x)|^2+1-2\mu_p(x)\bigr).
   \]
   This proves the asserted contact-neighbour identity. For spherical \(x\), it also gives \(\mu_p(x)=1-|x-p|^2\ge0\), cyclically, proving the “in particular” clause.

2. **Contact neighbours and D3.** If \(y\sim p\), then
   \[
   0\le\mu_p(y)=\tfrac12(|w(y)|^2-1)\le0.
   \]
   Consequently \(y\) is spherical and \(a(y)\in[q,r]\). Cyclically, all contact neighbours are spherical. Moreover,
   \[
   N(p)\cap N(q)=\{r\},
   \]
   because the two vanishing barycentric coordinates force \(\mu=e_r\), and \(|w|=1\) then forces \(b=0\).

   For a precise application of D3, take
   \[
   Y=\{p,q,r\}\cup N_X(p)\cup N_X(q)\cup N_X(r).
   \]
   The set \(\sqrt3Y\subset S^3\) satisfies
   \[
   \langle\sqrt3u,\sqrt3v\rangle
   =1-\tfrac32|u-v|^2\ge-\tfrac12,
   \]
   with equality exactly for diameter edges. Its contact triangle sums to zero. Restricting to \(Y\) loses **no contact neighbours**, and scaling preserves their projection directions. Hence D3 supplies the required missing quarter for the original \(D_v\).

3. **Properties (b′) and (a′).** For an edge,
   \[
   \langle w(x),w(y)\rangle
   =\tfrac12(|w(x)|^2+|w(y)|^2-2)\le0.
   \]
   Since \(\langle\mu(x),\mu(y)\rangle\ge0\), this implies \(b(x)\cdot b(y)\le0\), proving (b′).

   If additionally \(b(x)=0\), the same inner product is nonnegative, hence zero. Both squared \(w\)-norms must therefore equal \(1\). Thus \(|\mu(x)|^2=1\); nonnegative coordinates summing to \(1\) force \(\mu(x)=e_k\). Therefore every non-contact point with \(b=0\) is isolated, proving (a′).

4. **Colouring, including interior points.** Relabel so \(D_p\) misses \(Q_1\). Two nonzero vectors in the same half-open quarter have strictly positive inner product, so (b′) excludes edges within each quarter—even when \(|w|<1\). The missing quarter protects colour \(1\) at \(p\); moving all non-contact \(Q_3\)-neighbours of \(q\) to colour \(5\) protects colour \(3\). Those moved vertices are mutually nonadjacent, and none is adjacent to \(r\), since \(N(q)\cap N(r)=\{p\}\). Isolated \(b=0\) non-contacts receive any colour.

   Thus all five classes are independent. Finiteness converts absence of diameter edges into diameter strictly below \(1\).

**Verdict:** The corollary and its proof are correct under the stated, assumed Lemma D3.
