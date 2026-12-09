# Open3: exclude competing reserves across two contact gaps

Fresh review requested. The previous eight-ray competing-reserve graph cannot occur, even with arbitrary transverse phases. Below \(r=329/1000\), a whole input has at most one pair of owners with any far edge of transverse angle ≤60°. A separate whole-row bound forbids a vertex from having ≤90° far neighbours in both other owners. Together these settle the three-hard case if all nearest phase matches are nonfar, and also when those phases align coherently, but not all ≤3 cases.

## Setup and common angle envelope

Use the reviewed `REVIEW_REQUEST.md` setup and aligned-chord exclusion (R1x). In particular at \(T=999/1000\), finite admissible \(X\subset B(0,\sqrt r)\) has diameter ≤1 and includes three contacts whose plane \(W\) contains 0 in their convex hull. Fixed closed nearest-contact owners; patch \(|b_x|>1/4\) on the orthogonal plane. Far = distance ≥T. The existing same-owner cutoff makes every 120° sector independent throughout the band studied in §1.

Write \(R=\sqrt r, h=1/16, C=\sqrt{r-h}, \epsilon=1-T^2\). At any patch point write \(s=|x|^2,a=|u_x|,b=|b_x|\); thus \(b>1/4\), \(a\le C\), \(s\le r\). The caps give \(u_x\cdot q\ge-k(s)\) for any unit contact bearing \(q\), where \(k(s)=(1-r-s)/(2R)\). The contact gaps are in \([360-2M,M]\), \(M=\arccos(1-1/(2r))<132°\) on the whole row (at the bottom \(c=1/(2r)-1<\cos48°\)). Each closed owner arc is between adjacent contact bisectors, allowing endpoints.

Take adjacent owners at 0 and \(g\), with other contact gaps \(g_1,g_2\) in cyclic order. The W bearings \(t,v\) of points in those owners unwrap to \([-g_2/2,g/2]\), \([g/2,g+g_1/2]\). If \(k(s_i)/a_i<1\), put \(A_i=90°+\arcsin(k(s_i)/a_i)\). Whenever \(A_1,A_2<156°\), the cap angle to the *other* owner contact bounds \(g-t\le A_1\), \(v\le A_2\): both unwrapped angles are nonnegative and at most \(3M/2<198°<360°-A_i\), so they cannot satisfy the cap angle by wrapping the other way. In particular \(0\le v-t\le A_1+A_2-g\), and the shorter W angle is ≤\(v-t\).

## 1. One risky pair below .329; original eight-ray obstruction impossible

**Contact-gap lemma.** For \(1521/5000\le r\le329/1000\), a pair of distinct owners with contact gap \(g\ge114°\) cannot have a far edge with transverse angle ≤60°.

For a putative edge, using \(2bb'\cos60°\ge h\) gives \(T^2\le s+r+2a C-h\). At either endpoint

\[
\frac{k(s)}a\le \frac CR - \frac{h-\epsilon}{2Ra}
\le \frac CR-\frac{h-\epsilon}{2RC}<\frac45,
\]

by \(C/R<9001/10000\), \(2RC<3/5\), and \(h>\epsilon\). Thus \(\psi=\arcsin(k/a)<54°\) (\(\sin54°=(1+\sqrt5)/4>4/5\)). Throughout, \(\psi>30°\), since \(k(s)\ge k(r)\) and \(k(r)/C>1/2\) (square the inequality at \(r=329/1000\); the ratio decreases with radius). Use the angle envelope with \(A_i=90°+\psi_i\). The W angle is at most \(180°-(114°-\psi_1-\psi_2)\), with positive angle deficit. Write \(G=114°\). The squared distance is bounded above by

\[
U(s_1,b_1,s_2,b_2)=s_1+s_2+2a_1a_2\cos(G-\psi_1-\psi_2)-b_1b_2,\qquad a_i=\sqrt{s_i-b_i^2}.
\]

**Saturate both endpoints in this bound.** Holding endpoint 1 fixed, let \(J=G-\psi_1\in(60°,84°)\), \(k_2=k(s_2)\), \(L_2=\sqrt{a_2^2-k_2^2}\). Then \(a_2\cos(J-\psi_2)=L_2\cos J+k_2\sin J\). Increasing \(s_2\) at fixed \(b_2\) increases \(L_2\), decreases \(k_2\) at rate \(-1/(2R)\), and changes \(U\) at rate \(\ge1-(a_1/R)\sin J>0\). After setting \(s_2=r\), decreasing \(b_2\) to 1/4 increases \(L_2\) and reduces the penalty \(b_1b_2\), hence increases the bound. Repeat with roles reversed. These scalar changes preserve \(30°<\psi_i<54°\): increasing \(s_i\) or decreasing \(b_i\) reduces \(k/a\), whose lower bound is always \(k(r)/C>1/2\). They need not be changes to actual vertices.

Hence \(U\le 2r-h+2c(C^2-2k^2)+4d kL\) with \(c=\cos114°, d=\sin114°, k=k(r), L=\sqrt{C^2-k^2}\). This last expression is strictly below \(T^2\). Exact check: use \(-407/1000\le c\le-406/1000\), \(d\le457/500\) by the Taylor bounds for sin/cos of 24° and \(333/106<\pi<22/7\). The expression is affine in \(c\), and \(kL>0\). At both rational endpoints of \(c\) put

\[
P=4c+r[4(T^2+h)-8c(2-h)]+8(c-1)r^2.
\]

This equals \(4r[T^2-2r+h-2c(C^2-2k^2)]\). The needed comparison follows from \(P>0\) and \(P^2-16(457/500)^2(1-2r)^2(4r(1-h)-1)>0\), since \(4r k^2=(1-2r)^2\), \(4r L^2=4r(1-h)-1\). The Bernstein coefficients of \(P\) are positive on the radius interval; those of the quartic on its eight equal closed subdivisions have minima >971/10⁶ and >935/10⁶ at the two respective cosine endpoints. `onegap.py` checks coefficients via \(b_i=\sum_{j\le i}q_j\binom{i}{j}/\binom{n}{j}\) for affine-transported power coefficients \(q_j\). This proves the contact-gap lemma.

**Gadget exclusion.** At most one contact gap is <114°, because otherwise the third would exceed 132°. Thus all transverse-≤60° far edges use at most one owner pair. In the proposed gadget, A₂ far to all three equilateral B rays forces such an edge in A–B (nearest B ray). The wide C pair, with angle ≥120°, cannot both have A₂ as their unique nearest hard ray: that would put both in the same open 120° nearest sector. Consequently at least one C point has a nearest ray in \(\{A_0,A_1\}\); the forced four A–C edges include this second ≤60° edge in a different owner pair. Contradiction. No assumptions on other patch edges, non-owner colours, or particular relative phases. No actual eight-ray coordinates and no adaptive failure on this input exist.

## 2. Whole-row 90° star exclusion

On \([1521/5000,1/3]\), any vertex's far neighbours at transverse angle ≤90° belong to at most one other owner. More precisely, if the neighbour's contact is next CCW, the vertex's W angle \(t\) relative to its own contact must be strictly negative. Reflect for the preceding contact. Same-owner far angles already exceed 118.9° (reviewed `../xcross/REVIEW_REQUEST3.md` §1).

For a far pair at transverse angle ≤90°, \(T^2\le s+r+2a C\) gives \(a>31/100\), using \(C<521/1000\) and \(r\le1/3\). Thus \(k(s)/a\le C/R+\epsilon/(2Ra)<\cos24°\), using \(C/R<451/500\), \(R>11/20\), and the cosine Taylor lower bound. The envelope applies (\(A_i<156°\)). If \(t\ge0\) then the W angle is at most \(A_2\), so \(-u_x\cdot u_y\le a_x k(s_y)\). Discard the nonpositive transverse contribution; the squared distance is bounded by

\[
s_x+s_y+\frac{a_x}{R}(1-r-s_y)
\le 2r+(1-2r)\frac CR
\le \frac23 +\frac13\cdot\frac{451}{500}<T^2.
\]

The first bound is increasing in \(s_y\) because \(a_x<R\), so set \(s_y=r\), then use \(s_x\le r,a_x\le C\). This contradiction proves the sign requirement including closed owner ties. Neighbours in both other owners would require opposite strict signs at one vertex.

## 3. Three hard owners: what closes and what remains

At lower radii \(r\le329/1000\), let each owner have exactly three patch bearings at exact 120° spacing. A hard fan permits any bijection between its rays and its three labels. Think of each owner's phase modulo 120°.

- **Coherent:** if the three phases fit in a closed arc of length 60° modulo 120°, align slots using these representatives. Every cross match has angle ≤60°, so only one owner pair can contain a far match (§1), and within that pair at most one by the reviewed two-aligned-pair exclusion. Choose that slot as contact and the others as reserves.
- **Incoherent, all nearest pairs safe:** otherwise the three cyclic phase gaps \(d_1,d_2,d_3\) are <60° and sum to 120°. A cut in gap \(d_i\) matches this pair at separation \(120°-d_i\) and the other two pairs at their nearest separations. At least two gaps are ≥30°. For such two gaps, the corresponding long matchings have angles ≤90°. They cannot each contain ≥2 far edges: their shared owner would have a vertex incident to both by pigeonhole, contradicting §2. Use a cut for a long matching with ≤1 far edge, so at least two aligned slots are fully safe. Use those as reserves.
- **Exact abstract residual:** one unsafe nearest match may still defeat all fan labellings even under both new geometry constraints viewed as graph restrictions. The eight-site two-\(K_{2,2}\) core in `MINIMAL_FAILURES.md` obeys them. This is not a geometric counterexample; testing that core needs a new inequality coupling near and non-nearest matches or a certified admissible lift. A third hard owner cannot be inferred harmless solely from the original eight-ray exclusion. The mixed forced-pole cases with ≤3 per owner are not all addressed either.

The geometric exclusions hold on any such set, not just finite inputs. For the sparse selector keep the original ≤9 hard patch vertices and one supporting contact triple on each finite sample; freeze global owners/exterior and use the same T with the reviewed finite-margin compactness bridge. Class diameters ≤T<1; no limiting fan or general Open3 assertion.

## Exact replay

With COMMON's single-thread/offline environment, use `bash .scratch/memcap.sh 290 75 uv run --no-project --with numpy python -B -O Borsuk/agents/x3sel3/SCRIPT.py` for `onegap`, `near_match`. The `onegap --mutate` uses a 113° comparison and must reject at the polynomial margin. `near_match.py` checks all permitted fan permutations, every edge/vertex deletion of the abstract cores, and their moderate-neighbour conditions. No external data or computations.
