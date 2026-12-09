# Open3: the nine-ray lift is impossible; one hard owner now closes

Fresh review requested. At \(T=999/1000\) and \(1521/5000\le r\le329/1000\), the nine-ray mixed countermodel in RR2 cannot lift to an admissible set. Chord estimates close **one hard triple with two soft owners of size ≤3**, including competing poles and coincident leaves. With two hard triples the wide-candidate branch also closes when nearest matches are safe. The remaining lower mixed branches are specified in §5; no unrestricted multiplicity or upper-loan claim.

## 1. Depth-limited directional turns

Use notation and fixed closed owners from [RR1](REVIEW_REQUEST.md). Write \(\epsilon=1-T^2\), \(L=1/4\), \(c=1/(2r)-1\), and \(\lambda=\cos(3M/2-180^\circ)=(1+2c)\sqrt{(1-c)/2}\). Suppose \(x,y\) have different owners and \(y\) already has a patch far neighbour at b-angle \(\le90^\circ\) (any owner). That edge needs \(T^2\le2r+2C a_y\), hence
\[
 b_y\le D(r)=\sqrt{r-((T^2-2r)/(2C))^2}.
\]
If the W bearing of \(x\) points toward the contact of \(y\) (including zero deflection), their pair is **not far** at b-angle \(\phi\) with \(\cos\phi\ge-2/15\). To see this use RR1 §4's directional cap \(-u_x\cdot u_y\le a_x k_y/\lambda\), valid even on the wrapped branch. Then
\[
 |x-y|^2\le2r+(1-2r)\sqrt{1-(b_x/R)^2}/\lambda+2b_x D(r)(2/15).
\]
Indeed \(a_x/(R\lambda)\le C/(R\lambda)<1\), so saturate the norm of \(y\) in the cap expression and use the upper norm of \(x\). The displayed expression decreases for \(b_x/R\ge (1/4)/R>2/5\): the magnitude of the negative derivative term is at least \((1-2r)(2/5)\ge2/15\), and the positive term is at most \(2r(2/15)\le4/45\). Substitute \(b_x=L\). `turn_check.py` verifies on 256 closed subdivisions both \(C/(R\lambda)<1\) and the strict upper bound <\(T^2\). A zero W projection cannot evade the bound (its W dot product vanishes).

**Nine-ray exclusion.** Use indices of [the abstract core](MINIMAL_FAILURES.md#mixed-abstract-core-not-geometry). Edge `56` at 67° bounds the depth of 5. With this bound edge `58` at 96° (<\(\arccos(-2/15)\)) forces 8 away from B. Edge `18` at 82° forces 8 away from A by the reviewed 90° directional lemma. Since A,B are the two other owners, one of them lies on each side of C: these strict W signs are incompatible. This contradicts a necessary subsystem of the full placement with all distances capped at 1. No realisation exists and no adaptive recolouring or actual deletion is claimed for that core.

## 2. Opposite signed, wide matches

Let \(x_1,x_2\) have one owner, \(y_1,y_2\) another, with each transverse bearing pair of separation ≥120°. Orient the y bearings at \(0,\theta\), \(120^\circ\le\theta\le180^\circ\), and the x bearings at \(p,\theta+q\), where \(p,q\) have opposite signs, \(|p|\in[36^\circ,60^\circ]\), \(|q|\in[60^\circ,84^\circ]\). Then the two matches \(x_i y_i\) cannot both be far. (The index names can be exchanged, reversing the angular orientation if needed.)

At a proposed far match with \(2b_xb_y\cos\phi\ge h\), use \(h=1/16\) for the first and \(h=1/80\) for the second (\(\cos84^\circ>1/10\)). In RR1's notation the cap ratio obeys
\[
 p_x\le\min\left\{C/R-(h-\epsilon)/(2Ra_x),\ (1-r-L^2-a_x^2)/(2Ra_x)\right\}
 \le P_h=C/R-(h-\epsilon)/(2R a_h),\quad a_h=\sqrt{T^2-2L^2+h}-C.
\]
The two branches respectively increase and decrease in \(a_x>0\); their positive intersection is \(a_h\). Write \(\Psi_h=\arcsin P_h\), \(\delta_h^*=\arccos((T^2-2r+h)/(2C^2))\). For adjacent owner contacts at \(0,g\), unwrap W bearings \(t_i,v_i\) as in RR1. Caps and that packet's endpoint saturation show
\[
 g-90^\circ-\Psi_{h_i}\le t_i\le\delta_{h_i}^*+\psi_*-90^\circ,
 \qquad
 90^\circ+g-\psi_*-\delta_{h_i}^*\le v_i\le90^\circ+\Psi_{h_i}.
\]
For example, \(t_i\le\delta_{ii}+\psi_{y_i}-90^\circ\), and saturate \(y_i\) in the sum, then \(x_i\) in \(\delta\). The lower v-bound follows symmetrically. Thus each signed difference within either owner is bounded above by one of \(\delta_{h_i}^*+\psi_*+\Psi_{h_j}-G\), \(i\ne j\). Each expression lies in \((-180^\circ,180^\circ)\) (\(G\in(96^\circ,120^\circ]\), \(\delta_h^*,\psi_*,\Psi_h\in[0,90^\circ]\)). `turn_check.py:_chord_cos` evaluates the cosines by pair addition with the left-endpoint lower \(G\), and proves both are >\(\cos36^\circ\). This gives within-owner W bearing differences <36°. Since all endpoints have \(.31<a<C<.517\), each squared W chord is at most \((.207)^2+2(.329-L^2)(1-4/5)\).

The shifts must point *outwards*: an inward shift would give directed gap \(\theta-|p|-|q|\in[-24^\circ,84^\circ]\), not wide. Hence the directed x gap \(\theta+|p|+|q|\) is in \([120^\circ,240^\circ]\), by wide separation and the fact it is <360°. Off-diagonal angles have nonpositive cosine since their unwrapped angles lie in \([120^\circ,264^\circ]\). The matched cosines are nonnegative. Therefore the transverse chord dot product, expanded in the four depths, is bounded below by taking each depth \(L\). The normals of the constant-depth chords differ by at most \(\tfrac12||p|-|q||\le24^\circ\); each length is ≥\(\sqrt3 L\). Their dot product is >\(3L^2(9/10)=27/160\). After subtracting the W chord bound (Cauchy–Schwarz), the full chord dot product still exceeds \(\epsilon\), contrary to \((x_1-x_2)\cdot(y_1-y_2)\le\epsilon\) from the matched far lengths and the off-diagonal diameter cap.

## 3. Close both competing soft poles with one hard triple

Keep the actual own and reserve colours, fixed owner ties and half-open fans; every sector in this band is independently safe. Use [RR2 §2](REVIEW_REQUEST2.md#2-one-hard-triple-the-residual-universal-pole) up to its universal-pole residual: otherwise choose nonuniversal reserve candidates and use the reviewed two-slot repair. Write A for the hard triple \(H\), B for the soft owner with unique universal pole \(x\), and C for the other soft owner. If C needs a reserve choose any sole-reserve candidate \(z\); otherwise use the previous single-pole escape. Let the hard rays \(H_0,H_1,H_2\) have bearings 0°,120°,240°, with \(H_0\) a nearest ray to \(x\). Orient so the bearing of \(x\) is \(u\in(36^\circ,60^\circ]\) (RR1 cosine ceiling; \(\cos36^\circ>4/5\)). Reflection is only for angle arithmetic, not a change of the half-open convention. The two leaves of B have bearings in \([u+120^\circ,u+240^\circ]\) and mutual span <120°.

**Shared hard mate.** Every leaf \(y\) with bearing ≥180° can use \(H_2\), by the reviewed wide-aligned exclusion applied to nearest pairs \(xH_0,yH_2\). A leaf in \([u+120^\circ,180^\circ]\) can use \(H_1\) by that same exclusion, and also \(H_2\) by §2: orient the y-chord of §2 from \(H_2\) to \(H_0\) along 120°; the assigned shifts of \(y,x\) are respectively \(-(240^\circ-\operatorname{bearing}(y))\) and \(+u\). The former has magnitude in \([60^\circ,120^\circ-u]\subset[60^\circ,84^\circ]\), the latter in \([36^\circ,60^\circ]\). Therefore both leaves share \(H_2\). For distinct leaf bearings this removes both failures in RR2's table. Its same-reserve or split switch works on either angular orientation: with distinct bearings choose the split strictly between them; with a shared reserve relabel their safe contact sector, which already excludes \(x\).

**Coincident leaf bearings.** The only remaining bad menu would have both leaves forced to the same label, \(S_z=\{H_2\}\), and at least one far edge \(zy\) to a leaf. If the common bearing is ≤180°, they can instead share \(H_1\). Otherwise the common bearing lies in \((180^\circ,300^\circ]\). The A–C owner pair is nonrisky because the universal pole forced a near edge in A–B; hence \(S_z=\{H_2\}\) puts z in the nearest arc \((180^\circ,300^\circ)\). In fact it lies in \((210^\circ,270^\circ)\): otherwise \(zH_1\) or \(zH_0\) is moderate (≤90°) and that same hard ray has a moderate far edge to \(x\) in B. Now \(zy\) is moderate, forcing z's W direction away from B, towards A. Both \(H_0,H_1\) have a moderate far edge to \(x\), so their W directions point away from B, towards C. When two vertices face each other's contacts in this sense, the owner cones put their W separation at most the intervening contact gap \(g\le M\), including ties. For the supposed far edges \(zH_0,zH_1\) at least one b-angle is ≤120° (their sum is 240°). Such a facing pair cannot be far: Cauchy–Schwarz and the lower depth give
\[
 d^2\le s_x+s_y+2c(a_xa_y+b_xb_y)-2(c-1/2)b_xb_y
 \le 1-(c-1/2)/8<T^2,
\]
using \(c\ge171/329\). Contradiction. This closes the shared-reserve menu even with coincident rays. No other list colours or loans are used.

Compact bridge as in RR1: on each finite sample keep the full ≤9 patch set and contacts; the same uniform \(T\) and fixed exterior give a colouring with diameters ≤T on the compact set. The result does not assert a limiting fan.

## 4. Same-signed near-to-middle matches at a hard gap

Let two rays of one owner be 0°,120°, and two rays of a different owner be \(u,120^\circ+v\) with \(36^\circ<u\le60^\circ\), \(60^\circ\le v\le120^\circ-u\). Both matched edges cannot be far. The far-angle ceiling excludes \(\cos u\ge4/5\). In §2's W bound take \(h_0=2L^2\cos u,\ h_1=2L^2\cos(120^\circ-u)\le h_0\), valid since \(v\le120^\circ-u\). The far condition gives every endpoint \(a\ge (T^2-2r+h_1)/(2C)\). With \(\gamma\) a common lower bound for the cosines of the two signed spreads in §2, the squared W chord is at most \([C-(T^2-2r+h_1)/(2C)]^2+2C^2(1-\gamma)\). This use of the spread remains safe even if a signed bound is negative: the absolute bearing difference is bounded by the greater of the two spreads, which is then nonnegative.

Expand the transverse chord dot product. The two depths at the 0° and \(120^\circ+v\) sites have nonnegative coefficients, so lower both to \(L\). For depths \(a,b\) at the \(u,120^\circ\) sites respectively, the result is at least
\[
 La\cos u+(L-a)b\cos(120^\circ-u)+L^2\cos(60^\circ-u),
\]
using \(\cos v\ge\cos(120^\circ-u)\) and \(-\cos(120^\circ+v)\ge\cos(60^\circ-u)\). The minimum of this bilinear bound on \([L,.39]\times[L,.483]\) is at a corner (near depth from the reviewed aligned-pair proof, moderate depth from \(a_W>.31\)). `turn_check.py:_same_signed` compares all four corners to the W chord bound plus \(\epsilon\) on 256 radius slabs ×32 cosine cells enclosing \(\cos u\in[1/2,4/5]\). Impossible cosine boxes are discarded via RR1's far envelope. As in §2 this contradicts the off-diagonal cap. In particular a universal pole at \(u\) now gives the leaf the additional mate \(H_1\) up to bearing \(240^\circ-u\), inclusive.

## 5. Two hard owners: safe nearest matches and two wide candidates

Let the two hard triples be \(A_i=120i\), \(B_i=120i+d\) in b-angle, \(0\le d\le60^\circ\), with all three aligned pairs \(A_iB_i\) nonfar. Suppose the soft owner C has two eligible sole-reserve candidates at b-angle ≥120° and each candidate is nonfar to its nearest A and B rays (including tied rays). Then some candidate can reserve with a compatible A–B pair; any other aligned pair disjoint from those endpoints supplies the second reserve, since there are three aligned pairs and at most two are hit. The wide hypothesis holds for two sole-reserve candidates by the reviewed lower soft classification; in particular it applies to a soft owner of two points needing a reserve.

**Force the three gaps.** Assume both candidates fail. A candidate in any \([120i+d-60,120i+60]\) has a safe aligned pair, so each is in an open gap \(J_i=(120i+60,120i+60+d)\). They are in different gaps (each has width ≤60°); rotate indices and exchange the candidates so the bearings are \(60+s,180+t\), \(0<s,t<d\). Failure demands both middle edges \(A_1B_0,A_2B_1\) (angle \(120-d\)), and edges from the first candidate to \(A_0,B_1\) (angles \(60+s,60+d-s\)), second to \(A_1,B_2\) (angles \(60+t,60+d-t\)). Each follows by taking the other endpoint of the corresponding intended AB pair as a known safe nearest mate. If \(d\le30\), either candidate has two moderate far neighbours in distinct owners, impossible. Thus middle edges are moderate, forcing \(60+d-s>95\), \(60+t>95\) by the directional bound at \(B_1,A_1\), respectively. The other edges \(60+s,60+d-t\) are now <85°, so the candidate endpoints themselves are shallow. The weighted turn in §1 strengthens the first two lower bounds to >97° (checked \(\cos97>-2/15\)). Thus \(37<d\le60\), and both outer spokes have angle \(<d+23\).

**If \(d\ge45\).** Use RR1 §2's four-point bound on the two middle far edges. The proof of the signed angular bounds on the long pair uses the *contact cap* for \(e_{21}\), not the far hypothesis on pair 21. Thus the same checker with the near-edge prefilter **disabled** rules out the two middle edges alone for \(\beta=d\in[45,60]\), with the fourth-pair cap at transverse angle \(120+d\), and no lower bound on either unmatched pair. `wide_check.py` verifies 4,205 dyadic boxes.

**If \(37<d\le45\).** The RR1 saturation argument with actual contact gap \(g\) gives \(g\le2\psi_*+\arccos[(T^2-2r+2L^2\cos\phi)/(2C^2)]\) for a far edge \(\phi\le90\). Apply with \(\phi=120-d\) and twice with \(d+23\), increasing the latter two angle bounds if needed. Their sum must be at least 360°. `wide_check.py:_gaps` instead certifies that sum <360° by its negative sine on 256 radius slabs ×48 cosine cells. The sum lies between 180° and 540° (\(30<\psi_*<60\), all deficit arccosines in \([0,60)\)), so the sign proves the claim. This contradiction covers the 45° boundary as well.

**Scope.** Lower two-hard mixed cases remain when a nearest match is unsafe or when C has only one eligible pole (and that pole is unplaceable). If C needs no reserve, the reviewed nearest matching suffices. The exact unresolved condition is [RR2's disjoint-pair gate](REVIEW_REQUEST2.md#1-two-hard-triples-disjoint-compatible-pairs), not just realisability of one abstract graph. These sparse selections have the same finite-margin compactness bridge as §3.

## Replay

With COMMON's environment: `bash .scratch/memcap.sh 290 40 uv run --no-project --with numpy python -B -O Borsuk/agents/x3sel4/SCRIPT.py` for `turn_check`, `wide_check`. Their `--mutate` runs must fail at the widened turn bound and widened three-gap envelope, respectively. `chain_check.py` defaults to the reviewed near-edge test. All interval operations use outward dyadic arithmetic.
