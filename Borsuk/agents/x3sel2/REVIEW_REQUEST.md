# Open3: dense transverse fibres admit an adaptive completion on the full row

**Pending review.** A third owner may have arbitrary multiplicity if its patch is near one transverse circle and covers its directions. Then two sparse owners suffice on the full row. More generally the first two owners may have arbitrary multiplicity if a compatible pure pair has narrow occupied reserve spans. This is a sufficient geometric case, not an unrestricted selector.

Use the setup and exact gap lemma of [x3sel/R2](../x3sel/REVIEW_REQUEST2.md), with fixed closed owners including ties, \(T=999/1000\), \(1521/5000\le r\le1/3\). A pure fan has independent own contact sector and reserves, so requires no loans. All owner colours survive the frozen exterior.

## Fibre completion theorem

Fix pure fans on owners 0 and 1 with compatible reserves. For \(c=3,4\), let \(s_c\) be the shortest closed arc span of the **union** of their bearings assigned to reserve \(c\), zero if empty. Suppose owner 2 has unrestricted finite multiplicity, and for some \(u_*\in W\), \(B>0\), and \(0\le\tau\le1/10000\), all its patch vertices \(x=(u,b)\) have

\[
\|x-\hat x\|\le\tau,\qquad \hat x=(u_*,B b/|b|).
\]

Assume every transverse direction is within \(q\) of some owner-2 patch bearing. Either of the following suffices for an independent third fan:

| Covering radius \(q\) | Sufficient occupied reserve spans |
|---|---|
| \(q\le55^\circ\) | \(s_3+s_4\le 10^\circ\) (in particular one anchor per reserve) |
| \(q\le24^\circ\) | \(s_3,s_4\le64^\circ\) |

The conclusion holds on the **upper** band too: the third owner needs no loan at any angle, and the first two were pure. For example, on the full row the first two owners may each have at most two patch vertices: use their safe all-contact placements or at most one reserve vertex each as in x3sel/R2 §2, assigning distinct reserves so they are compatible. On the upper band the first two may each have at most three: use the soft/hard decomposition of reviewed [x3sel/R3–R4](../x3sel/REVIEW_REQUEST3.md) §4 with the minimum-span safe pair; match a soft singleton to a nearest hard ray (angle <61.1°) or align two hard triples by the phase difference ≤60° (matched angles <62.2°). These matches are nonfar by the reviewed >83° bound. Both soft singletons can simply use distinct reserves. Thus the 24° case permits these first two owners and an arbitrary number in owner 2. No restriction on the exterior besides the original PLE hypotheses.

**Proof.** The patch condition gives \(B>1/4-\tau\). Use a point and a \(q\)-witness near its antipode. Their ideal separation is at least \(2B\cos(q/2)\), and at most \(1+2\tau\) by diameter and the two fibre errors. Two vertices in any one half-open 120° sector have distance at most

\[
\sqrt3 B+2\tau\le \frac{\sqrt3(1+2\tau)}{2\cos(q/2)}+2\tau<T.
\]

For both rows, \(\cos(q/2)\ge\cos(27.5^\circ)>22/25\) and \(\sqrt3<7/4\), giving the last strict inequality. Hence own-sector and intra-owner reserve edges are absent for *every* third axis, not merely a chosen one.

For a fixed first-two reserve vertex \(y=(v,d)\), the ideal squared distance to a third-owner vertex at angle \(\alpha\) from the antipode of \(d\) equals \(\|u_*-v\|^2+B^2+|d|^2+2B|d|\cos\alpha\). Apply the diameter cap to the actual point at its nearest \(q\)-witness and the far lower bound to any actual far neighbour of \(y\). The corresponding ideal distances are at most \(1+\tau\) and at least \(T-\tau\), respectively. Subtract squares to get

\[
\cos\alpha\ge\cos q-\frac{1-T^2+2(1+T)\tau}{2B|d|}>\cos q-\frac{1}{50}.
\]

Indeed \(|d|>1/4\) and with \(\tau\le10^{-4}\) the quotient is bounded above by \((1-T^2+2(1+T)/10000)/( (1/4-1/10000)/2)<1/50\). Thus each far-neighbour bearing is in the open arc about the antipode of its anchor of radius \(\gamma=57^\circ\) in the first row, \(27^\circ\) in the second: \(\cos55^\circ-\cos57^\circ>1/50\) and \(\cos24^\circ-\cos27^\circ>1/50\). For replay on paper, use the sine product for each difference, \(\sin t\ge t-t^3/6\), \(157/50<\pi<22/7\); for \(\cos27.5^\circ\) use \(1-t^2/2\).

The two third-owner forbidden bearing sets, one per reserve label, therefore have spans at most \(s_3+2\gamma\), \(s_4+2\gamma\): enlarge the antipodal translates of the anchor arcs. Their sum is at most 238° or 236°, respectively. The reviewed orientation-free gap lemma now gives one of the third reserve orders with a legal start (span sum <240°). Its proof uses only the bearing exclusions and intra-owner sector independence, which was just proved at all radii here. The corresponding two reserves avoid all cross conflicts by construction. Own colours are proper, actual, and distinct across owners. This solves the stated instances including the chosen half-open convention and the band endpoints.

**Compact bridge.** For a compact input satisfying the same global owner conditions, choose a finite owner-2 directional witness net at radius \(q+\eta\) for small \(\eta>0\) by the open arc cover of the circle. All numerical inequalities in the proof are strict at \(q\), so the same two \(\gamma\)'s and diameter inequalities hold with the enlarged covering radius. Add this finite net and the contacts to every finite subset. Restrict the first pair if given globally; the first-two sparsity/upper three-per-owner hypotheses also restrict. Keep exterior and owner ties fixed. Uniform finite proper colourings at \(T\) give compact classes of diameter at most \(T<1\) by the reviewed finite-margin bridge. This is not a claim that every finite subset by itself retains angular coverage.

**Decision after the first falsification test.** The exact C15*-derived (4,3,3) endpoint does not obstruct adaptation; `crown.py` enumerates all first-pair sectors/orders/halves and exact third completion masks. Contacting one pole and leaving the other two in different reserves removes the pole triangle. The fibre argument uses a different switch: actual diameter witnesses compress the third-owner forbidden bearings before selecting order and phase. Outside the fibre hypotheses there is still no bound making the two forbidden arcs short in one reserve-compatible first pair, or making the upper loan tests pass when its sectors are not pure. The lower exact-equilateral three-per-owner case is also open.

Replay from repo root with the single-thread/offline environment in `../COMMON.md`, `PYTHONPATH=Borsuk/agents/x3sel:Borsuk/agents/x3list`: `bash .scratch/memcap.sh 290 30 uv run --no-project --with numpy python -B -O Borsuk/agents/x3sel2/crown.py`. It also rechecks the strict trig/rational margins. Adding `--mutate` must fail specifically at the final no-repair test.
