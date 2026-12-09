# Continuation: exact good frames and rotation rigidity of the 14-point witness

Fresh review requested. Same fixed contacts, transverse tetrahedron and midpoint lifts as [COORDS_LOANS.md](COORDS_LOANS.md); [first review](review/R1_2026-12-09.md) passed. No unrestricted endpoint or Lean claim.

## 1. Good-frame set (closed branches, every boundary included)

Let \(H_i\) be the four sign triples, \(q_i=aH_i\), and \(e=\{i,j\}\) a transverse edge. For a real orthogonal frame \(R\), put
\[
J_R(v)=\{t:\langle v,RH_t\rangle\ge\langle v,RH_s\rangle\text{ for every }s\},\qquad
J_i=J_R(H_i),\quad J_e=J_R(H_i+H_j).
\]
Site 0 is recycled. Type A is edges 01,23; B the other four. The *exact good-frame set* is the union over \(k\in\{0,1,2,3\}\) and bijections \(\pi:\{0,1,2,3\}\setminus\{k\}\to\{1,2,3\}\) of these 24 sign predicates:

1. \(J_i=\{\pi(i)\}\) for every \(i\ne k\).
2. \(J_e\subseteq\{\pi(i),\pi(j)\}\) for every \(e=\{i,j\}\) not containing \(k\).
3. \(J_e\cap J_f=\varnothing\) for different-type edges \(e,f\) not containing \(k\).

These are explicit Boolean combinations of score comparisons, not a feasibility test over colour choices. Substituting the quaternion formula for \(R\) gives sign conditions on homogeneous quadratics; the predicate in \(R\) itself also handles improper frames. For a copy obtained by transverse \(S\), use the same predicate at \(S^{-1}R\); permuting the four fixed contacts changes none of the conditions.

**Necessity.** The \(q_i\) are a unit clique. If each uses a dedicated colour in any branch, four distinct dedicated colours are needed, but only three exist. Some \(q_k\) uses no dedicated colour, so it uses all four contact colours (every nearest tie is a branch). The three other \(q_i\) must always use dedicated colours. Their nonempty sets of cone indices must be disjoint, so each is a dedicated singleton, as in 1. A lift \(m_e\) is unit to \(q_i\) iff \(i\notin e\). The lifts opposite \(k\) thus cannot contact and can use a dedicated colour only if its occupying vertex belongs to \(e\). Unit A–B lift pairs in that triangle forbid overlap, yielding 2–3.

**Sufficiency.** Use contact branches for \(q_k\) and for lifts incident to \(k\), dedicated for everything else high. The incident lifts have no unit edge to \(q_k\); any unit lift–lift contact pair would have different nearest labels (different types), so cannot share a contact colour. The dedicated constraints are exactly 1–3. Low contacts cause no same-contact unit edge. Finiteness gives a positive gap on this frame; this is not a uniform claim over all inputs. In alignment condition 3 fails whichever \(k\) is tried; quaternion \((10,1,1,1)\) gives the term \((0,\pi=\mathrm{id})\).

## 2. Every admissible union of contact-preserving rotated copies has the same good frames as a base copy

Translate nothing: any Euclidean copy includes a unit tetrahedron of squared radius \(3/8\); averaging its squared vertex norms forces its centroid to be 0. A rotation fixing the specified contacts setwise acts by an axial permutation and an orthogonal transverse map. In an admissible union fix one copy as the base in the chart above.

**Transverse lock.** Every other transverse vertex \(b\) has norm \(R_0=\sqrt{3/8}\) and satisfies \(b\cdot q_i\ge-1/8\) against the base vertices. Thus \(b=\sum\beta_i q_i\) for simplex coefficients \(\beta_i=1/4+2b\cdot q_i\). Strict convexity of squared norm forces \(b\) to be a vertex of the base tetrahedron. All copies have the same four transverse vertices and midpoint rays; a transverse symmetry can only permute the three opposite-edge pairs.

**Profile lock.** Write an axial profile as ordered indices \((i,j)\) of weights \((u,1-u)\), \(u=(2+\sqrt2)/4\). Distinct midpoint axes have transverse barycentric dot \(1/4\); opposite rays on one axis have dot 0. Thus two copies coexist iff their profile dots on each axis are \(\ge1/4\). Two profiles pass iff they have the same large index or are swaps of the same two indices: \(u^2>1/4\), \(2u(1-u)=1/4\), \(u(1-u)=1/8\), and \((1-u)^2<1/4\). A profile cannot pass against both disjoint base profiles \((0,1)\) and \((2,3)\). Changing the distinguished axis would force its twice-used profile to pass against both (at the old distinguished axis and the third axis). Therefore the distinguished axis stays fixed. Its allowed large indices are \(\{0,1\}\), and the other axes' large indices lie in \(\{2,3\}\).

In particular the possible copies relative to the base are the four independent swaps of \((0,1)\) and \((2,3)\), plus \((0,3)\) on the distinguished axis and \((2,1)\) on both others. The crossed profile pair coexists only with the unswapped base: compatibility on both axes forbids each swap. This also classifies maximal unions up to the base (at most 20 points, and copies may repeat).

**Same good frames.** Any good frame of the union restricts to the base. Conversely apply the recipe of §1 to *every* lift on its corresponding ray. Unit pairs of lifts on distinct axes can only be across the two types: within the doubled type the profile-dot lower bound on an axis also applies between its two axes. Across types, contact maxima remain disjoint, and the same dedicated conflicts are already checked in 3. New unit pairs on opposite rays of one axis require profile dot exactly \(1/4\), hence swapped large indices (no contact conflict) and opposite directions (no common pointed cone). Repeated lifts on the same ray have squared distance \(\le3/4\). Unit adjacencies to the \(q_i\) stay exactly the same, and each contact-to-high shared colour has subunit distance. Thus the union has exactly the base's good set; no finite admissible union of these rotations kills the common roll.

**Scope of ambient mixing.** If rotations that move the distinguished contact plane are allowed as additional points, the locks above do not classify them. There is nevertheless a neighbourhood of the identity containing no distinct admissible ambient rotation of this witness. Otherwise choose compatible \(U_h\to I\), \(U_h\ne I\), and a limit \(T=\lim (U_h-I)/\|U_h-I\|_F\). Orthogonality gives \(T^*=-T\) and \(\|T\|_F=1\). Every original unit pair \(x,y\) satisfies \(x\cdot U_hy,y\cdot U_hx\ge-1/8=x\cdot y\), hence \(x\cdot Ty=0\). The two vertex cliques force both diagonal blocks of \(T\) to be zero (by spanning and skew symmetry). Write its off-diagonal map \(L:\Pi\to V\). The unit edges of a midpoint lift to the two omitted transverse vertices, and the opposite lift with the same axial part, force \(L^* w_A=L^* w_B=0\). Its unit edges to the two omitted axial contacts force \(Le_1\parallel p_0-p_1\) and \(Le_2,Le_3\parallel p_2-p_3\) in the distinguished-axis chart. The first direction is not perpendicular to \(w_A\) and the second not to \(w_B\) (large and small weights differ). Hence \(L=0\), a contradiction. Relative rotations then give a uniform separation for any family of admissibly coexisting ambient copies, not a global exclusion of isolated mixed rotations.

## Replay

```sh
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 \
  UV_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  bash .scratch/memcap.sh 290 20 uv run --no-project --with numpy python -O Borsuk/agents/n6cov/frames.py
```

Checker verifies the alignment and roll, compares the exact formula to independent branch constraints on 111 rational frames (including ties), and enumerates the 72 profile arrangements, five compatible with a base. `--mutate` drops condition 3 and must fail at `aligned fork lost`. Coverage of *all real frames* and all compatible contact-preserving unions is the algebraic proof above; the rational-frame comparisons alone do not assert it.
