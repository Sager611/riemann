# (M) at 433/625: two private-label classes released; full system open

**Claims for review.** Let `c=433/625`, `t=346399/500000<c`. The exact six-dimensional table `private7_11.json` satisfies the enlarged relaxation at `t`, all 4,072 triples in the two private-label classes defined below, and a disjoint edge triangle. Every pack of three Boolean edge triangles can be added to the enlarged relaxation at `t` by relabelling this table; a specific quartet defeats all its relabellings at `c`. On the predecessor table, a specific three-triangle pack defeats all relabellings even with unit rays perturbed by at most 1/1000. These are table-specific exclusions, not exclusions of free geometry.

## 1. Exact enlargement and residual

Use the omitted masks of [the full inventory](../n7M2/REVIEW_REQUEST2.md): `z_A` denotes the outward ray for the Boolean omission of `A`; `w_A` denotes the outward radial ray for the same omission. In both cases the checker negates the underlying mandatory ray. Write `E` for all pair constraints, the 451 inherited cuts, all cuts of size at least five, and all four-cuts with at least five private labels (the single folds). A label is private if exactly one row omits it. Let `D_P` be all minimal typed triple cuts with private mask exactly `P` and `|P|=3`. Let `T(P)` be the Boolean cut formed from the complements of the three edges of triangle `P`; it lies in `D_P`.

**Inventory.** In `D_P`, index the rows by their distinct private bits. Each of the four other labels occurs in exactly two or all three rows: choose its incidence column independently from `011,101,110,111`. That gives `4^4` mask profiles with no repetitions. Every mask has size 1–5; allow `z` always and `w` precisely for size ≥2. A row has size one in exactly one profile (all four residual labels occur in the other two rows); two singleton rows cannot occur. Hence `D_P` has `(4^4−3)·8+3·4=2036` typed cuts. The checker verifies this count, distinctness, every private mask and full minimality.

**Certificate.** `private7_11.json` passes `E ∪ D_7 ∪ D_11 ∪ {T(112)}` at `t`. This includes the original mixed failure `z124,z122,w89` and its three same-pair replacements (in `D_7`). It includes the full pack `T(7),T(11),T(112)` that no relabelling of the old table can satisfy. There is no restricted shape or symmetry assumption: the table stores integer rays in the sum-zero hyperplane, Boolean complements by negation, and positive radial coefficients on the seven axes. The reviewed loader and exact positive dependence check justify the redundant singleton and opposite six-face witnesses. Increasing `t` to `c` weakens every pair and cut inequality.

**Soundness of the selective pass.** `Coverage` runs the reviewed full 238-ray DFS (1,632,205 combinatorial minimal cuts), not a scope-limited scan. Every possible minimal overlapping cut has private labels, a coverable suffix, and pairwise compatible prefixes. It would remain until recorded as unverified: a hull prune requires nonnegative integer weights and an entrywise integer upper Gram comparison certifying a convex combination of outward unit rays of norm ≤`t`. The use of open caps makes equality safe. Floating-point weights only propose integer witnesses; no missing/failed witness or exhausted budget counts as a pass. The checker rejects an unverified cut in `E` or the listed extra families; it does not treat unverified cuts outside them as passes. Run: 76,613 prefixes, 42,592 hull prunes, 2,086 unverified triples and 1,025 non-fold four-cuts; no unverified cut in the claimed scope. The 4,073 listed extras include two radial coface cuts already in `E`.

**Exact unresolved cut.** At `c` the same table fails `z124,z14,z61`, private bits `64,2,1`, union `127`. In outward notation the integer probe

```
Q = (1329390, 1362174, -1641966, -1284594, -223834, -291193, 750023)
```

has sum zero, and for all three raw rays `r`, `Q·r>0` and `625²(Q·r)²>433²‖Q‖²‖r‖²`. Thus `D_67` is not covered by the two-class certificate. **Next decision:** test `E ∪ D_7 ∪ D_11 ∪ D_67` with all axes, Boolean centres, and radial weights free, keeping `T(112)` if possible. Infeasibility of the necessary subsystem without the optional cut, or of the one including it, would exclude full (M); feasibility would move the gate, not settle the remaining triples and non-fold fours.

## 2. Exact relabelling obstruction and release

A label permutation acts on omitted masks and preserves `E`: the 441 skeleton cuts are invariant and the ten anchors are already in the entire fold family. For a triangle mask `P`, `p(T(P))=T(p(P))`. Thus one may simultaneously transport a pack if there is one permutation whose images of all its triangle masks pass on the same table. This permits changing the geometry by relabelling and does not assume it is symmetric.

**Old table.** For `../n7M2/target6.json`, all 35 edge triangles were classified at `c`: 8 pass by integer hull bounds, and 27 fail by strict integer probes. For 26 of the latter, the same probes strictly hit at `c+1/1000`. The remaining nine masks are `{7,25,28,37,42,44,52,56,76}`. No two of these masks sharing two bits have the complement of their union in this list (equivalently, the checker tests all 5,040 relabellings). Since `7,11` share two bits and `112=127 XOR (7 OR 11)`, at least one transported triangle of `(7,11,112)` has a strict probe at `c+1/1000`. Its normalized dot with any perturbed outward unit ray decreases by at most the Euclidean displacement. The forbidden strict hit therefore persists at `c` under any simultaneous perturbations of norm ≤1/1000, up to a common orthogonal frame. This three-cut obstruction is minimal for mere relabelling on the old table: [the two-cut certificate](../n7M2/REVIEW_REQUEST3.md) permits any two at `t`.

**New table.** At `t`, mark a triangle safe only when an integer hull bound certifies it. For each prescribed triangle mask, encode the 5,040 permutations that send it to a not-certified-safe mask as a bitset. The complement of the union for a pack consists entirely of certified surviving permutations. Taking the minimum over all `binom(35,3)` triangle packs gives 36 survivors (first worst pack `(7,11,13)`). Repetitions give no extra constraints, so this also covers packs of size one or two. For `(7,11,13,14)`, the four faces of one tetrahedron, every relabelling maps at least one triangle to an **exact strict hit at `c`**. The latter exclusion uses probe masks, not the complement of the conservative safe set. Thus four is exact for obstruction by this orbit on the new table, not a universal infeasible core. The transported three-cut claim keeps `E`, not the original fixed labels of `D_7,D_11`.

## 3. Replay and controls

From repository root (NumPy for witness proposals only):

```sh
p=Borsuk/agents/n7M3
q=Borsuk/agents/n7M2
clang++ -std=c++17 -O3 -shared -fPIC Borsuk/agents/n7M/scan.cpp -o "$p/scan.dylib"
python -B -O "$p/audit.py" "$q/target6.json" --labels
python -B -O "$p/audit.py" "$p/private7_11.json" --private 7 --private 11 --triangle 112
python -B -O "$p/audit.py" "$p/private7_11.json" --transport
python -B -O "$p/audit.py" "$p/private7_11.json" --frontier
python -B -O "$p/audit.py" "$p/private7_11.json" --frontier --opposite  # reject
python -B -O "$p/audit.py" "$p/private7_11.json" --private 7 --private 11 --private 67 --triangle 112  # reject
python -B -O "$p/replay.py" "$p/private7_11.json"  # reject at c
python -B -O "$p/replay.py" "$q/full_70775.json" --c 2831/4000  # full positive control
```

`private7_11.json` SHA-256: `eb5cd8843fc7f7e8616eb7e7c3e82b240153238a5d8a94c7ef13431a32012d0e`. Each freely adjusted table was screened on full scope at `c`:

| Table | Exact certified additions to `E` at `t` | First exact full failure |
|---|---|---|
| `one.json` | Four mixed cuts for `z124,z122` | `z124,z118,z117` |
| `release.json` | Same four and `T(7),T(11),T(112)` | `z124,z114,z89` |
| `private7.json` | `D_7`, `T(11),T(112)` | `z124,z118,z85` |
| `private7_11.json` | `D_7,D_11,T(112)` | `z124,z14,z61` |

**Numerical only.** A free warm start separating all remaining cuts from `private7_11.json` stalled, with max pair / squared hull residuals about `.02199/.02354` at working threshold `.692797`. No lower bound follows. No exact full (M) decision, no geometric row-3 cover or obstruction, no compact-to-finite or Lean settlement. An eventual exact algebraic pass would not itself show that newly assigned points of each colour are pairwise close. [Literature screen](LITERATURE.md).
