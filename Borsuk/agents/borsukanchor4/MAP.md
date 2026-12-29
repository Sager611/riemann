# Unrestricted four-anchor samples

The body is the intersection of the unit balls and **τ ≥ −1/2**, not a ball at radius √S. See [REGION.md](REGION.md). These are the least local thresholds found, not claims that no lower one works. The exclusions use uncompressed integer graphs independently checked against compressed graphs. No unit obstruction was found; the requested early stop did not fire.

For a row with S = s use the deficit notation of the region proof. Regular uses a/6 on all edges, one uses B on one edge, two uses a/2 on two opposite edges. Adjacent and star put an equal deficit on two adjacent edges or on all three edges incident to a vertex; take a rational interior rounding with s ≤ S ≤ s+10⁻⁹. Other entries are zero.

The graph has edges for distance **> T**. L = tested UNSAT lower endpoint on the smaller sample, also valid on the larger one and on the whole indicated lens. U = explicit five-colouring by the [multiresolution tabu search](paint.cpp) with two seeds, not constrained to use any fixed rule. Changes count disagreements after best label renaming against the old ordered rule; swaps count those between distinct noncentral labels.

| s | Shape | L 1200 | U 1200 | U 5000 | Changes | Swaps |
|---|---|---:|---:|---:|---:|---:|
| .3625 | regular | 0.920 | 0.930 | 0.948 | 1408 | 1167 |
| .3625 | one | 0.930 | 0.935 | 0.956 | 1484 | 1223 |
| .3625 | two | 0.925 | 0.935 | 0.952 | 1377 | 1115 |
| .3625 | adjacent | 0.925 | 0.930 | 0.956 | 1501 | 1163 |
| .3625 | star | 0.915 | 0.920 | 0.944 | 1219 | 1028 |
| .360 | regular | 0.925 | 0.935 | 0.956 | 1389 | 1055 |
| .360 | one | 0.935 | 0.940 | 0.968 | 1485 | 1197 |
| .360 | two | 0.925 | 0.930 | 0.952 | 1391 | 1159 |
| .360 | adjacent | 0.930 | 0.935 | 0.956 | 1346 | 1064 |
| .360 | star | 0.925 | 0.930 | 0.956 | 1364 | 1098 |
| .357 | regular | 0.925 | 0.935 | 0.956 | 1389 | 1083 |
| .357 | one | 0.940 | 0.950 | 0.968 | 1560 | 1157 |
| .357 | two | 0.935 | 0.945 | 0.964 | 1334 | 1044 |
| .357 | adjacent | 0.935 | 0.940 | 0.964 | 1426 | 1156 |
| .357 | star | 0.930 | 0.935 | 0.960 | 1277 | 1059 |

At .357, one additional growth to 16,000 points gave .970 regular (4,397 changes, 3,456 swaps) and .982 one short edge (4,976 changes, 3,745 swaps). The general search does not preserve the old peripheral interfaces. Central assignment is much more stable. A smaller-sample value below one by itself is **not** a sufficient indication of a continuous margin. In particular these data neither prove nor refute existence of full lens covers at .357.

### Embedding and graph check

[anchor.py](anchor.py) generates nested scrambled Sobol directions, truncates by all five inequalities, shrinks by 1−2·10⁻⁶ and rounds to a Cartesian lattice of spacing 10⁻⁷. The inequalities used for exact **acceptance** depend only on the rounded inputs. It reconstructs the rational contact Gram G and checks signs and the radius by elimination. For the approximate 3×3 basis W from the first three horizontal rows at precision 10⁻¹³, the symmetric Z = W⁻¹G₁:₃,₁:₃W⁻ᵀ satisfies ‖Z−I‖ in maximum absolute row sum <10⁻⁹. Hence by the spectral theorem ‖√Z−I‖₂ <10⁻⁹. Multiplying by √Z and adding the balanced fourth site realizes the exact Gram, with each displacement <3·10⁻⁹ (including the fourth-row balance discrepancy). Flooring sites at 10⁻⁹ adds <2·10⁻⁹. Required site distances ≤1−6·10⁻⁹ are checked exactly, as is τ ≥ −1/2. Integer array coordinates and differences are bounded before multiplication: for this test each scaled difference is below 1.2·10⁹ in absolute value, for pair distances below 2·10⁷. The sums of four squares fit signed 64 bits.

[report.py](report.py) rechecks smaller and larger colourings and uses [two SAT encodings](../borsukcell5/MAP.md): CaDiCaL with domination and tree compression, and Kissat with direct pair clauses and a fixed clique. Both returned UNSAT in each L column. Conflict-budget timeouts are not counted as UNSAT. This map is independent of the continuous certificate.

### Replays

[points.gz](points.gz) stores the actual integer coordinates and approximate integer site frames. This avoids dependence on eigenvector choices. From this directory with Kissat on PATH (or KISSAT set to the executable), run

```sh
uv run --no-project --with numpy --with scipy --with python-sat python -B report.py --verify
```

This also checks both 16,000-point assignments. Regeneration in a copy with empty graph/ uses `clang++ -O3 -std=c++20 paint.cpp -o paint`, followed by scan.py, dense.py and archive.py. The independent graph encodings are imported from [borsukcell5](../borsukcell5/). The graph data and search estimates are separate from the [partition theorem](PROOF.md).
