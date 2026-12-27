# Fixed-partition pilot (numerical)

Take **regular** supports at each admissible r, not a purported worst contact shape. For the lens Ω write T* for the infimum of maximum part diameter over all fixed six-partitions. In the table **L / F** = least on a finite sample / least estimated among 18 fixed simplex frames. L targets a lower bound for T*; F estimates a feasible diameter, **not** an upper certificate. Neither is the unknown continuum optimum.

**Calibration first.** On the full ball r=.32, L=.894427 whereas the exact central-frame diameter √((2+√2)r)=1.045250 (up to rounding); the binary rays and refined search both hit the latter. At regular m=6, r=5/12, L=.829282 and both frame estimates .910969; the analytic envelope in [PROOF.md](PROOF.md) bounds the aligned frame by .916, less than .0051 above this estimate. [TRANSFER.md](TRANSFER.md) explains why the three-contact aligned values are exact. Thus finite colouring vs frame gaps of .151 and .082 can occur; they include freedom to change the partition, not just discretization. In the grid the binary estimate alone misses as much as .0783 against refinement (m=5, r=.4). No extrapolation across this gap.

| r | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| .25 | .791/.9239 | — | — | — | — |
| .2933 | — | .856/1.0007 | .845/1.0007 | .839/1.0007 | .856/1.0007 |
| .31 | — | .859/1.0288 | .845/1.0288 | .857/1.0288 | .875/1.0226 |
| .32 | — | .856/1.0453 | .846/1.0453 | .857/1.0391 | .875/1.0226 |
| 1/3 | — | .857/1.0668 | .846/1.0668 | .842/1.0432 | .875/1.0226 |
| .35 | — | — | .847/1.0830 | .842/1.0690 | .876/1.0153 |
| .375 | — | — | .866/1.1065 | .844/1.1065 | .877/.9758 |
| .385 | — | — | — | .845/1.1207 | .871/.9602 |
| .40 | — | — | — | .847/1.1330 | .851/.9368 |
| .405 | — | — | — | — | .844/.9290 |
| .41 | — | — | — | — | .838/.9213 |
| .415 | — | — | — | — | .831/.9135 |
| 5/12 | — | — | — | — | .829/.9110 |

**Method.** In sum-zero coordinates use m centred coordinate vectors scaled to length √r; also try balanced block embeddings and 16 deterministic products of reflections. In each max-coordinate cone i use rays −Pp with pᵢ=0 and other entries binary, clipped to Ω by the lesser of √r and the positive ray intersections with all contact spheres. Refine the farthest pair by coordinate ascent with halved steps on [0,1] coefficients. Stop a frame early if already worse than incumbent. For L take the union of binary endpoints in frame zero (62 distinct points), bisect squared threshold 20 times and colour the graph of strictly longer distances by saturation branching, trying only one unused colour. If a node cap interrupts, report the bracket, never infer infeasibility. No cap hit here.

Replay from repository root:

```sh
cd Borsuk/agents/borsukfix5
clang++ -std=c++17 -O2 map.cpp -o map
./map
./map 5
```
