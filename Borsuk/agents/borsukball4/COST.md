# Gate and limitations

**Do not launch a full-slab run.** The 34 small positive tiles are done, not a coverage proof over six arbitrary edge lengths. More importantly the rank-symmetric rule used here is impossible on the regular ray .31675–.356022 by [the 28-point obstruction](BARRIER.md). Testing smaller boxes cannot fix that failure. No general-cell run was started.

| Scenario | Count | CPU estimate | Interpretation |
|---|---:|---:|---|
| Actual 6D cubes | 34 | 2.56 s clipping + 1.72 s edge walks | Both complete, excluding setup |
| Width optimization | 381 trial clips | ~32 s | Larger than verification, excludes fitting |
| Uniform side .006 over .357–.363 | 1.03–2.58 million | 1.50–3.76 days | Optimistic: .006 is close to the largest width, not available throughout |
| Uniform side .003 over .357–.363 | 50.94–135.11 million | 74.3–197 days | Not a lower bound against adaptive algorithms |

Uniform orbit ranges use the [six-deficit Burnside count](../borsukmesh4/COUNT.md). Multiply at ~.126 CPU s/tile for verification only, extrapolating from these small regular meshes, without reoptimization. Disk estimates extrapolate ~1,676 bytes per current tile before any compression, regeneration or sharing. At .006 the projected disk is 1.73–4.32 GB; at .003 even the low end exceeds 85 GB. The 50 CPU day / 3 GB gate is not a forecast that such meshes even exist away from the diagonal.

The current solver constrains all six squared edges to a single interval. Independent cubes farther from equal lengths would need new interface designs and directed supports. Positive boxes concern the actual enclosing ball plus the one permitted sign choice. Nonjoin obstruction search remains open; a sampled U8 ≥1 or a failed mesh is not a lower bound. Twelve auxiliary orbit stencils on the regular shape at 1/3, .34, .35 and .355 were numerically satisfiable on 231–1,776 points without symmetry. This is separate from the exact graph map.
[privileged.py](privileged.py) probes a different family: distinguish one contact and let the cap height depend on that coordinate and the other gaps; offset that contact's winner score by an affine function of height. Numerical adaptive-polytope scores 1.00145, 1.00850 and 1.02265 at r=.355, .35 and .34 respectively. This local fit is still too large and is not an impossibility result. Merely changing tie-breaking cannot rescue a pair that persists with a strict distance margin on nearby directions. A label whose role changes between top and bottom is a more direct analogue of [the finite three-colouring](BARRIER.md).
