# Fixed-suite replay

**Numerical: neither variant improved its baseline.** Hybrids added no phase coverage in 17 relay samples. The H baseline and all three extras passed at 0° on all 64 geometries and in both .27 control runs.

## Relay — numerical, fixed (++)

- 30/36 supplied lists were feasible. Of 1,896 deduplicated row combinations across 17 samples, the same 30 were feasible; no sample was fully covered.
- Original and hybrid gaps were identical in every sample. Total uncovered length per sample ranged from 339.990450616° (`blocks 333/-1/1/1`: (10.005647331°, 349.996097947°)) to 359.993602058° (`blocks 333/0/-1/1`: (0.002448298°, 359.996050355°)).
- None of 22 adjacent supplied pairs shared a feasible phase, so no one-row exchange was tested.
- [relay.txt](relay.txt) gives every supplied list's blocking intervals and every sample's original/hybrid uncovered intervals. [relay.py](relay.py) uses 1,448 integer-coefficient cycle constraints per list; phase endpoints, overlaps and midpoint slack checks use floating point, not interval certification.

## H — numerical, T = .9999

Every row passed at 0° in baseline, H5, H4 and fresh6. Counts and largest reported in-class distance estimate across modes:

| Gate | Rows passed | Long edges touching a pinned site | Same-color pinned edges | Max estimate |
| --- | ---: | ---: | ---: | ---: |
| .370 | 64/64 | 1609 | 0 | .9998912211 |
| .300 | 14/14 | 107 | 0 | .9998912211 |
| .290 | 20/20 | 87 | 0 | .9998834768 |
| .285 | 30/30 | 258 | 0 | .9998825633 |
| .270 controls | 2/2 | 24 | 0 | .9989363009 |

- [uniform37.jsonl](uniform37.jsonl) and [assignments.jsonl](assignments.jsonl) contain colorings, widths and pinned edges. [test.py](test.py) checked 256 uniform and 264 scheduled/control decisions. It stops at first success, so no claim about coverage at other phases.
- The list search is exhaustive on each computed graph, but threshold edges, bearings and width estimates use floating point. No universal or compact-set conclusion follows.
