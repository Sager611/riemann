# E5 fixed rows 014

**Certified:** At ε=0, rows 014 are EMPTY for all phases, quadrature and trine under the projected necessary conditions. All three searches exhaust at depth 7 of the allowed 9.

| k (coefficient k/10) | Result | Nodes |
|---:|:---|---:|
| 10 | EMPTY | 123124 |
| 7 | EMPTY | 167635 |
| 5 | EMPTY | 337273 |

**Evidence:** [arcbox.cpp](arcbox.cpp) gives the exact checker; [cases.txt](cases.txt) records the outputs. The strict-warning and undefined-behavior sanitizer builds gave byte-identical results.

```sh
cd Borsuk/agents/helpers/arc014
c++ -O3 -std=c++20 -Wall -Wextra -Wpedantic -Werror arcbox.cpp -o arcbox.bin
for k in 10 7 5; do ./arcbox.bin 014 "$k"; done > replay.txt
cmp cases.txt replay.txt
```

- **Certified enclosure:** Scale 40000, root half-width 23552, depth-9 half-width 46. Four closed bands cover the shared squared contact radius [.322,1/3]; the same band and one common strip for each signed contact must support all six endpoints. For a negative-x strip [a,b], the magnitude of y is enclosed by outward integer roots of r_lo−a² and r_hi−b², intersected with [.46,.56]. Within these rectangles each distance test uses a lower bound. Common strips are necessary, not sufficient, for a common contact point.
- **Certified search:** The inherited sign and endpoint-sum tests use dot upper bounds; the one-row test checks every retained partner. Child boxes cover each parent, and arc consistency deletes only unsupported options. The join exhausts compatible tuples; a depth-9 leaf or 5M-node cap cannot print EMPTY.
- **Certified overflow audit:** Geometry expressions use component bounds <95000, normal differences <10⁹. Int64 distance squares, dots (<2·10¹⁸), and dot upper bounds (<2·10¹⁴) fit; all products in squared comparisons promote first to signed 128-bit and are <10³¹.

This does not settle E5 or ε>0. The fallback 0134 was not needed or run.
