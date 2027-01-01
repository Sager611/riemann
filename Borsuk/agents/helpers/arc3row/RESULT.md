# E5 fixed three rows

**Certified at ε=0:** triples 024 and 124 exclude fixed pairs for all phases, quadrature and trine. Triple 012 excludes only the all-phase case; 014 has no exclusion. This tests the inherited projected necessary conditions, not E5 itself.

| Rows | k=10 (all phases) | k=7 (quadrature) | k=5 (trine) |
|---|---:|---:|---:|
| 012 | EMPTY (643465) | LEAF | LEAF |
| 014 | LEAF | LEAF | LEAF |
| 024 | EMPTY (177310) | EMPTY (261366) | EMPTY (739722) |
| 124 | EMPTY (61880) | EMPTY (125216) | EMPTY (932021) |

**Unresolved:** at ε=.005, all cases reach a leaf except 124 at k=7, which hits the node cap. [cases.txt](cases.txt) has every node count and all 16 leaf samples (centres and half-width 46, units 10⁻⁴); these boxes are not feasible witnesses.

```sh
cd Borsuk/agents/helpers/arc3row
c++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror arcbox.cpp -o arcbox.bin
{ ./arcbox.bin && ./arcbox.bin --eps50; } > replay.txt
cmp cases.txt replay.txt
```

- Settings: T=.9999, coefficient k/10, depth 7, cap 1,000,000 expanded nodes per case. The one-row test uses the original partner if retained, else the first other retained row; it is disabled at ε=.005.
- Certified rounding audit: the rows are exact decimals from [family.tsv](../../borsukarc4/family.tsv), scaled by 10⁹. Box half-width 5888 halves exactly down to 46. The inherited tests use box distance minima for radius/diameter, separation maxima for the missing squared length, and dot upper bounds; the sum bound tests its sign before squaring.
- Certified overflow audit: normal difference components are <10⁹ in magnitude; point expression components in dots are <24000. Dot bounds including ε are <8·10¹³, squared normal norms <2·10¹⁸. All ordinary operations fit int64; both squared comparisons promote before multiplication and stay below 10³⁰ even at k=10. UBSan reproduced all 24 outputs byte for byte.
- Certified termination audit: arc-consistency repeats only after a deletion, and the join enumerates all retained compatible tuples. Either a depth-7 leaf or a cap stops the case without exclusion; only exhaustion prints EMPTY.
