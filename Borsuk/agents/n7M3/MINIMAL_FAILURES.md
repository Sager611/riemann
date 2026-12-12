# Minimal full-cut failures after the three-class repair

On `private7_11_67.json` at `c=433/625`, each row below has union `127` and the listed nonempty private bits per cap. Every cap in a row strictly hits its sum-zero probe normalized to a unit vector. Removing any cap loses its private bits from the union: the cut is inclusion-minimal, not a claim of a globally infeasible core.

| Outward caps (omitted masks) | Private bits per cap | Integer probe |
|---|---|---|
| `z124,z110,z109` | `16,2,1` | `(567111,1653770,−890509,−984110,1536260,−827653,−1054869)` |
| `w7,w14,z118` | `1,8,112` | `(884575,−1166566,−2102885,1088271,981250,29739,285616)` |

The first lies in `D_19`; the second has five private labels and lies in none of the exactly-three-private classes. `check_rr2.py` checks positive raw dot and `625²(Q·r)²>433²‖Q‖²‖r‖²` for each cap. The sign-negated first probe rejects. Adding `D_19` also rejects on this table at `c`; all geometry is still free in the unresolved next gate.

For comparison, the old table `private7_11.json` failed on `z124,z14,z61` at `c` and `z116,z62,w29` at `t=346399/500000` (both `D_67`). The new table independently hull-certifies both at `t`, and simultaneously certifies every cut in the three required classes. See [RR2](REVIEW_REQUEST2.md) and the [RR1 verdict](review/R1_2026-12-10.md).
