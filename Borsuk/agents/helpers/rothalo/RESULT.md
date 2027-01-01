# Local-gap rotation certificate

**Certified:** ε=1/10000, τ=1/900 passes all eight tiles at depth 18. The maximum signed sum S before Haar scaling is −10508403009073818415128379392/2⁹⁴. For η≤ε²/4, 0.452 S + 152τ + 11200η < −0.07. The sufficient Hausdorff radius for the chord transfer is **η≤1/400000001**, which ensures 4η+2η²≤ε².

**Replay:** From the repo root, run `bash Borsuk/agents/helpers/rothalo/replay.sh`. The two patches use the `rotwide` sources and regenerate all tiers and strips without caches. `replay.log` lists the exact tier λ values and upward shifts. Replays matched all integer numerators and leaf fingerprints; peak sampled RSS was 154 MB.

| Tile | Certified numerator, denominator 2⁹⁴ |
|---:|---:|
| 1 | -10508403009073818415128379392 |
| 2 | -46010076560621365330156978176 |
| 3 | -48376683422196995311364210688 |
| 4 | -63254757133792277962193633280 |
| 5 | -64817841172324618689249804288 |
| 6 | -75553332606826686527441993728 |
| 7 | -74834045725951994745032015872 |
| 8 | -80393319146682460225035829248 |

**Audit and scope:** `AUDIT.md` compares the cap-only shifts, zero-height sentinel, Gram diagonals, gap enclosure and signed integration against `rotstrips` and `rotfix`. It extends the exceptional charge to 152τ for τ≤1/500 under the projection reduction. Only a strictly sub-τ gap box skips that pole as exceptional; weight bounds still cover the whole cell. `check.py` verifies the signed margin exactly. This is conditional on the lead's geometric reductions; it grants no maximality claim.
