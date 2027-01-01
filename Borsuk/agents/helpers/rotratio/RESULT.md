# Rotation weight ratio

**Certified, conditional on the upstream geometric reduction and outward tiles:** every covered SO(3)-axial body satisfies `E[Bw]/E[w] < 0.8459`. Of the requested thresholds, .85 is strongest certified; .80 and below remain unresolved, not disproved.

| Tile | Fixed depth | Certified strict upper bound |
|---:|---:|---:|
| 1 | 26 | 0.8459 |
| 2 | 19 | 0.5826 |
| 3 | 19 | 0.5667 |
| 4 | 19 | 0.3250 |
| 5 | 19 | 0.2451 |
| 6 | 19 | 0.1617 |
| 7 | 19 | 0.1632 |
| 8 | 19 | 0.1204 |

**Certified evidence.** At .8459, limiting tile 1 has numerator `-8353219589699438872392368128` over `10000·2^94`. At .85 the largest numerator is `-61877699778870971940019896320` over `100·2^94`. Every grid sign was rechecked with BigInt in `check.log`; strict-float UBSan reproduces all depth-16 rows and the tile-1 depth-19 prefilter row.

**Replay.** From this directory: `bash replay.sh 19` and `bash replay.sh 26 1 1 16`; see `METHOD.md` and `check.mjs`. `integral.patch` fixes the Gram minimum and both lower endpoints; the certificate reuses no old sums. Original SHA-256: `ff62164a27d6fe6ab9fb896d2fca9f70804fcd164669ef72390af54e86c75fe4` (`HASHES` also pins the corrected source and strips).

**Limits.** The depth-25 experiment missed .85 and its wrapper exited after printing; it is excluded from verification. Tile coverage and the geometric reduction are inherited, not reproved.
