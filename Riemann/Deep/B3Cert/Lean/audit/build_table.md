| module | wall | footprint (time -l) | resource wrapper peak (top MEM) |
|---|---|---|---|
| E1Lean Defs | 15 s |  |  |
| E1Lean Detector | 15 s |  |  |
| E1Lean AlgebraH | 19 s |  |  |
| E1Lean AlgebraC | 41 s |  |  |
| E1Lean Numeric | 16 s |  |  |
| E1Lean Kappa | 20 s |  |  |
| E1Lean Arch | 23 s |  |  |
| E1Lean Parity | 49 s |  |  |
| E1Lean Bounds2 | 38 s |  |  |
| Trig | 17 s |  |  |
| Exp | 74 s |  |  |
| Num | 126 s |  |  |
| Arch | 45 s |  |  |
| Window | 27 s |  |  |
| Parity | 9 s |  |  (exited between samples) |
| DetTrig | 9 s |  |  |
| Det | 30 s |  |  |
| Check | 18 s |  |  |

All compiles of the session (38 runs, peaks.log + verify.log): footprint ≤ [measurement omitted], top MEM ≤ [measurement omitted] (both E1Lean's Parity); E1PLean files alone: footprint ≤ [measurement omitted], top MEM ≤ [measurement omitted]; one failed compile (Num, a reduced-literal mismatch with Exp's c_hi, 125 s, ; fixed by writing c_hi unreduced). Scripts (Python, exact Fractions): ≤ 1 s each, below resource wrapper's first sample. Every run under resource wrapper ; all below the  cap.
