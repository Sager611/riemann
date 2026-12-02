**VERDICT: GAPS (INCOMPLETE).** The analytical reduction appears sound, but two certification gaps remain.

1. **Nonfinite values can falsely certify a patch.**  
   **Where:** `t4vert.c`, `make_cand()`, `bound()`, and the pairing loop in `patch()`.  
   **Why:** Checks such as `nu[j].lo < 0` do not reject NaN. `bound()` can return success with a NaN bound. Then `if (val > wst)` silently ignores that corner; if every value is NaN, `wst` remains `-INFINITY` and the pair passes. No supplied argument proves the numerical support solver cannot generate nonfinite candidates. Thus “ALL OK” does not establish that every required inequality was checked successfully.  
   **Fix:** Reject nonfinite candidate coefficients, invalid/nonfinite intervals, nonpositive denominators, and nonfinite corner bounds. Make interval operations fail closed; regenerate the certificate.

2. **The exact cap threshold is not connected rigorously to its floating-point representation.**  
   **Where:** Statement \(C=-0.22=-11/50\); `scanf()` and subsequent `mk(C_)` calls.  
   **Why:** Binary64 stores approximately \(-0.22000000000000000111\), slightly below the stated threshold. The justified computation therefore concerns a slightly smaller CAP, leaving the stated CAP’s additional slice uncovered. Outward rounding of subsequent operations is not, without an additional argument, an enclosure of the original decimal input. The numerical margin may easily absorb this discrepancy, but that bridge is missing.  
   **Fix:** Use an interval enclosing the exact rational \(-11/50\) in certificate calculations, supply a rigorous perturbation bound, or explicitly state the binary64 threshold instead.

The dual formula, configuration-simplex reduction, and requirement that **one fixed rule pair work across all seven vertices and eight corners** otherwise agree with the code. Static review only; nothing executed.