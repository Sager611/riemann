DONE
2026-12-09 10:45 UTC — Open3 below the endpoint: transfer and scoped barrier submitted; row not settled.
- [x] @xband3 Exact nine-point family (§1): at every 0.3042 ≤ r < 1/3, three unit chords on three different normal rays defeat any literal b-quarter rule editing at most two quarters. Only the original three points are contacts. Not a Borsuk counterexample.
- [x] @xband3 Proof submitted (§2): scale X by 1/(1+Ke), add equilateral contacts; all old pair distances scale exactly, all new ones ≤1. Endpoint T₀ becomes T₀(1+Ke), e=1/3−r, K≤11/2. Hausdorff error ≤(18/5)e. At T₀=.999, all shapes transfer for e≤1/6105 with bound .9999.
- [x] @xband3 Exact conditional cover (§§3–4): L through .3042; U1P certifies exterior, not patch. Predicted and checked residual counts 15/7/2 at T₀=.999/.95/.903. A ≤.996 endpoint bound leaves only triangle-free patch graphs. Compact bridge specified; no patch certificate or new Lean check.
- QA: verify.c, strict clang + UBSan, analyzer clean; four rational inequalities, three exact 36-pair checks; weakened bound mutation rejected. No solver sweep.
REQUEST: fresh review of REVIEW_REQUEST.md §§1–4. Then use the actual endpoint bound to select only the indicated residual patch obligations.
Suggested TREE: “Open3 transfer: endpoint margin T₀ lifts to T₀(1+K(1/3−r)), K≤11/2; endpoint + ≤15 explicit residual patch boxes (xband3, review pending).”
Suggested NOGO: “Literal b-quarter rule editing ≤2 quarters fails for every 0.3042≤r<1/3 (exact nine-point family, xband3); arbitrary colourings and metric transfer unaffected.”
