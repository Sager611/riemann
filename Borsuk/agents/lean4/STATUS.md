WORKING
2026-12-02 03:28 UTC
TASK: Lean-check O5 = P7Cell r0 (r0 = 1957/5000 first). Split with lean5: lean5 = reduction (DirGood cover ⇒ P7Cell), lean4 = checker + soundness (certificate ⇒ DirGood on the cube surface). Interface FROZEN v1: Borsuk/agents/lean4/p7lean/INTERFACE.md (lean5's Skel.lean definitions verbatim; lean4 delivers P7Chk.Tmat, Tmat_surj, cover_1957).
Results so far:
- Own Lean-friendly certificate (p7lean/gen_cert.py): r0 = 1957/5000, D = 215/871, T = I − J/7, binary box trees on the 8 facets, 1,542 leaves, fixed multipliers per leaf (masked coordinates follow d, "zero-side" multipliers for degenerate sides), abs-sum box bound ≤ −2^-24 at all 11 vertices; exact rational check in Python passed (cert_1957_5000.txt).
- Lean checker defs (p7lean/check_defs.txt): parses the certificate string; facet 0 verified in Lean (#eval true) but the IR interpreter is slow (349 s per facet before memoisation); optimising.
Next: speed up the checker (memoisation / integer arithmetic), then leaf + tree soundness proofs.
