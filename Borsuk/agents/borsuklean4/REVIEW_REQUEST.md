# Review request: three contacts at squared radius 1/3

**Claim.** One T < 1 works for every compact diameter-one subset of ℝ⁴ whose minimum enclosing ball has squared radius 1/3 and whose centre has an affinely independent three-contact representation with positive weights. The five covering sets intersected with the input have diameter ≤ T. They may overlap; disjointise by taking the first containing class.

**Status.** Clean strict Lean replay passed for 64 modules, including two imported local proofs and twelve explicit compiled evaluations. All 564 direction and level triples and twelve bands match table.txt. Independent review requested. Not all of Open3, not dimension four, no explicit T.

## What to check

1. [Plug](Plug.lean) against [Route6](../lean6/Route6.lean). Are the extracted definitions identical? Does `open3_uniform_endpoint` put the quantifiers in the right order? Does `open3_of_below` leave exactly the half-open interval?
2. [Terms](Terms.lean) and [statement comparison](STATEMENTS.md) against [REDUCTION](../borsukhalf4/REDUCTION.md) and [CLOSED](../borsukhalf4/CLOSED.md). Check the edge labels and orientation conventions, especially m = 1/2, M = 3/2 and μ = 3/2. [Finite proof map](FINITE.md).
3. [Certificate](CERTIFICATE.md), [Checker](Checker.lean), [Table](Table.lean) and [levels](Levels.lean). Look for unsupported box restrictions or sign assumptions, particularly on the α comparison. The checker uses unbounded signed integers. Only Boolean verification of an explicit row is entrusted to compiled evaluation. Compare with the [independent verifier](../borsukhalf4/verify2.rs) if useful.
4. [Compact proof map](COMPACT.md). This is not a line-by-line transcription. Check the enlarged compact model family, closed support constraints at infinity, terminal colouring and positive slack at every transition. See [audit](PLAN.md) for paper scope qualifications; the formalisation does not need the ambiguous versions.
5. Check every printed dependency. `Three.dense`, `Three.endpoint_of_paint` and `Three.finite_of_osi` use only propext, Classical.choice and Quot.sound. Endpoints add exactly the twelve `Three.Cert.okN._native.native_decide.ax_1_1` for N = 0,…,11, not mathematical hypotheses.

## Replay

From the repository root with dependencies present:

```bash
shasum -a 256 -c Borsuk/agents/borsuklean4/SHA256SUMS
bash Borsuk/agents/borsuklean4/replay.sh
```

On macOS, `FAST=1` precompiles the same checker via Lean's C backend. The default does not load a plugin. Both use `native_decide` for the twelve rows. Each module runs with a single Lean thread and warnings as errors. Use a fresh replay for review; for diagnosing a module, `FROM=...` and `THROUGH=...` select an inclusive range after its prerequisites have succeeded. The replay writes generated files only in the proof directory's `out/`.

The finite-stage and endpoint-stage algebraic imports are [HalfCircle](../borsukhalf4/HalfCircle.lean) and [Endpoint](../borsukphases4/Endpoint.lean). The legacy Route6 file is used only for the literal declaration check. [Literature log](LITERATURE.md).
