# Replay

From repo root, with `LEAN_RUNNER` set to the approved Lean runner:

```sh
bash Borsuk/agents/borsukrainbow/replay.sh
bash "$LEAN_RUNNER" -- lake env lean -j 1 -DwarningAsError=true Borsuk/agents/borsukrainbow/Selector.lean
```

- Exact bigint rational controls: three packing scales; four true unit activations at each scale; strict cutoff and legal retag; high-product boundary; finite-polar outer candidate; lifted objective; two joined apices. Replay checks hashes, types and lint, then rejects seven named mutations.
- Lean: `outerPolar_bound`, `contract_outerPolar`, `closedProduct`, `assemble`, `chart_from_cover`, radial distance and cutoff constants. The kernel checks the quantitative chart bridge with a supplied uniform chart cap and the converse construction from a smaller cap. Seven printed axiom lists contain only `propext`, `Classical.choice`, `Quot.sound`.
- Paper only: strict finite tests furnish a uniform chart cap; source recovery, low-demand equivalence, lifted feasibility, packing scope and spherical join. Neither replay proves universal BHP or settles dimension 7.
