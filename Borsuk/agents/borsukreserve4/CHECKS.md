# Replay and scope

From the repository root, with the configured Lean environment:

```sh
lake env lean -j 1 -DwarningAsError=true Borsuk/agents/borsukreserve4/Joint.lean
lake env lean -j 1 -DwarningAsError=true Borsuk/agents/borsukorbit/Returns.lean
lake env lean -j 1 -DwarningAsError=true Borsuk/agents/borsukdouble/Wall.lean
lake env lean -j 1 -DwarningAsError=true Borsuk/agents/borsukmarked/Cropped.lean
```

| Raw receipt | Exit | Scope |
|---|---:|---|
| [Joint](lean.log) | 0 | Finite real split construction, guarded clause equivalence, arbitrary directed pin paths, scalar cosine bound, exact integer root geometry and slot affine constraints. Kernel `decide` for the six-site geometry and mask checks; no native decision axiom. |
| [Returns](lean.borsukorbit.log) | 0 | Five named scalar/set lemmas, no native decision axiom. |
| [Wall](lean.borsukdouble.log) | 0 | Nine algebraic results; `exterior_boxes` depends on `exterior_boxes._native.native_decide.ax_1_1`. |
| [Cropped](lean.borsukmarked.log) | 1 | Original source: missing `noncomputable` for Real division at line 80. Five theorem axiom prints alone are not a successful strict replay. |

Positive: all diameters, marks and actual witnesses; two simultaneous guarded repairs and one returns-only repair; adaptive escape via a coherent common fan. Negative: their majority loses against **every** switch-mark pair at the chosen phases; deleting the actual guard witness deactivates the expected endpoint. The exact tie also has a strict-incidence variant in the proof. Manual QA: checked both reserve slices against the same edge table, the outward costs on both shoulders, simultaneous switch guards, open removals/closed additions, and the active-input limit quantifiers. Planar geometry, compactness and the unrestricted phase-existence problem are not kernel checked.
