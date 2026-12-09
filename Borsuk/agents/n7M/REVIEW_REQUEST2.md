# (M) follow-up: freed joint systems and surviving obstruction

At c=433/625, two separate exact feasible assignments strengthen `REVIEW_REQUEST.md`:

1. `joint_free_11-35-38-41-42-70-98-100_polished.json`: all radial witnesses, all z of sizes 1,2,5,6, plus the eight listed size-three masks and their antipodes. **Every** remaining cut on 184 caps, not just pairs. 28,695 branches / 5,543 full-union hull prunes. This includes z₁₁, which cannot be added to the old fixed 168-cap assignment.
2. `joint_free_skeleton_orbit.json`: all antipodal centres and radial faces (238 caps omitting duplicates); every shared-colour and disjoint-cap pair, and 441 specified multiway cuts simultaneously. The omitted masks of a cut are listed below; their union is always all seven labels.

| Cut family | Omitted masks in one cut | Count |
|---|---|---:|
| Fixed-core radial faces | P∪{j} for all j∉P, |P|=2,3,4, centres −w | 21+35+35 |
| Boolean tetrahedron | [7] ∖ (T ∖ {i}) for all i∈T, |T|=4, centres z_(T∖{i}) | 35 |
| Recurrent mixed Boolean triple orbit | P∪A₁, P∪A₂, P∪A₃, with |P|=2 and a 1+2+2 partition of Pᶜ, centres −z | 21·5·3 |

The first claim uses the exact full DFS proof in `REVIEW_REQUEST.md`. For the second, pair cuts use signed squared comparison with −γ. The 441 fixed cuts use the same outward-ray convex hull check independently of DFS. For each 1+2+2 partition the checker chooses its singleton in five ways, then pairs the first remaining label with one of the three others, producing every unordered pair split once. Sizes 1 and 6 radial witnesses duplicate singleton antipodal centres by the positive dependence argument. The known regular/template incompatibility is not extrapolated: `MINIMAL_FAILURES.md` records actual failed cuts and their independently checked releases.

From repo root, set the environment as in the first review and use `bash .scratch/memcap.sh 290 90 uv run --no-project --python 3.11 --with numpy python -O Borsuk/agents/n7M/check_restricted.py FILE --faces 2345 --centres 23` with:

- `--masks 11 35 38 41 42 70 98 100` for claim 1;
- `--skeleton --orbit` for claim 2. **Do not** omit these flags and call this a full pass.

**Numerical frontier only.** Full system restarted at c=.717 and passed all cuts numerically at .70775 before continuation failed; no certified boundary at 1/√2. All triples + skeleton stalled at .01338 pair / .01379 squared hull miss; Boolean-only from the exact 441-cut witness stalled at .01343/.01540. A universal obstruction must use some unlisted cut and some three-/four-label antipodal centre. No full (M) verdict; no implication for the actual row-3 cap or Lean settlement.
