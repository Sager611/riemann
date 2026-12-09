BLOCKED
2026-12-09 13:44 UTC — wave 3 continuation; one implication unchanged: no FREECAP contradiction on fat squared `r∈[.34,.355]`, `T₀=.9999`, weights `≥.2`, facets `≥.14`.

- [x] @xmid4 Reviewer test: two E guard-tail arms, opposite-side/height bridge, same contacts. Fixed E joint test slack −.10107; two coupled c26 starts did not return a residual-valid candidate. Numerical only. No mask/grid expansion.
- [x] @xmid4 Exact partial H: an opposite-side bridge `D–v` is admissible on E throughout `[.345,.346]` and the path `¬D→D` survives. But every site-3 mate of v has `d²<39/50`; `¬v` has no outgoing implication and no directed cycle can use this bridge in a same-frame extension. This bars only this tip.
- [x] @xmid4 Exact logical reduction: after deleting one far cross-side clause from a minimal failing family (retaining H XOR), its two tips are forced in by the remaining satisfiable instance; they need not lie in disjoint pieces. Thus the residual is H bipartiteness and G-independence of all such forced-in sets.
- [x] @xmid4 QA: `bridge_check.py` exact `-O`, strict mypy and Ruff; separate 45-pair and literal replay at `r=(147/250)²`, moved-tip negative control.
- [ ] @xmid4 No two-way exact bridge, no band-wide exclusion, no Lean claim. More starts or a bridge alone cannot decide the target.

REQUEST: fresh review of Section H in `REVIEW_REQUEST3.md` (deletion criterion, one-way bridge and mate bound); F/G unchanged. No new NOGO for FREECAP. `bridge_check.py` replays H.
