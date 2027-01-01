# Result

**Certified:** Actual C succeeds at `g=.30, T=.9999`. Give eligible sites in `[0°,119°)` and `[119°,200°)` their own colours; send every other point to its strict nearest contact. The five colour sizes are 6, 11, 9, 7, 18 (contacts included). The maximum within-colour distance is in `[.976341364252,.976341364253]`, with the largest upper bound at sites 11 and 14 (zero-based).

**Certified:** None of the 97 long edges has a common owner, for any of the three contacts. There is no least incident height. The same arcs work for any positive per-owner gates: raising a gate only shrinks the arc colours, and any points added to an owner colour are pairwise below `T`. All 48 sites were already eligible at .30.

**Certified:** The closed §R windows give two bad sectors at every residue up to and including `g=.3000105`, even with fixed sectors 0 and 1. Above that gate the same witness has at most one bad sector at `s=34.24294743600092°`, even allowing any two sectors.

Replay: `python3 -O Borsuk/agents/helpers/arcrule/replay.py`. It reuses `../arcrcover/check.py` outward intervals on `../arcrcover/witness.json`; explicit checks verify strict owners, distances and arc membership. For §R the replay samples both residue events and their intervening cells.

Scope: this finite witness only; no universal claim for C or §R at a raised gate.
