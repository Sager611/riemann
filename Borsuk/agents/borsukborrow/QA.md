# Replays — 2026-12-20

From repository root, Python ≥3.12:

```sh
bash Borsuk/agents/borsukborrow/replay.sh
shasum -a 256 -c Borsuk/agents/borsukborrow/SHA256SUMS
```

| Check | Observed |
|---|---|
| Two-port geometry, 72 sites | All four `(0,Q),(2,A₀),(2,A₁),(2,A₂)` at `3−4/10¹⁶`; 141 edges, every monochromatic pair audited |
| Quotient | Fixed-old UNSAT in 3 states; variable-old UNSAT in 25; first-hit deletion SAT |
| Literal two-port controls | Each exit 1 with its sole requested cause: support signature / old port / new port |
| 15-site obstruction | Separate old SAT at `3/4` in 13 states; joint UNSAT in 174; plain four UNSAT in 220; five SAT |
| 17-site obstruction | Separate old SAT at `9/4` in 15 states; joint UNSAT in 174; plain four UNSAT in 220; five SAT |
| Main controls | Either unilateral mate is compatible, simultaneous pair >3; each actual one-borrower deletion is joint SAT; weighted distance refinement is discrete |

Replay: Python 3.12.12, optimized, single thread, 16-second limit, ≤36 MB, 2 s. One-off equality against the pinned generator matched all 34 exact coordinates, types and old rows and all 17 signed IDs. The replay imports neither predecessor.

```sh
ruff check --no-cache --select ALL --ignore D203,D213 Borsuk/agents/borsukborrow/{hold_check,obstruction}.py
mypy --strict --no-incremental --cache-dir /dev/null Borsuk/agents/borsukborrow/{hold_check,obstruction}.py
bash -n Borsuk/agents/borsukborrow/replay.sh
lake env lean Borsuk/agents/borsukborrow/Correction.lean
lake env lean Borsuk/agents/borsukborrow/Obstruction.lean
```

Ruff 0.14.14: all checks passed (two mutually exclusive docstring conventions disabled). Mypy 1.20.2: no issues in two files. Shell syntax clean. Lean 4.35.0-rc2: both passed (48 s and 65 s); `glueGuarded`, `noFour`, `forcedNear`, `fallbackMargin` use only `propext, Classical.choice, Quot.sound`; `zeroHeightDistances` uses `propext`, `zeroHeightNoPivot` uses `propext, Quot.sound`. The Lean grid search uses kernel `decide`; neither Euclidean coordinate construction nor the full compactness argument is formalized.

Manual cross-check: a grid off-diagonal across rows gives `9/4+3/4=3`; the borrower forward/backward squares straddle 3/2 and the forward one is <3/4. In the bilateral comparison the planar change contributes 5/4 above the actual square, while each unilateral comparison subtracts the W cross term. In the four-colour proof with a Q-borrower, a full Q row or full colour-2 column exhausts the capacity alternatives; each leaves an explicitly blocked spot.
