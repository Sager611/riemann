# Free 441-cut table: the mixed five-way failure shortens to four

At `c=433/625`, take the exact probe in [REVIEW_REQUEST.md](REVIEW_REQUEST.md). Masks denote omitted labels. Every row below strictly overlaps; deleting any cap leaves a common allowed label.

| Caps present (centres) | Omitted mask union | Private bits |
|---|---|---|
| `−z₃, −z₅, −z₂₅, −z₈₁, −w₄₉` | `127` | `2,4,8,64,32` |
| `−z₃, −z₅, −z₈₁, −z₅₇` | `127` | `2,4,64,8` |

The free four-label centre `z₅₇ = −z₇₀` folds `25 OR 49` at the same probe. It is the only hit among the ten folded caps, yielding `31 > 30`. Refitting only `z₂₅,w₄₉` cannot repair the four-cut. Minimal by deletion, not minimum over all cuts.

**Release all centres.** `strong.json` passes the 238-cap pair system, the 441 listed cuts and all ten folds at `692799/1000000 < 433/625`. Thus (F) and the two orbit cuts `3,5,81,57` and `3,5,25,113` hold simultaneously on the new assignment. Exact replay and scope: [REVIEW_REQUEST2.md](REVIEW_REQUEST2.md). The original five-cut and other unlisted cuts were not tested on the release.
