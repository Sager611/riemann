# Free 441-cut table: the mixed five-way failure shortens to four

At `c=433/625`, take the exact probe in [REVIEW_REQUEST.md](REVIEW_REQUEST.md). Masks denote omitted labels. Every row below strictly overlaps; deleting any cap leaves a common allowed label.

| Caps present (centres) | Omitted mask union | Private bits |
|---|---|---|
| `−z₃, −z₅, −z₂₅, −z₈₁, −w₄₉` | `127` | `2,4,8,64,32` |
| `−z₃, −z₅, −z₈₁, −z₅₇` | `127` | `2,4,64,8` |

The free four-label centre `z₅₇ = −z₇₀` folds `25 OR 49` at the same probe. It is the only hit among the ten folded caps, yielding `31 > 30` in the weighted budget. Refitting only `z₂₅,w₄₉` cannot repair the four-cut. This is minimal by deletion, not a minimum-size failure over all cuts. No search or inference about fully released feasibility.
