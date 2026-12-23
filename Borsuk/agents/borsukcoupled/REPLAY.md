# Replay

From the repository root (Python ≥3.12):

```sh
d=Borsuk/agents/borsukcoupled
shasum -a 256 -c "$d/SHA256SUMS"
python3 -B -O "$d/controls.py"
lake env lean -DwarningAsError=true "$d/MaskBounds.lean"
lake env lean -DwarningAsError=true "$d/ExteriorKernel.lean"
```

Exact controls exit zero: shared lender, strictly masked arc-endpoint return, activation at seam ties, and projected kernel cases. They check rational leaves, not phase samples. Both lints passed (Ruff all applicable standalone-file rules; mypy strict).

Lean prints only `propext`, `Classical.choice`, and `Quot.sound` for the reported theorems; no `sorryAx`. Coverage: scalar angular exclusion, small-slope gap and seam equality, compact forced-set extension, and closed cross-trace projection. The Euclidean-to-scalar contact bounds, arc endpoint transfer, and full cutoff are paper proofs; see [review request](REVIEW_REQUEST.md).
