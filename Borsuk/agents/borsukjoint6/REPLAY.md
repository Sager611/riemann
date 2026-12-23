# Replay

From the repository root (Python ≥3.12):

```sh
d=Borsuk/agents/borsukjoint6
shasum -a 256 -c "$d/SHA256SUMS"
python3 -B -O "$d/controls.py"
for mode in drop-ties linear-error unexpanded-radius; do
  rc=0
  python3 -B -O "$d/controls.py" --negative "$mode" || rc=$?
  test "$rc" = 1 || exit 1
done
ruff check --select ALL --ignore D203,D213 --no-cache "$d/controls.py"
mypy --strict --no-incremental --cache-dir /dev/null "$d/controls.py"
lake env lean -j1 -DwarningAsError=true "$d/JointTable.lean"
```

The positive controls require exit 0; each negative mode must reject for its named false replacement. Rational checks support the complete phase proofs in [CONTROLS.md](CONTROLS.md), not a sample of phases.

Lean scope: firm endpoint contraction, midpoint contraction, squared near-unit error, and the explicit buffered compact table lift given near-endpoint representatives and score/height Lipschitz bounds. The support completion, spherical clip/fibre model, existence of representatives from a net, and uniform converse are paper proofs in [REVIEW_REQUEST.md](REVIEW_REQUEST.md). All six printed theorems use only `propext`, `Classical.choice`, `Quot.sound`. No computed passing level or all-frame obstruction.
