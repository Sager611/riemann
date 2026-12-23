# D7 replay

From repository root:

```sh
a=Borsuk/agents/borsukowners8
shasum -a 256 -c "$a/SHA256SUMS"
python3 -B -O Borsuk/agents/borsukstress8/check.py
python3 -B -O "$a/check.py"
ruff check --no-cache --select ALL --ignore INP001,D203,D213 "$a/check.py"
lake env lean -j 1 -DwarningAsError=true "$a/OwnerRepair.lean"
```

[Original controls](stress-replay.log), [exact repairs and abstract negatives](controls.log), [Lean output](lean.log). The six simplex coordinates have zero sum, with a positive diagonal metric and three extra coordinates. Repair witnesses use labels 0–3 (anchors), 4–14 (Y), 15–18 (other). Both the conflict loans and the whole-graph colourings are checked; the abstract negative also has a literal K₁₀. No pool expansion.

All five Lean declarations list only propext, Classical.choice and Quot.sound. They do not prove the full geometric theorem. See [the review request](REVIEW_REQUEST.md) for paper dependencies and the open split-port case.
