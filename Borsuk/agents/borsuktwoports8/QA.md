# D7 replay

From repository root:

```sh
a=Borsuk/agents/borsuktwoports8
shasum -a 256 -c "$a/SHA256SUMS"
python3 -B -O Borsuk/agents/borsukstress8/check.py
python3 -B -O Borsuk/agents/borsukowners8/check.py
python3 -B -O "$a/check.py"
ruff check --no-cache --select ALL --ignore INP001,D203,D213 "$a/check.py"
lake env lean -j 1 -DwarningAsError=true "$a/TwoPorts.lean"
```

[Parent replays](parents.log), [exact controls](controls.log), [lint](lint.log), [Lean axioms](lean.log). Both positives check all 171 squared distances, anchor affine rank, actual independence, masks, the two same-port conflicts, all four loan choices and an unrestricted nine-colouring. The second positive fills allowed holes shared across distinct active ports. The exact negative is abstract: it rejects all four loans and all unrestricted nine-colourings, accepts ten colours, and exhibits the disjoint triangles in the ambient-four anchor link that obstruct realization.

**Manual checks.** The positive anchor differences have determinant −3675/704969; same-port owners differ by one unit on one normal axis, and cross-port squared distances are 3/4. In the negative, six Y sites and the anchor triangle consume the whole nine-colour budget. Both O-universal owners must use their Y port colours, forcing the other two owners to the same sole anchor colour; they are adjacent. The proof also covers cross-port K₄ and triangle-with-pendant cases not realized by the positive coordinates.

**Lean scope.** Four supporting statements, only propext, Classical.choice and Quot.sound. No geometric or finite-to-compact theorem is formalized here.
