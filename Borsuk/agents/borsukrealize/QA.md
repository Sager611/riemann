# D7 verification

- [Link correction](REVIEW_REQUEST_LINK.md): both pinned legacy inputs pass; independently check every link including subsets in E, and run rejection controls. The five legacy rejections, independent E rejection, and two broken stress minors are expected failures.
- [Odd join](REVIEW_REQUEST.md): paper proof only for the geometric theorem. Both pinned witnesses satisfy its graph hypotheses. Removing labels 1 and 2 gives a rational squared-distance control valid for each: a regular 8-simplex (some labels repeat), diameter 1, positive-definite anchored Gram of rank 8. The old pivot (3,7) is unit, while (0,13) is a genuine active singleton. This is not a counterexample. Six deliberate graph mutations reject.
- [Lean](PrescribedJoin.lean): unit-vector Gram equality (Bessel, frame identity, unique coefficient-one partner) and the abstract singleton-port contradiction. The Euclidean lift, joins/spherical bounds, witness instantiation, and three-active-pair argument are in the paper, not formalized here.

Repository root:

```sh
a=Borsuk/agents/borsukrealize
shasum -a 256 -c "$a/SHA256SUMS"
python3 -B -O "$a/join_qa.py" | diff - "$a/JOIN_QA.txt"
lake env lean -j1 -DwarningAsError=true "$a/PrescribedJoin.lean" | diff - "$a/LEAN_QA.txt"
```

Python ≥3.12. Warning-strict Lean replay passed: leanprover/lean4:v4.35.0-rc2, Mathlib 065356127b1dc0016f66b7283ce0ce2c4055aa55; standard axioms only. Fresh independent proof review pending; no dimension settled.
