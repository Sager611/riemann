# QA

```sh
D=Borsuk/agents/borsukdirect
uv run --no-project python -B -O "$D/check.py"
uv run --no-project python -B -O "$D/check.py" --mutate  # exit 1: envelope collision 0,3
mypy --strict --cache-dir /dev/null "$D/check.py"
ruff check --no-cache --select ALL --ignore COM812,D103,D203,D213,EM101,FBT001,INP001,N817,PLR2004,T201,TRY003 "$D/check.py"
lake env lean "$D/Direct.lean"
(cd "$D" && shasum -a 256 -c SHA256SUMS)
```

Exact audit: 15 unit sites, all squared pairs, sharp old cover, no four cover, a five cover. Independent recurrence: take the first remaining site, enumerate every stable class containing it, then recurse on the complement with one fewer class. The four tilted cross squares, both legal completions, all permitted labels at the cap/height/row tie, an actual old-top move, and the unguarded positive-height collision and repair all replay. No rounding-based graph decisions.

Manual proof check: traced every colour-pair family, the duplicated-contact limit and the two-nonneighbor list count; the compactness maximum is over one ordered seven-site space, not over finite supports of unbounded size. The convex transfer uses the product of the two class masses, not a separate estimate on each endpoint.

Lean replay passed without warnings. Printed axioms: propext, Classical.choice, Quot.sound. Checks the triangle, metric estimates and weighted transfer, not the full row or seven-site list/compactness proof.
