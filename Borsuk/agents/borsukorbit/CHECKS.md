# Replay

From the repository root:

```sh
D=Borsuk/agents/borsukorbit
(cd "$D" && shasum -a 256 -c SHA256SUMS)
python3 -B -O "$D/check.py"
python3 -B -O "$D/check.py" --hinge
! python3 -B -O "$D/check.py" --mutate drop-witness
! python3 -B -O "$D/check.py" --mutate force-fan
! python3 -B -O "$D/check.py" --mutate equal-depth
! python3 -B -O "$D/check.py" --hinge --mutate own-only
lake env lean -j 1 -DwarningAsError=true "$D/Returns.lean"
```

Two baselines: every monochromatic distance < .999. Mutations reject on missing activation, reserve collision, incompatible crossed pair, and pinned own return respectively. Strict typing, format and lint pass. Lean: three scalar lemmas use standard axioms; own-union and reserve-removal use none.

Manual QA: directed arc lifts both ways, strict gate on the moved endpoint, ties and both real witnesses in the compact limit, switched traces checked against the opposite reserve, every cross-block dot and original exterior/long baselines. The 372-box wall and supporting Lean replay pass; the wall's box theorem uses its original native decision certificate. Paper geometry/compactness pending independent review.
