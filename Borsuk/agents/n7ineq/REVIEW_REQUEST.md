# Q12: pair-fold cap budget at c = 433/625

**Claim for review.** Every full (M) assignment satisfies the inequality below. The exact 441-cut assignment with all centres free violates it: weighted count 31, bound 30. The same probe gives an inclusion-minimal Boolean four-cut independent of the two rows it replaces. No unrestricted (M) verdict.

## Inequality and proof

Use omitted masks, with union `127` meaning no allowed label. Let `m = (3,5,25,81,49)` and let `u = (z₃,z₅,z₂₅,z₈₁,w₄₉)` be the unit mandatory vectors. For unit \(q\in H=\{x\in\mathbb R^7:\sum x_i=0\}\), set

- \(a_i=\mathbf1[-q\cdot u_i>c]\), the original cap hit;
- \(b_{ij}=\mathbf1[-q\cdot z_{m_i\,\mathrm{OR}\,m_j}>c]\), the folded cap hit, using the free Boolean centre of the union mask (sizes 3 or 4).

Then

\[
6\sum_{i=1}^5 a_i+\sum_{i<j} b_{ij}\ \le\ 30.\tag{F}
\]

Indeed, for each pair \(i,j\), replace both caps by the cap of its union mask. The four omitted masks still cover `127`, so full (M) forbids their simultaneous overlap: \(b_{ij}+\sum_{k\notin\{i,j\}}a_k\le3\). This holds even if the resulting cut were not minimal, since a minimal forbidden subcut would also overlap. Sum the ten inequalities; each original hit occurs \(\binom42=6\) times. The two label swaps (2 3), (4 7) generating the typed cut stabilizer permute the terms and preserve the weights. No symmetry of the actual vectors is assumed. The proof uses ten folded cuts, not the original five-cut inequality; five original hits alone only reach equality in (F).

## Exact replay

Use `../n7M/joint_free_skeleton_orbit.json` (SHA-256 `3be3933df0a0843500478cd4e236a82ad1b8dcffb760b2188072a01ac21e03a8`) unchanged. For

```
Q = (-100000000,24428128,6733079,44728865,-26175269,7155663,43129534)
```

we have `sum(Q)=0`; take \(q=Q/\|Q\|\). For each positive integer mandatory ray \(r\) the checker counts the negative cap iff \(d=-Q\cdot r>0\) and \(625^2d^2>433^2\|Q\|^2\|r\|^2\). No rounding. All five originals hit. Among union masks `7,27,83,51,29,85,53,89,57,113`, only `57 = 25 OR 49` hits; here `z₅₇ = −z₇₀`. Thus (F) reads `31 ≤ 30`.

The four omitted masks `3,5,81,57` cover `127`, with private bits `2,4,64,8` respectively. So the Boolean four-cut overlaps strictly even if \(z_{25}\) and \(w_{49}\) are changed arbitrarily while those four rays stay fixed. This is not a claim that (F) itself remains violated under such changes.

From repo root:

```sh
export UV_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 MallocLargeCache=0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=Borsuk/agents/n7M
bash .scratch/memcap.sh 290 45 uv run --no-project --python 3.11 --with numpy python -O "$p/check_restricted.py" "$p/joint_free_skeleton_orbit.json" --faces 2345 --centres 23 --skeleton --orbit
bash .scratch/memcap.sh 290 15 uv run --no-project --python 3.11 --with numpy python -O Borsuk/agents/n7ineq/check.py
```

The first replay passed all pairs and 441 cuts; the second reported `31 > 30`. Appending `--opposite` to the second rejects with exit 1. Strict mypy and Ruff passed. No fit or enlarged search. (F) separates one assignment, not the 441-cut feasible set; full (M), the row-3 cap, and SNAP⁺ remain open. No finite-to-compact step or Lean settlement is claimed.
