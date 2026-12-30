# Replay

Assertions must be enabled. From this directory use Python 3.11+.

```sh
shasum -c SHA256SUMS
python3 -B audit.py
python3 -B balance.py
```

These two standard-library checks suffice for the 105-pair lower bound, exact free and all-affine optima, strict upper witnesses and five-contact branch classification. [audit.py](audit.py) scales the rational coordinates to one integer denominator. [balance.py](balance.py) independently regenerates optimal proper labellings, reads [all5.jsonl.gz](all5.jsonl.gz) one row per labelling, and checks strict scores or positive comparison circuits. The per-point row multiplier is the smallest positive integer making its homogeneous coordinates integral. Within each point the four comparison indices are in increasing rival order. The strict score records contain four rows of five integers with the fifth score set to zero. A dual record lists comparison index and integer mass. The checker verifies all five colour balances including the redundant last one, and independence after deleting one comparison. The four-contact subset uses explicit labels and stresses in [hardstress.json](hardstress.json).

For the independent rational/SAT checks and numerical controls:

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for f in hard negative count contrast forces receipts; do
  uv run --no-project --with python-sat --with numpy --with scipy python -B "$f.py" || exit 1
done
```

[hard.py](hard.py) uses a second graph-colouring encoding. [negative.py](negative.py) corrupts coordinate denominators, diameter, distinctness, threshold indices and scores in both geometries and tests both exact solvers, plus isolation witnesses and a damaged stress. [contrast.py](contrast.py) checks the fixed-normal and centred optima. [forces.py](forces.py) only reports **numerical** point-space residuals. [receipts.py](receipts.py) checks [ledger.jsonl.gz](ledger.jsonl.gz), [TABLE.tsv](TABLE.tsv), all selected comparison circuits and stored adversarial outputs. The eight full-cloud active-set rechecks require the sibling [input archive](../borsukcomplete45/data/).

## Discovery code, not needed for certification

Use a separate copy for searches; they write proposals. The sequence for the exact examples is north.py → refit.py n4 n5 → pack.py → packstress.py → essential.py. The warm start depends on the earlier numerical file cb_r333_f_best.npy. No numerical files are needed for the two standard-library checks. [essential.py](essential.py) proposes diagrams isolating one long edge each; [audit.py](audit.py) validates the 105 records in each file directly. [classify.py](classify.py) uses numerical basis hints, [exactlp.py](exactlp.py) uses fraction-free pivots, and [balance.py](balance.py) verifies their output without trusting either. [policy.py](policy.py) with [dc.py](dc.py) and [fallback.py](fallback.py) produced the fixed-frame upper and lower witnesses by branching and cycle cuts.

The grid sequence is seed.py with separate invocations for cap, lift, five, other; fit.py; controls.py; circuits.py; game.py on the named seeds; counter.py (compile counter.cpp as C++20 first); receipts.py --create. These are search routines, not prerequisites for replay. Floating optimizer status, random libraries and time limits do not enter the exact proofs.
