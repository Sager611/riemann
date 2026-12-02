"""shapemap2.py — PROVED-margin shape map for SNAP5 with the window refinement (agent low5). For a five-contact shape (r, d), the
reduced set J (SNAP steps 4-5) has r_J in the window W = [r - d², min(3/8, (r - d²)/(1 - ε*)²)] because diam K′ ≥ diam σ(K) = 1 - ε*.
So the shape disappears iff the PROVED margins on W exceed ε*(r, d): Open4 margin on W (four-contact J) and, for the part of W below
1/3, Open3 margin (three-contact J). Prints the needed margin and window per (r, d)."""
import math
def eps(r, d):
    R = math.sqrt(r); Rp = math.sqrt(r - d * d); t = d + math.sqrt(1 - r + d * d); return (d + R - Rp) / (R + t)
def window(r, d):
    e = eps(r, d); lo = r - d * d; hi = min(3 / 8, lo / (1 - e) ** 2); return lo, hi, e
rs = [0.30, 0.31, 0.32, 1 / 3, 0.345, 0.36, 0.37, 0.3727, 0.375]
ds = [0.0054, 0.0139, 0.03, 0.05, 0.07, 0.10, 0.12]
print('| r \\ d | ' + ' | '.join(str(d) for d in ds) + ' |'); print('|' + '---|' * (len(ds) + 1))
for r in rs:
    cells = []
    for d in ds:
        if d > math.sqrt(r) / 4: cells.append('—'); continue
        lo, hi, e = window(r, d); cells.append(f'{e:.4f} on [{lo:.4f}, {hi:.4f}]')
    print(f'| {r:.4f} | ' + ' | '.join(cells) + ' |')
