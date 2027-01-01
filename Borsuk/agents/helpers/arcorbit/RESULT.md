# Finite orbit Q

**Numerical: 40 strict witnesses survive both greedy exclusions.** Every tested cell has a witness; 46/48 attempts were strict before the exclusions. The optimizer omitted the greedy constraints; the independent replay checks them on every explored pair and its periodic lifts.

| m | Shape (r, gate) | Strict / greedy (of 8) | Best greedy seed | Shortest designated edge | Longest site-related distance |
|---:|---|---:|---:|---:|---:|
| 3 | extreme (.322, .300) | 8 / 8 | 6 | .999999950125 | .999999953441 |
| 3 | equilateral (1/3, .285) | 8 / 8 | 1 | .999999950298 | .999999953662 |
| 5 | extreme (.322, .300) | 8 / 8 | 5 | .999999950276 | .999999958490 |
| 5 | equilateral (1/3, .285) | 8 / 8 | 4 | .999999950001 | .999999956969 |
| 7 | extreme (.322, .300) | 7 / 4 | 0 | .999999950042 | .999999975157 |
| 7 | equilateral (1/3, .285) | 7 / 4 | 0 | .999999950000 | .999999950000 |

- **Numerical margins, listed seeds:** designated edges clear .9999 by >9.9949e−5; site-related distances clear 1 by >2.48e−8 (contact–contact equality is allowed). Squared-radius slack >6.83e−8; gate, owner score and lifted angle slacks each >9.99e−8 (angles in radians).
- **Numerical misses:** m=7 seed 7 fell short at .999471589095 (extreme) and .998046972025 (equilateral). Five other strict attempts failed a free exclusion and one failed a same-owner exclusion.
- **Replay:** [attempts.jsonl](attempts.jsonl) stores all 48 geometries in pair order, as `(x,y,h,lifted angle in radians)`. From the root run `python Borsuk/agents/helpers/arcorbit/audit.py`; [audit.py](audit.py) guards greedy endpoint, distance and owner tests at 1e−10. [pilot.py](pilot.py) (NumPy/SciPy) regenerates the data and replays the loss with `--check`.
- **Limit:** These are floating-point finite orbits, not interval certificates or configurations shown to block every start on the circle.
