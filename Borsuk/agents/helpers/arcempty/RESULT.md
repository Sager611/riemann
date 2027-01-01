# Empty high lists at g=.37, T=.9999

**Certified:** All three contact shapes admit five empty highs with max gap <90°. Every rotated Q₃ contains an empty high, even if Q₂ gets a fresh sixth colour. At r=.322 equilateral, eight distinct bearings also work.
**Certified:** The supplied r=1/3 example, replayed with scale .99999, gives a long clique at 0°, 120°, 240°. Its three empty highs cannot share just colours 4 and 5.

| Witness | Bearings in degrees (numerical) | Max gap (numerical) |
|---|---|---:|
| `equilateral-8.json`, five-site subset 0,2,3,5,7 | 0, 72.385, 143.946, 216.135, 287.906 | 72.385° |
| `extreme-5.json`, r=.322 | 0, 81.818, 146.789, 214.594, 294.175 | 81.818° |
| `third-5.json`, r=1/3 equilateral | 0, 89.999885, 132.577, 222.534, 308.262 | 89.999885° |
| `equilateral-8.json`, all eight | 0, .000115, 72.385, 143.946070, 143.946185, 216.135, 216.178, 287.906 | 72.385° |

**Certified controls:** All shapes pass for 1, 3 and 4 (bearings in the matching JSON files); the triples and fours have max gap <180°. Six and seven also pass in the r=.322 equilateral shape by subsets of eight.
**Certified replay:** From repo root, set `d=Borsuk/agents/helpers/arcempty`; run `uv run --no-project --with numpy python -B "$d/cert.py" "$d"/*.json`. Rational coordinates and enclosing contact square roots check all distances, owners, heights and gap signs. All pilot witness slacks checked by replay exceed 9.99e-5; fixed contact pairs may equal 1.

**Numerical:** `uv run --no-project --with numpy --with scipy python -B "$d/pilot.py"`: 8 attempts per cell (3 even + 5 free bearings for n≥3), 24 cells. Best failed common slack below; columns are extreme .322, equilateral .322 and equilateral 1/3. Dashes mean the direct cell succeeded.
| n | Extreme | Equilateral | 1/3 |
|---:|---:|---:|---:|
| 2 antipodal | −.005435829 | −.007320284 | −.010017252 |
| 5 | — | −.009308552 | — |
| 6 | −.000867144 | −.008334520 | −.007126964 |
| 7 | −.006202959 | −.020890226 | −.020764168 |
| 8 | −.003347511 | — | −.009405225 |

**Numerical limits:** Best regular-pentagon slack was ≈−.009741795 in each shape. Losses are not infeasibility bounds. The certified finite witnesses refute the named colouring rules, not arbitrary five-colourings.
