# Endpoint result

**Numerical:** No unit fit or fit above .9999 was found at the equilateral endpoint r=1/3, g=.285. Eight starts each at 24 and 32 pairs included fixed and varying omissions. Best common-length objectives: .998157160240 (24), .999868413688 (32). Linearized and unequal-length continuations did not clear .9999.

**Certified:** `witness.json` has 32 designated pairs of exact length .999868411 after midpoint normalization; their bad-start intervals strictly cover [0°,240°]. Thus both k=0,1 windows have a pair for every residue, certifying the same lower bound for every Rₙ at this endpoint.

- **Certified:** Coverage slack ≥3.97e−5°; all other site–site and site–contact squared distances ≤1−3.58e−9. Squared norm slack ≥4.29e−9 and squared height slack ≥9.11e−9.
- **Certified:** Normalization moves each point <1e−12, changes bearings <2e−8°, and changes any distance <2e−12. `check.py` encloses the normalized points and their bearings with outward-rounded intervals.
- Replay: `uv run --no-project --with numpy python Borsuk/agents/helpers/arcunitend/check.py`. Search: `search.py`; the stronger continuation uses `--focus 4 --linear-steps 160`.

Scope: a finite witness below .9999, not an upper bound or a refutation at this endpoint. Neither unit saturation nor the implication for rule C on bounded sets is settled here.
