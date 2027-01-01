# Full active-gate cover

**Numerical: no threshold witness.** Eight restarts each at r=.322 (extreme triangle), m=24 and 32. Neither reached .9999 with all constraints. The 1/3 endpoint was not tested.

**Certified:** `witnesses.json` contains the best feasible rows found with all three anchors long. Each row has strict nearest owners and active-gate eligibility, diameter ≤1 including contacts, and an overlapping chain covering [0,240] at width 120.04. Lower bounds rounded down:

| m | Minimum designated length | Minimum anchor length |
|---:|---:|---:|
| 24 | .997000000318 | .999952049263 |
| 32 | .996999999999 | .999952001229 |

`python Borsuk/agents/helpers/arcfullactive/replay.py` checks both rows with rational and outward-rounded arithmetic.

**Numerical, infeasible:** `losses.json` records the relaxed fits separately. At target .999952, the least-loss fit for each m was restart 5:

| m | Loss | Min. designated | Min. anchor | Max. geometry residual | Max. gate/angle residual |
|---:|---:|---:|---:|---:|---:|
| 24 | 2.55e−5 | .99875698 | .99883838 | .00331 | .000691 |
| 32 | 6.65e−6 | .99943481 | .99940639 | .00179 | .000299 |

`search.py` combines the 12-residue active seed and its anchors with the full-cover seeds, varying owner assignments. **Numerical limitation:** these local fits do not bound what other assignments or geometries can achieve.
