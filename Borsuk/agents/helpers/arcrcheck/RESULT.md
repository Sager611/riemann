# Rₙ exact replay

**Certified:** All 60 cell winners have designated minimum strictly above .999998 in admissible real geometry, with every designated bearing strictly inside its window. Overall minimum has floor **.9999988778399** on the 10⁻¹³ grid (n=12, variable r=.3279157390384549, g=.29, omit 222222222222).

| Input | Passed | Floor of weakest minimum |
|---|---:|---:|
| `../arcrext/best.json` | 24/24 | .9999999000760 |
| `../arcreq/witnesses.json` | 24/24 | .9999998008780 |
| `../arcrvar/best.json` | 12/12 | .9999988778399 |

**Certified evidence:** `check.py` checked 900 designated lengths, 30,300 site–site and 5,400 site–contact squared distances, exact slab admissibility, and all 1,800 site assignments. Only the n=4 variable row at r=.32229257584674503 needed the <10⁻¹⁰° inward contact-gap adjustment. `CERTIFICATE.md` gives the interval error argument, exact equality contacts at r=1/3 and the diameter-one completion.

Replay: `uv run --no-project --with numpy python Borsuk/agents/helpers/arcrcheck/check.py` (checker uses only the standard library).

**Scope:** These finite witnesses refute the proposed Rₙ upper bound .9999 in all tested mesh/slab cases. Rₙ is only a sufficient test for rule C: no failure of C, claim about other meshes, or bounded-set partition conclusion follows.
