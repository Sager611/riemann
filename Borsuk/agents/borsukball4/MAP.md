# Ball-cut contact graph map

The [join classification](JOINS.md) is exact. This page instead tests **unrestricted** finite graphs inside Ω = K ∩ {τ≤1/2}, including true ball/contact intersection strata. Thresholds on finite sets do not certify a cover of Ω or K.

## Six representative families

All radii in the table are squared. The common centre is the origin. [family.py](family.py) constructs a rational Gram matrix with diagonal r and off-diagonal r−Dᵢⱼ/2; it checks rank three and positive balance by elimination. D denotes squared distances.

- Regular: all six D = 8r/3.
- One shortened edge: five equal long edges, short deficit min(4/5,16(.375−r)/(1−8(.375−r))) before scaling the squared distances to the exact radius.
- Two shortened opposite edges: each short deficit 3−8r; four long edges are unit.
- Adjacent or star: shrink two or three edges incident to one contact by equal deficits. Take 32 rational bisections up to .499 or .333, respectively, keeping positive weights and squared radius ≥r. Apply a common final rescaling to attain r.
- Light: one pole and an isosceles ring of three other sites. The pole weight is w/(1+w), w=.02 below 1/3 and otherwise √(1−1/(3r)) rounded up on a millionth grid, plus .01. Ring squared radius R=r(1−w²); squared ring edges are 2R(1+c),2R(1+c),4R(1−c²) with c=min(.55,1/(2R)−1). Distances between the pole and ring are √(2r(1+w)). A common four-contact weight can never fall below 6r−2: the contact Gram gives αᵢ≤1−2r for each i, so the other three cannot sum to more than 3(1−2r).

At r≤1/3, a shape retaining a unit triangle **cannot** have all four sites essential (the triangle alone has squared radius 1/3). Thus the scaled rather than saturated variants are necessary there. These are representative examples, not justifications for interpolating arbitrary shapes between rows.

## Exact finite tests

L is an infeasible threshold (edges strictly longer than L) on the first 1,536 lattice points. The resulting lower bound applies also to the whole body. U and U8 are explicit colouring upper bounds for 1,536 and 8,500 points only. Bounds ≥1 in the U8 column are not impossibility results. The SAT solver can hit its conflict budget at intermediate thresholds; those outcomes never count as lower bounds. Minimum D and minimum weight are rounded for display.

| r | Shape | min D | min α | L | U | U8 |
|---:|:---|---:|---:|---:|---:|---:|
| .32 | regular | 0.8533 | 0.2500 | 0.937 | 0.962 | 0.988 |
| .32 | one | 0.1886 | 0.1786 | 0.942 | 0.960 | 0.992 |
| .32 | two | 0.5600 | 0.2500 | 0.937 | 0.960 | 0.980 |
| .32 | adjacent | 0.4810 | 0.0013 | 0.942 | 0.952 | 0.972 |
| .32 | star | 0.6403 | 0.0005 | 0.942 | 0.947 | 0.984 |
| .32 | light | 0.6528 | 0.0196 | 0.937 | 0.950 | 0.968 |
| .33 | regular | 0.8800 | 0.2500 | 0.957 | 0.972 | 1.000 |
| .33 | one | 0.1945 | 0.1786 | 0.957 | 0.972 | 1.004 |
| .33 | two | 0.6400 | 0.2500 | 0.957 | 0.967 | 0.984 |
| .33 | adjacent | 0.4960 | 0.0013 | 0.952 | 0.957 | 0.976 |
| .33 | star | 0.6603 | 0.0005 | 0.947 | 0.952 | 1.004 |
| .33 | light | 0.6732 | 0.0196 | 0.952 | 0.953 | 0.968 |
| .34 | regular | 0.9067 | 0.2500 | 0.967 | 0.977 | 1.008 |
| .34 | one | 0.2222 | 0.1800 | 0.972 | 0.980 | 1.000 |
| .34 | two | 0.7200 | 0.2500 | 0.967 | 0.977 | 0.996 |
| .34 | adjacent | 0.6542 | 0.1297 | 0.962 | 0.963 | 0.984 |
| .34 | star | 0.7752 | 0.1228 | 0.952 | 0.957 | 0.980 |
| .34 | light | 0.7820 | 0.1305 | 0.957 | 0.958 | 0.984 |
| .35 | regular | 0.9333 | 0.2500 | 0.947 | 0.952 | 0.972 |
| .35 | one | 0.5000 | 0.2000 | 0.972 | 0.977 | 0.992 |
| .35 | two | 0.8000 | 0.2500 | 0.971 | 0.976 | 0.984 |
| .35 | adjacent | 0.7735 | 0.1828 | 0.967 | 0.972 | 0.992 |
| .35 | star | 0.8528 | 0.1791 | 0.952 | 0.957 | 1.000 |
| .35 | light | 0.8598 | 0.1858 | 0.961 | 0.962 | 0.984 |
| .357 | regular | 0.9520 | 0.2500 | 0.937 | 0.942 | 0.976 |
| .357 | one | 0.6636 | 0.2140 | 0.972 | 0.973 | 0.996 |
| .357 | two | 0.8560 | 0.2500 | 0.947 | 0.948 | 0.968 |
| .357 | adjacent | 0.8436 | 0.2066 | 0.947 | 0.952 | 1.000 |
| .357 | star | 0.8978 | 0.2048 | 0.947 | 0.952 | 1.000 |
| .357 | light | 0.9050 | 0.2110 | 0.952 | 0.953 | 1.000 |

[generate.py](generate.py) pairs each radial direction with its mirror and clips the positive copy's height to 1/2. This only decreases norms and contact distances. The first 1,536 entries include up to 608 mirrored pairs from the enclosing sphere's intersections with one, two or three contact spheres. All entries are rounded inward to coordinates scaled by 10⁷. The archives in results/ are gzip-compressed JSON: family parameters, rounded site basis, integer points, large colouring and its threshold, small brackets, colouring and SAT log.

[family.py](family.py) uses the Gram and rational elimination, not approximate shape construction, for acceptance. In the first three site coordinates let W be the first three rounded horizontal vectors as rows at scale 10¹³. For Z = W⁻¹G₁:₃,₁:₃W⁻ᵀ the row-sum deviation from I is checked <10⁻⁹. Hence multiplying by √Z changes any of these horizontal rows by <10⁻⁹ and gives the exact Gram. The balanced fourth row discrepancy is checked <10⁻⁹ before this correction. Flooring site coordinates to 10⁻⁹ costs <2·10⁻⁹ more. The lattice tests allow a total 6·10⁻⁹ margin for site distances. The central norm uses exact integer squares. Site distances are evaluated after bounding components and scaled differences (<2·10⁹ per component; in fact <1.3·10⁹ by r≤.357 and approximate-site bounds); the four-square sum fits signed 64 bits. Other pair tests have coordinate differences below 2·10⁷.

[report.py](report.py) rechecks all upper assignments and each lower endpoint using two distinct SAT encodings: [compressed CaDiCaL](../borsukcell5/solve.py) and [direct Kissat](../borsukcell5/independent.py). From this directory use `uv run --no-project --with numpy --with scipy --with python-sat python -B report.py`, with Kissat on PATH. The upper bounds below one in every small column rule out a six-colour obstruction **on those sets**. They do not exclude an unsampled obstruction, nor decide the gap in [REST.md](../borsukfour4/REST.md).
