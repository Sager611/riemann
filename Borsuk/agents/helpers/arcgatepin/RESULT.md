# Pinned gate pilot

**Numerical:** Strict witnesses block all prescribed starts for m=1,2,3,4 in all three triangles. No strict witness for m=6,8 in 144 restarts total (8 per cell). This neither proves G nor blocks every start.

- **Numerical — witnesses:** [TABLE.md](TABLE.md) gives the least weak mixed losses and actual geometry. In the 12 strict rows, the shortest designated edge is ≥.99996999, every site-related distance is ≤.99999801, and ownership and angular slacks are positive. The anchor has h_u=g=min h among all sites, θ_u=0, θ_v∈[0,π], and shares its unique owner with v. The prescribed contacts have maximum mutual distance 1 by construction.
- **Numerical — remaining losses** for m=6,8: at .322, 5.30117e−7 / 2.55641e−4; at .3277, 7.63403e−5 / 2.14114e−4; at 1/3, 1.02674e−4 / 2.80001e−4. The closest miss (.322, m=6) has |uv|=.999600893, minimum chain edge .999724251 and maximum site-related distance 1.000137191; it also violates ball, owner and seam constraints. These are local shortfalls, not bounds on feasible edge lengths.
- **Scope:** Only the two prescribed extreme triangles and the equilateral triangle, one orientation, apex/one base anchor owners, and offsets 15°+360°i/m. At the shared slab boundary .3277, the pilot used the stricter .300 floor. The weak fit permits ties, closed seams and simultaneous residuals; reported strict witnesses replay with unique marked owners, interior phase endpoints and strict angular order. No adaptive-offset search.

[Witnesses and best iterates](witnesses.json) · [Code](pilot.py). Replay with `uv run --no-project --with numpy --with scipy python Borsuk/agents/helpers/arcgatepin/pilot.py --check`. Replay is floating-point, not an interval certificate.
