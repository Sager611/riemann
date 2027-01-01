# Rotation-hull near ties

**Certified:** At ε=1/2000, τ=1/400 and D=100001/100000, all eight tiles pass. The signed Haar upper bound is −9613250825614733601/92233720368547758080 (<−.104227), with no external tie charge. Conditional on the lead's geometric transfer, this supports ξ=1/4000001: 1+ξ<D and 2ξ+ξ²<2ε².

**Certified enclosure:** `generate.py` outward-encloses R_scaled²∈[.3138,1/3]. Support rectangles use R,D,D/2; chord strips use R+ε,D+ε,D/2+ε and keep unit length. The width identity gives the complementary support lower envelope.

**Certified masks:** In `integral.cpp`, a pole regular throughout a tetrahedron contributes its apex only if the tiered chord test cannot exclude it. Otherwise its mask contains the apex and exactly those competitors whose gap lower bound is ≤τ's upper endpoint. This also covers regular chords on threshold-straddling leaves. Union labels before counting; integrate (count−1)w⁺ for count≥2, zero for count=1, and −w⁻ only when both masks are empty. The locally weighted tie contribution is included in the integer sum.

**Evidence:** `e0005-d18.log` passes tiles 2–8; tile 1 fails there (+2.07377218 before Haar scaling) and at depth 22 (+.186482786). `e0005-d24-t1.log` encloses tile 1 at −4587621989362253323560812544/2⁹⁴, still the worst tile. Source and strip hashes agree across both passing runs.

**Replay:** In this directory: `bash replay.sh 1/2000 1/400 18`, then `bash replay.sh 1/2000 1/400 24 1`. The wrapper needs a locally seeded offline NumPy cache and Python 3.12; the scripts themselves use only the standard library. Run `check.py` on both combined stdout/stderr logs for the exact result.

**Open:** The certificate assumes the lead's ring-cover and corrected-chord transfer. ε=.001 was not tested after the requested ε=.0005 passed.
