# E5 fixed-frame pilot — blocked before execution

The 35-minute window did not yield a pre-run sample below the 80% non-cache RAM cap (last 82.49%; CPU 43.28%). No fits, length estimates, gap estimates, certificates, or adjacent-phase results were obtained in any cell.

- [pilot.py](pilot.py), untested: 24 starts per cell for 5 and 6 equally spaced phases, no reflections, at squared radius 1/3 equilateral and .322 extreme. It fits phase-specific lists against one global diameter constraint, tests the ball and contacts, and polishes close fits for attained minimum length.
- [check.py](check.py), untested: integer witness replay checks ball, contacts, global diameter, designated lengths, and feasibility of newly computed offsets via cycle tests. It encloses the 60° and 72° trig values rationally and checks each fixed labelled list at the two neighboring samples.
- Once the resource gate clears, run the pilot with the project’s single-threaded memory wrapper, then run the checker on the emitted TSVs. A search miss would give no exclusion or upper bound.
