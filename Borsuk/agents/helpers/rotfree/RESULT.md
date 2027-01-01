# Signed enclosure with approximate rotation

**Certified:** At ε=1/10000, τ=1/2000, all eight tiles pass at fixed depth 19. Including the tie charge, the exact upper bound is −23484995121428931131/288230376151711744000 (about −.081479944741). Worst tile 1 has numerator −6931581474806958538247634944 over 2^94 before Haar scaling.

**Evidence:** `bash Borsuk/agents/helpers/rotfree/replay.sh 1/10000 1/2000 19`. `replay.log` records SHA-256 inputs, eight leaf counts, integer numerators, leaf hashes and the exact check. Peak sampled RSS was 155 MB. Depth 18 was inconclusive (+.018262034125; `depth18.log`).

**Certified bounds:** `generate.py` outward-scales the eight normalized tiles on [.3138,1/3]. Support uses ring radius D and cap D/2; chords use D+ε and D/2+ε. Both use containing radius R+ε. Chord length and true support width remain one. `integral.cpp` is unchanged from the predecessor; `check.py` uses exact rationals for the .45 factor and 152τ.

**Scope:** Conditional on the lead's geometric reduction, including the contact-angle tiles and pole identification. If s+t=k≥0, clamping as specified decreases both transverse norms and preserves k, so the distance bounds to the rotational rings can only improve. Removing the extra ε or splitting tile 1 was unnecessary. No fallback needed.
