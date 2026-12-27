# First round — angular witnesses (27 Dec 2026)

Lengths scaled by √3. ρ = 3r, R = √ρ, s = √.75, h = √(ρ−.75). Three regular contacts in W (positive horizontal contact). Dimensions are free real parameters **per fixed triangle**, not a count of the displayed examples. They exclude rotation of the transverse plane. Entries are numerical T (distance / √3), from colouring 6,000 boundary points of the ball intersected with unit-distance balls about all specified sites. Not bounds. One seed, .005 steps. Larger constraints may look worse because both sampling and search change.

|Rule or cut|Parameters|.322|.33|1/3|
|---|---:|---:|---:|---:|
|Transverse chord, axial bias R−s|4 before balancing|.975|.985|.985|
|Balanced transverse, m=0|3|.980|.985|.990|
|Balanced, m=(h/2,0,0,0)|3|.980|.985|.990|
|Both ends on sphere, m=(h,0,0,0)|2|.970|.980|.980|
|Same, m=(−h,0,0,0)|2|.975|.985|.985|
|Same, m=(0,0,0,h)|2|.970|.970|.955|
|Balanced m=0 + complementary chord|≤7|.980|.990|.990|
|Balanced m=(−h,0,0,0) + complementary chord|≤7|.975|.985|.985|
|Two transverse centred chords at right angles|0 (special only)|.975|.985|.985|

First pair m ± s e₃. Axial bias means m=(R−s)e₃. Complementary sample (−h,±s,0,0); this second balanced pair has at most four additional variables (bearing and three midpoint coordinates). Worst sampled T=.990, including m=0 at 1/3. The second partitions are sample colourings, **not** predictions for the four quadrants of Lemma A. The actual worst-case T of that one-exception plus quadrant rule on completed bodies is exactly 1 at all three radii (§4). The two-exception high rule likewise has T=1 on §9's example (the same construction works at equality). The all-rotation sector test itself fails even below 1/3 by completion. A phase jump is not forced.