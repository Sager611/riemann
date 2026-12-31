# Completing the two counterexamples

**No threshold crossing.** Both configurations are easy to colour freely. Before completion all six rings together admit ratio √3/2, by the explicit partition in [PROOF.md](PROOF.md). On eight 16,384-site samples of completions, every unrestricted upper is below .885. The largest attained ratio is on the first pentagon fill, not the decagon or the denser adversarial cores.

|Core|Exact sites|Lower on each fill|Free 191|Free 747|Support 191|Support 747|
|---|---:|---:|---:|---:|---:|---:|
|Pentagon|57|.72075983 / .72877036|.88404201|.88329572|.93734914|.93779650|
|Decagon|77|.80|.88351309|.88178689|.93613078|.93761409|
|Pentagon, dense|451|.78|.88274917|.88377127|.93662677|.93752544|
|Decagon, dense|467|.80|.88180980|.88269149|.93534542|.93520293|

These bounds are **on the samples**, not bounds above for an entire completion. A failed search or even a free upper above .9485 would not disprove transfer. That would require a lower obstruction. Each certified finite lower also holds for every body containing that sample. The support rule D is fitted for .938, not minimised. It compresses the free labels into at most 53 affine halfspaces tested in four ordered groups.

## Construction and checks

[corpus.tsv](corpus.tsv) is the growing regression list: name, high-ring polygon order and dense increment (0 means no extra sites). [core.py](core.py) generates the three lists in [PROOF.md](PROOF.md) including contacts, removing duplicates in order. Adversarial fills first add **every** row on a 5° mesh, so an angle repair cannot rely on isolated pentagon sites. Then use successive random radial saturation with seeds 191 and 747. Every prefix is compatible after rounding and lies in the unit ball with the exact seeds included. It therefore has a genuine diameter-√3 completion by the ball construction in PROOF. The saturation is relative to the sampled rays. It is not a continuous net certificate.

Use the [previous integer replay](../borsukcomplete4/PROOF.md#certificate-replay), with the following replacement for seed rounding. [verify.py](verify.py) checks all exact seed coordinates against the integer surrogates at scale 10⁸. Machin's identity for π, with 20 and 6 alternating terms, has error <10⁻²⁵ by first omitted terms. The lower integer square-root approximation of √3 is within 10⁻²⁵. The cosine and sine polynomials through degree 35 err by at most 3.142³⁶/36!<10⁻²² on the reduced interval. The .9 grid-unit acceptance test thus gives <1 per coordinate, and the previous 20·10⁸ squared-distance allowance is valid. [results.tsv](results.tsv) reports core length, six-clique lower, four prefix upper bounds, facet count and support upper (ratios in units of 10⁻⁸). The replays do not trust a heuristic success code.

[lower.tsv](lower.tsv) supplies six post-core indices per sample; all fifteen squared distances are checked. [bound.py](bound.py) uses a stronger lower on the first at most 96 exact seed sites, only including edges whose squared length times 10⁸ exceeds 3t²+1 before the negligible trigonometric errors. For every reported obstruction it branches exhaustively on the most saturated remaining vertex, skipping only permutable empty colours. A timeout does not count as a lower. The last tested grid t is not necessarily optimal.

Replay from this directory, standard Python and a C++17 compiler:

    mkdir -p work
    for f in audit replayfit; do c++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror ../borsukcomplete4/$f.cpp -o work/$f; done
    python3 -O check.py
    python3 -O verify.py
    python3 -O bound.py
    python3 -O inspect_labels.py

To regenerate the numerical searches in a separate clean copy, run `bash run.sh` with NumPy installed. [sample.py](sample.py) binds the local core generator to the previously published multilevel and support code. Only the archived labels are certified.

## What moved?

[departures.txt](departures.txt) gives the nearest-contact by final-colour table, seed words ordered by increasing bearing for each row and span of each extra colour over all nonzero transverse projections. Colour names 0,1,2 are fixed by the three contacts. Final colours 3 and 4 are interchangeable.

- On pentagonDense-191, **H₀ and H₁ have the same angular word**, despite different nearest contacts: three blocks assigned to 1,3,4 (27,26,23 sites). On both dense decagon trials the same three-colour pattern persists.
- L₁ usually defects to contact 2: 40/76 on pentagonDense-191, 43/80 on decagonDense-191. L₀ usually stays with 0, as does A. The relevant decision is not merely whether to send a point to a free arc; the default contact itself moves.
- The narrower extra colour spans about 127°–134°; the other wraps through about 279°–342°. A single short free arc cannot describe the latter. One contact sector also reaches deep into the transverse plane.

This suggests competing affine scores, with all five normals responding to **both** planes, not contact-only scores with a reserved pair of angular sectors.
