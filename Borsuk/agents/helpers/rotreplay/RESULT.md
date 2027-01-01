**Certified:** Independent, unsplit replay passed for `39 -4690000000`: full sorted-chamber cover and exact Haar lower mean `177048478/40000000000 = 0.00442621195 > 0`.

- **Certified coverage:** `replay.log` records 55,371 nodes, 27,686 passing leaves, 37,125 geometry checks (the checker's `geom` counter), maximum depth 22, and exit 0. The root is the full normalized sorted simplex `0=x₀≤x₁≤x₂≤x₃≤x₄=1`; subtracting the mean and normalizing recovers the sorted axes. The checker requires exact leaf volume `2^39/2^39`.
- **Certified mean:** `verify.mjs` computes the Haar moments `(1,0,2/5,0,3/40)` by parity and projected-Gaussian pairings, then applies the source coefficients and CLI constant. The checker’s rounded-down fixed-point value is `38933372037/8796093022208 > 0` (`verify.log`).
- **Certified identity:** Byte-identical source before and after replay; original and local `cover.cpp` SHA-256 `9d33f87dc038c5bf890d71e860d167b5f158a9ab71879e6e6873bd7bd30123b5`. Binary and replay log hashes are in `SHA256SUMS`.
- **Run:** `clang++ -O3 -std=c++20 cover.cpp -o cover` (Apple clang 21, arm64); `./cover 39 -4690000000` via memcap. One thread, no sanitizers, 420 s, 1 MB sampled peak RSS. `node verify.mjs` checks the saved evidence.

Scope: this cubic and these arguments only; independent replay and mean check, not a new audit of the full checker.
