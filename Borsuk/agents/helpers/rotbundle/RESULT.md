**Certified:** the clean source-only export reproduced the strictly negative high (8/8) and low (32/32) integrals, conditional on their geometric reductions. Main: 93 s, 176 MB peak on macOS arm64/Clang 21.

- `replay.sh`: regenerates inputs, checks outward tables and exact witnesses, audits the high Gram leaves, and rejects deliberately coarse bounds.
- `SHA256SUMS`: 27 selected inputs; no generated grids, binaries or large receipts. Put `replay.sh`, `ratio.sh` and the manifest beside its listed source paths, then run `./replay.sh`.
- `smoke.sh SOURCE_ROOT`: builds a minimal export, invokes the wrapper directly with a clean environment, and removes the export. `SOURCE_ROOT` is the directory containing the manifest's paths.
- **Certified opt-ins:** `halo` ≤ −.0708866, `defect` ≤ −.0066233, `free` ≤ −.0814799 (rounded upward; exact bounds checked).
- **Unverified opt-in:** `ratio` compiles and starts both required runs, but depth 26 timed out twice (570 s shared cap, 490 s isolated cap). Its new BigInt threshold checker was not verified end to end.
- No geometric reduction or non-macOS toolchain was tested.
