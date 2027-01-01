// Recheck every certificate with exact BigInt arithmetic, without running the solver.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";

const grid = 10000n;
const thresholds = [90n, 85n, 80n, 75n, 70n, 60n, 50n, 40n];
const best = new Map();
for (const path of process.argv.slice(2)) {
  const log = readFileSync(path, "utf8").trim().split("\n");
  assert.match(log.at(-1), /^memcap: peak \d+ MB, rc 0, /, path);
  const pattern = /^tile ([1-8]) depth (\d+) leaves (\d+) early (\d+) Z (\d+) L (\d+) M (\d+) bps (\d+) sign (-\d+)$/;
  const rows = log.filter(line => line.startsWith("tile "));
  assert(rows.length > 0, path);
  for (const row of rows) {
    const match = pattern.exec(row);
    assert(match, row);
    const [tile, depth, leaves, early, z, l, m, bps, sign] = match.slice(1).map(BigInt);
    assert.equal(early, 0n, row);
    assert.equal(leaves, 1n << depth, row);
    const d = z + l + m;
    const a = l + 2n * m;
    assert(d > 0n && d < (1n << 101n), row);
    assert.equal(grid * a - bps * d, sign, row);
    assert(grid * a >= (bps - 1n) * d, row);
    if (!best.has(tile) || best.get(tile).bps > bps) best.set(tile, { depth, bps, a, d, sign });
  }
}
assert.equal(best.size, 8);
console.log("tile depth strict-bps exact-grid-numerator passing-percent-targets");
for (let tile = 1n; tile <= 8n; ++tile) {
  const { depth, bps, a, d, sign } = best.get(tile);
  console.log(String(tile), String(depth), String(bps), String(sign),
    thresholds.filter(p => 100n * a - p * d < 0n).join(",") || "none");
}
for (const p of thresholds) {
  const n = [...best.values()].map(({ a, d }) => 100n * a - p * d)
    .reduce((a, b) => a > b ? a : b);
  console.log(`all at .${p}: ${n < 0n ? "negative" : "unresolved"}; max exact numerator ${n} / (100·2^94)`);
}
