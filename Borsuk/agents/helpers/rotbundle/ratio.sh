# Sourced by replay.sh. Evaluate the 0.8459 threshold on exact leaf totals.
ratio() {
  build -O3 rotratio/ratio.cpp -o ratio
  ./ratio 19 2 8 > ratio19.out
  ./ratio 26 1 1 16 > ratio26.out
  node - ratio19.out ratio26.out <<'JS'
const {readFileSync} = require("node:fs");
const assert = require("node:assert/strict");
const seen = new Set();
for (const [file, depth, lo, hi] of [[process.argv[2], 19n, 2n, 8n], [process.argv[3], 26n, 1n, 1n]]) {
  for (const row of readFileSync(file, "utf8").split("\n").filter(x => x.startsWith("tile "))) {
    const m = /^tile ([1-8]) depth (\d+) leaves (\d+) early (\d+) Z (\d+) L (\d+) M (\d+) bps (\d+) sign (-\d+)$/.exec(row);
    assert(m, row);
    const [tile, d, leaves, early, z, l, m2, bps, sign] = m.slice(1).map(BigInt);
    assert(lo <= tile && tile <= hi && !seen.has(tile) && d === depth && leaves === (1n << d) && early === 0n, row);
    const total = z + l + m2, loss = 10000n * (l + 2n*m2);
    assert(0n < total && total < (1n << 101n) && loss - bps*total === sign && -total <= sign && sign < 0n, row);
    const bound = loss - 8459n*total;
    assert(bound < 0n, row);
    console.log(`tile ${tile}: ${bound} / (10000 * 2^94)`);
    seen.add(tile);
  }
}
assert.equal(seen.size, 8);
console.log("Certified: all eight ratio bounds below 0.8459.");
JS
}
