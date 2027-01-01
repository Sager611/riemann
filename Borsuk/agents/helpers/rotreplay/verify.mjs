import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";

/** @param {string} path */
const read = (path) => readFileSync(new URL(path, import.meta.url));
/** @param {Buffer} data */
const sha = (data) => createHash("sha256").update(data).digest("hex");
const source = read("cover.cpp");
const sourceSha = "9d33f87dc038c5bf890d71e860d167b5f158a9ab71879e6e6873bd7bd30123b5";
assert.equal(sha(source), sourceSha);
assert.equal(sha(read("../rotcubic/cover.cpp")), sourceSha);
assert.equal(read("replay.exit").toString().trim(), "0");

const log = read("replay.log");
const records = log.toString().trim().split("\n");
const exit = records.at(-1)?.match(/^memcap: peak (\d+) MB, rc 0, (\d+) s$/);
assert.ok(exit);
const [, rss, secs] = exit;
assert.ok(Number(rss) <= 290 && Number(secs) <= 2700);
const args = [39, -4690000000n];
assert.equal(records.at(-2), "covered 1 nodes 55371 leaves 27686 geom 37125 depth 22 mean_lower 0.00442621");
assert.equal(55371, 2 * 27686 - 1);

const block = source.toString().match(/static std::array<I,5> coef\{([^}]+)\};/)?.[1];
assert.ok(block);
const den = 1000000000n;
const coeffs = [...block.matchAll(/rat\((-?\d+)LL,1000000000\)/g)].map(([, n]) => BigInt(n));
assert.equal(coeffs.length, 5);
coeffs[0] = args[1];

// Haar on the sphere of the 4D sum-zero subspace; projector 5P has diagonal 4, off-diagonal -1.
const p4 = 5n * 3n * 4n ** 2n; // denominator 5^2 * 4 * 6
const p33 = 5n * 15n * 4n ** 3n + 20n * (9n * 4n ** 2n * (-1n) + 6n * (-1n) ** 3n);
assert.equal(p4 * 5n, 2n * (5n ** 2n * 4n * 6n));
assert.equal(p33 * 40n, 3n * (5n ** 3n * 4n * 6n * 8n));
const mean = 40n * coeffs[0] + 16n * coeffs[2] + 3n * coeffs[4];
assert.equal(mean, 177048478n);

const q = 1n << 43n;
/** @param {bigint} a @param {bigint} b */
const floor = (a, b) => a / b - (a < 0n && a % b !== 0n ? 1n : 0n);
/** @param {bigint} n @param {bigint} d */
const low = (n, d) => floor(n * q, d);
const meanLower = low(coeffs[0], den)
  + floor(low(coeffs[2], den) * low(2n, 5n), q)
  + floor(low(coeffs[4], den) * low(3n, 40n), q);
assert.equal(meanLower, 38933372037n);
assert.ok(0n < meanLower && meanLower * (40n * den) <= mean * q);
console.log(`source_sha256 ${sourceSha}\nlog_sha256 ${sha(log)}\nargs ${args.join(" ")}\nmean ${mean}/${40n * den}\nfixed_point_lower ${meanLower}/${q}`);
