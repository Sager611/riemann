// Exact rational control for two-gate Q12 cuts. Node >= 22.
type Q = readonly [bigint, bigint];
type Pair = readonly [Q, Q];
type Point = readonly [Q, Q, Q, Q, Q, Q, Q];
type Mark = { id: string; point: Point; lane: number; level: number };
type Gate = readonly [readonly string[], readonly string[]];
type Graph = Map<string, Set<string>>;

function check(ok: boolean, where: string): asserts ok {
  if (!ok) throw new Error(where);
}
function get<T>(a: readonly T[], i: number): T {
  const x = a[i];
  check(x !== undefined, `missing index ${i}`);
  return x;
}
function q(n: bigint | number, d: bigint | number = 1): Q {
  const a = BigInt(n), b = BigInt(d);
  check(b > 0n, "positive denominator");
  let x = a < 0n ? -a : a, y = b;
  while (y !== 0n) [x, y] = [y, x % y];
  return [a / x, b / x];
}
const add = ([a, b]: Q, [c, d]: Q): Q => q(a * d + b * c, b * d);
const neg = ([a, b]: Q): Q => [-a, b];
const sub = (a: Q, b: Q): Q => add(a, neg(b));
const mul = ([a, b]: Q, [c, d]: Q): Q => q(a * c, b * d);
const sq = (a: Q): Q => mul(a, a);
function div(a: Q, [c, d]: Q): Q {
  check(c > 0n, "positive divisor");
  return mul(a, [d, c]);
}
const cmp = ([a, b]: Q, [c, d]: Q): bigint => a * d - b * c;

const Z = q(0), I = q(1), R2 = q(1, 3), D = q(23, 25), D2 = sq(D);
const metric: Point = [R2, q(6, 25), q(126, 25), q(1, 100), q(1, 100), R2, I];
const dot = (a: Point, b: Point): Q =>
  a.reduce<Q>((acc, t, j) => add(acc, mul(mul(t, get(b, j)), get(metric, j))), Z);
const ds = (a: Point, b: Point): Q => sub(add(dot(a, a), dot(b, b)), mul(q(2), dot(a, b)));

function rotate([u, v]: Pair, [c, s]: Pair): Pair {
  return [sub(mul(c, u), mul(q(21), mul(s, v))), add(mul(s, u), mul(c, v))];
}
function rotor(t: Q, w: Q): Pair {
  const d = add(I, mul(w, sq(t)));
  return [div(sub(I, mul(w, sq(t))), d), div(mul(q(2), t), d)];
}
const turns: Pair[] = [[I, Z]];
for (let i = 0; i < 3; i++) turns.push(rotate(get(turns, i), [q(-17, 25), q(4, 25)]));

function site(lane: number, level: number, j: number, w: Pair): Mark {
  const a = rotate(get(turns, level), rotor(q(level === 0 ? -j : j, 20000), q(21)));
  const sign = q(level % 2 === 0 ? 1 : -1);
  return { id: `${lane}.${level}.${j}`, lane, level,
    point: [q(1, 2), a[0], a[1], mul(sign, w[0]), mul(sign, w[1]), Z, Z] };
}
const end = get(turns, 3);
const p: Point = [q(1, 2), mul(q(1, 2), add(I, end[0])), mul(q(1, 2), end[1]), Z, Z, Z, Z];
const b = dot(p, p), pa = sub(b, q(1, 12));
const lo = q(4, 5), hi = q(81, 100);
const eqRoot = (t: Q): Q => mul(b, mul(t, add(q(2), t)));
const low = (proj: Q, t: Q): Q => add(I, mul(mul(q(2), t), sub(proj, b)));
check(cmp(eqRoot(lo), q(2, 3)) < 0 && cmp(eqRoot(hi), q(2, 3)) > 0, "root bracket");
check(cmp(mul(b, sq(hi)), q(16, 81)) < 0, "low radius");
check(cmp(pa, Z) > 0 && cmp(pa, q(1, 4)) < 0, "angular mean norm");

// z equals (1/2, a*p_angular, sqrt(100*(1/4 - a^2*pa)), 0, 0, 0),
// a = (pa - (1-D^2)/(2*lambda))/pa. The bracket proves the exact tie
// and 1/2 < a < 3/5, giving high distance squares in (1/10, 4/5).
const loss = mul(q(1, 2), sub(I, D2));
check(cmp(sub(pa, div(loss, lo)), mul(q(1, 2), pa)) > 0, "z lower slope");
check(cmp(sub(pa, div(loss, hi)), mul(q(3, 5), pa)) < 0, "z upper slope");
check(cmp(sub(I, mul(q(2), loss)), D2) === 0n, "z mixed tie identity");

const triangle: Mark[] = ([[I, Z], [q(-1, 2), q(1, 2)], [q(-1, 2), q(-1, 2)]] as Pair[])
  .map(([u, v], j) => ({ id: `t${j}`, point: [Z, Z, Z, Z, Z, u, v], lane: -1, level: j }));
for (const k of [5, 6]) {
  check(cmp(triangle.reduce<Q>((s, t) => add(s, get(t.point, k)), Z), Z) === 0n, "balance");
}

function grow(G: Graph, a: string, c: string): void {
  for (const [v, w] of [[a, c], [c, a]] as const) {
    if (!G.has(v)) G.set(v, new Set<string>());
    G.get(v)?.add(w);
  }
}
const edge = (G: Graph, a: string, c: string): boolean => G.get(a)?.has(c) ?? false;
const complete = (G: Graph, [U, V]: Gate): boolean =>
  U.every(u => V.every(v => edge(G, u, v)));
function bypasses(G: Graph): string[][] {
  const N = G.get("x") ?? new Set<string>(), found: string[][] = [];
  function visit(path: string[], src: string, last: string): void {
    for (const v of G.get(last) ?? []) {
      if (v === "x" || path.includes(v) || path.slice(0, -1).some(u => edge(G, u, v))) continue;
      const next = [...path, v];
      if (!N.has(v)) visit(next, src, v);
      else if (src < v && path.length % 2 === 1) found.push(next);
    }
  }
  for (const s of N) visit([s], s, s);
  return found;
}
function crosses(path: string[], [U, V]: Gate): boolean {
  return path.slice(1).some((v, j) => {
    const u = get(path, j);
    return (U.includes(u) && V.includes(v)) || (U.includes(v) && V.includes(u));
  });
}
function proper(G: Graph, colour: Map<string, number>, skipX: boolean): boolean {
  for (const [u, adj] of G) {
    if (skipX && u === "x") continue;
    if (!colour.has(u)) return false;
    for (const v of adj) {
      if (!(skipX && v === "x") && colour.get(u) === colour.get(v)) return false;
    }
  }
  return true;
}

function replay(w: Pair[], eps: Q, enriched: boolean): void {
  const marked = [...triangle], paths: string[][] = [];
  const highBound = sq(sub(D, mul(q(4), eps))), lowBound = sq(sub(D, mul(q(2), eps)));
  const distinct = sq(mul(q(2), eps)), coarse = q(1, 4000);
  const baseHigh = sq(sub(D, mul(q(4), coarse))), baseLow = sq(sub(D, mul(q(2), coarse)));
  const baseDistinct = sq(mul(q(2), coarse));
  const core = (u: Mark): boolean => enriched && u.lane >= 0 && u.id.endsWith(".0");
  check(cmp(q(4, 5), highBound) < 0 && cmp(distinct, q(1, 10)) < 0, "z factor margins");
  for (const [i, v] of w.entries()) {
    const base: string[] = [];
    for (let k = 0; k < 4; k++) {
      const t = site(i, k, 0, v);
      base.push(t.id);
      marked.push(t);
      const extras = enriched && i === 0 ? k === 0 ? 3 : k === 3 ? 5 : 0 : 0;
      for (let j = 1; j <= extras; j++) marked.push(site(i, k, j, v));
    }
    paths.push(base);
  }
  const G: Graph = new Map(marked.map(t => [t.id, new Set<string>()]));
  let highTies = 0, unitWitnesses = 0;
  for (const [i, u] of marked.entries()) {
    check(cmp(dot(u.point, u.point), R2) === 0n, `radius ${u.id}`);
    const proj = dot(p, u.point);
    check(cmp(proj, b) <= 0, `low compatibility ${u.id}`);
    if (u.lane >= 0) check(cmp(sub(proj, q(1, 12)), q(-1, 6)) > 0, "z angular margin");
    if (cmp(proj, b) === 0n) unitWitnesses++;
    if (u.lane >= 0 && (u.level === 0 || u.level === 3)) {
      check(cmp(low(proj, hi), D2) >= 0, `low edge ${u.id}`);
      grow(G, "x", u.id);
    } else {
      check(cmp(low(proj, lo), lowBound) < 0, `low nonedge ${u.id}`);
      if (core(u)) check(cmp(low(proj, lo), baseLow) < 0, "base low margin");
    }
    for (const v of marked.slice(i + 1)) {
      const d = ds(u.point, v.point);
      const conflict = u.lane === v.lane && (u.lane < 0 || Math.abs(u.level - v.level) === 1);
      const pair = `${u.id},${v.id}`;
      check(cmp(d, distinct) > 0 && cmp(d, I) <= 0, `admissible ${pair}`);
      if (core(u) && core(v)) check(cmp(d, baseDistinct) > 0 &&
        (conflict || cmp(d, baseHigh) < 0), "base pair at maximum net radius");
      if (u.lane < 0 && v.lane < 0) check(cmp(d, I) === 0n, `contact unit ${pair}`);
      if (conflict) {
        check(cmp(d, D2) >= 0, `high edge ${pair}`);
        if (cmp(d, D2) === 0n) highTies++;
        grow(G, u.id, v.id);
      } else check(cmp(d, highBound) < 0, `high nonedge ${pair}`);
    }
  }
  grow(G, "x", "z"); // z has no other marked conflicts, by the dot bounds.
  check(highTies === 3 * w.length && unitWitnesses === 2 * w.length, "ties and witnesses");

  const all = bypasses(G);
  const targetPairs = enriched ? 30 : w.length;
  check(all.length === targetPairs && new Set(all.map(p => `${p[0]}/${p.at(-1)}`)).size ===
    targetPairs, "exact bypass count and distinct endpoints");
  check(paths.every(p => all.some(t => p.join() === t.join() || p.join() === [...t].reverse().join())),
    "selected paths");
  check(new Set(paths.flat()).size === 4 * w.length, "disjoint paths");
  for (const [j, p] of paths.entries()) for (const r of paths.slice(0, j)) {
    check(p.every(u => r.every(v => !edge(G, u, v))), "gates cannot cross two lanes");
  }
  const gate = (p: string[]): Gate => [[get(p, 1)], [get(p, 2)]];
  const gates = paths.map(gate);
  check(gates.every(g => complete(G, g)) && all.every(p => gates.some(g => crosses(p, g))),
    "one complete gate per lane covers every marked bypass");
  const sample = paths.slice(-2);
  const deletion = new Set(paths.slice(0, -2).map(p => get(p, 1)));
  const positive = sample.map(gate);
  check(positive.every(g => complete(G, g)) &&
    all.filter(p => p.every(v => !deletion.has(v))).every(p => positive.some(g => crosses(p, g))),
    "two-gate positive control at deletion threshold");
  check(!complete(G, [sample.map(p => get(p, 1)), sample.map(p => get(p, 2))]),
    "negative control: diagonal cross pairs are not a complete join");

  const pairs: Array<readonly [number, number]> = [];
  for (let a = 0; a < 8; a++) for (let c = a + 1; c < 8; c++) pairs.push([a, c]);
  const frozen = new Map<string, number>([["z", 0]]);
  const repair = new Map<string, number>([["z", 0], ["x", 2]]);
  for (const u of marked) {
    const [a, c] = enriched ? [u.lane, u.lane + 1] : get(pairs, Math.max(u.lane, 0));
    frozen.set(u.id, u.lane < 0 ? u.level : u.level % 2 === 0 ? a : c);
    repair.set(u.id, u.lane < 0 ? u.level : u.level % 2);
  }
  const touched = new Set([...G.get("x") ?? []].map(v => frozen.get(v)));
  check(proper(G, frozen, true) && touched.size === 8, "one legal high rainbow");
  if (!enriched) for (const [j, p] of paths.entries()) {
    const [a, c] = get(pairs, j);
    check(p.every((v, k) => frozen.get(v) === (k % 2 === 0 ? a : c)), "same-colouring pair witness");
  }
  check(proper(G, repair, false), "simultaneous three-colour repair; two impossible by triangle");
  for (let m = 0; m <= 2; m++) {
    check(w.length - m + 2 ** m >= 8, "no sub-eight gate certificate");
  }
  console.log(`lanes=${w.length}; marks=${G.size}; unit witnesses=${unitWitnesses}; ` +
    `high cutoff ties=${highTies}; mixed cutoff ties=1; eps<=1/${eps[1]}`);
  console.log(`bypass endpoint pairs=${targetPairs}; disjoint=${w.length}; hit number=${w.length}; ` +
    `complete gates + deletions >= ${w.length}; two-gate positive at deletions=${deletion.size}`);
  if (enriched) console.log("base bypasses and the gate lower bound persist for every eps<=1/4000");
  console.log(`frozen rainbow=8; same-colouring pair witnesses=${enriched ? 7 : pairs.length}; ` +
    "joint marked chromatic number=3; incomplete gate rejected");
}

const main = (): void => {
  replay([[I, Z], [q(3, 5), q(4, 5)], [Z, I], [q(-3, 5), q(4, 5)], [neg(I), Z],
    [Z, neg(I)], [q(3, 5), q(-4, 5)]], q(1, 10000), true);
  replay(Array.from({ length: 28 }, (_, i) => rotor(q(i - 14, 14), I)), q(1, 10000000), false);
};
main();
