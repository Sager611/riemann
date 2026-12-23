// Exact marked factors, diameter 1. See REVIEW_REQUEST.md for the placement.
type Q = readonly [bigint, bigint];
const q = (n: number, d = 1): Q => [BigInt(n), BigInt(d)];
const lt = ([a, b]: Q, [c, d]: Q): boolean => a * d < c * b;
const sub = ([a, b]: Q, [c, d]: Q): Q => [a * d - c * b, b * d];
const mul = ([a, b]: Q, [c, d]: Q): Q => [a * c, b * d];
const sq = (a: Q): Q => mul(a, a);
function requireThat(ok: boolean, msg: string): void {
  if (!ok) throw new Error(msg);
}

const lift = {
  a: [25, 0], b: [7, 24], c: [7, -24], u: [20, 15], v: [20, -15],
} as const;
type Lift = keyof typeof lift;
type High = Lift | "t0" | "t1" | "t2";
type Row = "+" | "-";
const lifted = ["a", "b", "c", "u", "v"] as const;
const high = [...lifted, "t0", "t1", "t2"] as const;
const rows = ["+", "-"] as const;
const anchor: Record<Row, Lift> = { "+": "u", "-": "v" };
const isLift = (p: High): p is Lift => p in lift;
const dot = (p: Lift, r: Lift): number => {
  const [a, b] = lift[p], [c, d] = lift[r];
  return a * c + b * d;
};
const distance = (p: High, r: High): Q => isLift(p) && isLift(r)
  ? q(625 - dot(p, r), 1250)
  : isLift(p) || isLift(r) ? q(2, 3) : q(1);

const D = q(23, 25), eps = q(1, 4000), D2 = sq(D);
const one = q(1), r2 = q(1, 3), hi = q(733, 1000), lo = q(732, 1000);
const highMargin = sq(sub(D, mul(q(4), eps)));
const lowMargin = sq(sub(D, mul(q(2), eps)));
const distinct = sq(mul(q(2), eps));
requireThat(lt(sq(q(1732, 1000)), q(3)) && lt(q(3), sq(q(1733, 1000))), "sqrt3");
requireThat(lt(q(25, 81), r2) && lt(r2, q(1)), "0 < 1-R < h");
requireThat(lt(q(317, 1125), r2), "radius band");
requireThat(lt(q(8, 9), D), "low-low short");
requireThat(lt(q(25, 3), mul(q(10), sq(sub(D, mul(q(2), eps))))), "no K5");
for (const v of lifted) requireThat(dot(v, v) === 625, "on radius R");

const edges: Record<High, Set<High>> = {
  a: new Set(), b: new Set(), c: new Set(), u: new Set(), v: new Set(),
  t0: new Set(), t1: new Set(), t2: new Set(),
};
const shadows: Record<Row, Set<High>> = { "+": new Set(), "-": new Set() };
for (const [i, p] of high.entries()) {
  for (const r of high.slice(i + 1)) {
    const d = distance(p, r);
    requireThat(lt(distinct, d) && !lt(one, d), "high compatibility/separation");
    if (lt(d, D2)) requireThat(lt(d, highMargin), "whole high nonedge");
    else { edges[p].add(r); edges[r].add(p); }
  }
  for (const x of rows) {
    const delta = isLift(p) ? q(625 - dot(anchor[x], p), 1250) : q(2, 3);
    const min = sub(one, mul(hi, delta)), max = sub(one, mul(lo, delta));
    requireThat(!lt(one, max), "low compatibility");
    if (lt(max, lowMargin)) continue;
    requireThat(!lt(min, D2), "whole mixed classification");
    shadows[x].add(p);
  }
}
requireThat(rows.every(x => dot(anchor[x], anchor[x]) === 625), "unit supports");
requireThat([...edges.a].length === 0 && [...edges.u].length === 0 &&
  [...edges.v].length === 0 && [...edges.b].join() === "c" &&
  [...edges.c].join() === "b" &&
  edges.t0.size === 2 && edges.t1.size === 2 && edges.t2.size === 2, "components");
requireThat([...shadows["+"]].join() === "a,b,u" &&
  [...shadows["-"]].join() === "a,c,v", "row incidence");

function supports(comp: readonly High[], k: number, pins: Partial<Record<Row, number>>): boolean {
  const assigned = new Map<High, number>();
  const search = ([p, ...rest]: readonly High[]): boolean => {
    if (p === undefined) return true;
    for (let color = 0; color < k; color++) {
      if ([...edges[p]].some(r => assigned.get(r) === color) ||
          rows.some(x => pins[x] === color && shadows[x].has(p))) continue;
      assigned.set(p, color);
      if (search(rest)) return true;
      assigned.delete(p);
    }
    return false;
  };
  return search(comp);
}

const core: readonly (readonly High[])[] = [["a"], ["b", "c"], ["u"], ["v"]];
const components: readonly (readonly High[])[] = [...core, ["t0", "t1", "t2"]];
for (const [k, cc] of [[2, core], [8, components]] as const) {
  const ok = (pins: Partial<Record<Row, number>>): boolean => cc.every(c => supports(c, k, pins));
  requireThat(ok({}) && rows.every(x => ok({ [x]: 0 })), "high and singleton controls");
  const matrix = cc.map(c => [
    supports(c, k, { "+": 0, "-": 0 }),
    supports(c, k, { "+": 0, "-": 1 }),
  ]);
  let common = 0;
  for (let i = 0; i < k; i++) for (let j = 0; j < k; j++)
    if (ok({ "+": i, "-": j })) common++;
  requireThat(k === 2
    ? common === 0 && matrix[0]?.join() === "true,false" && matrix[1]?.join() === "false,true"
    : common === 64 && matrix.every(m => m.every(Boolean)), "exact shared-pin supports");
  console.log(`K=${k} (${k === 2 ? "cycle + leaves" : "all marks"}); E,D per component ${JSON.stringify(matrix)}; common pin assignments ${common}/${k*k}`);
}
console.log("8 highs, 2 actual lows; 2 exact unit witnesses; all pairs compatible; whole-factor margins for any eps <= 1/4000");
console.log("p_b,p_c adjacent, hit separately by the two lows: no actual row can dominate their union on that component");
