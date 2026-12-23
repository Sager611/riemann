type Q = readonly [bigint, bigint];
type Point = readonly [Q, Q, Q, Q, Q];
const q = (n: number, d = 1): Q => [BigInt(n), BigInt(d)];
const n = ([a, b]: Q): Q => [-a, b];
const add = ([a, b]: Q, [c, d]: Q): Q => [a*d+b*c, b*d];
const sub = (a: Q, b: Q): Q => add(a,n(b));
const mul = ([a,b]: Q, [c,d]: Q): Q => [a*c,b*d];
const sq = (x: Q): Q => mul(x,x);
const cmp = ([a,b]: Q, [c,d]: Q): bigint => a*d-b*c;
const zero = q(0), one = q(1), r = q(1,3);
const h = q(4,9), t = q(919,1000), d = q(23,25), g = q(7,20);
const contacts: readonly Point[] = [
  [q(1),zero,zero,zero,zero],
  [q(-1,2),q(1,2),zero,zero,zero],
  [q(-1,2),q(-1,2),zero,zero,zero],
];
const axis = (a: Q, b: Q = zero, c: Q = zero): Point => [zero,zero,a,b,c];
const neg = ([a,b,c,d0,e]: Point): Point => [n(a),n(b),n(c),n(d0),n(e)];
const diagonal = (fourth: Q, fifth: Q = one): Point => [r,one,one,fourth,fifth];
const dist2 = (w: Point, x: Point, y: Point): Q =>
  w.reduce((s, wi, i) => add(s,mul(wi,sq(sub(x[i]!,y[i]!)))),zero);
const origin = axis(zero);

function check(condition: boolean, message: string): asserts condition {
  if (!condition) throw new Error(message);
}

const mode = Deno.args[0] ?? "";
check(["","strict","antipode","activation","frozen","widen"].includes(mode),"unknown mode");
const far = (w: Point, x: Point, y: Point): boolean => {
  if (mode === "antipode") return cmp(dist2(w,x,neg(y)),zero) === 0n;
  const gap = cmp(dist2(w,x,y),sq(d));
  return mode === "strict" ? gap > 0n : gap >= 0n;
};

function admissible(w: Point, input: readonly Point[]): void {
  const xs = [...contacts,...input];
  check(w.every(k=>cmp(k,zero)>0n),"positive diagonal");
  for (const x of xs) {
    check(cmp(dist2(w,x,origin),r)<=0n,"radius");
    for (const y of xs) check(cmp(dist2(w,x,y),one)<=0n,"pairwise compatibility");
  }
  for (const [i,x] of contacts.entries()) {
    check(cmp(dist2(w,x,origin),r)===0n,"contact");
    for (const y of contacts.slice(i+1))
      check(cmp(dist2(w,x,y),one)===0n,"unit contact edge");
  }
  for (const k of [0,1,2,3,4] as const) {
    check(cmp(contacts.reduce((s,p)=>add(s,p[k]),zero),zero)===0n,"centred balance");
  }
  check(cmp(mul(q(4),r),one)>0n,"no two-point representation");
}

// Test actual activity for both signs at the strict-cap boundary, plus unit activation
// strictly below the outer radius. The last metric coefficient is exact, not rounded.
const c = q(433,625);
const wd = diagonal(sub(one,sq(c)));
const a = axis(q(1,2));
const b = axis(n(mul(c,q(1,2))),q(1,2));
const opposite = mode === "activation" ? axis(q(-499,1000)) : neg(a);
admissible(wd,[a,opposite,b,neg(b)]);
check(cmp(dist2(wd,a,opposite),one)===0n && cmp(dist2(wd,b,neg(b)),one)===0n,
  "true interior-radius unit activation");
for (const s of [q(1),q(-1)]) {
  const x = axis(mul(s,a[2]));
  const y = axis(mul(s,b[2]),mul(s,b[3]));
  check(cmp(dist2(wd,x,y),sq(d))===0n,"exact cutoff");
  check(far(wd,x,y),"cutoff equality is forbidden, not antipodal");
  check(!far(wd,x,neg(y)),"opposite sign is allowed");
}
check([a,opposite,b,neg(b)].every(y=>cmp(dist2(wd,y,origin),r)<0n),"not outer sites");

// Eight mutually compatible high witnesses can block every label in a frozen
// assignment. Free high reassignment removes the rainbow on the same instance.
const w = diagonal(q(1,12),q(1,12)), low = axis(q(11,25));
const source = axis(q(-14,25));
const high = Array.from({length:8},(_,i)=>axis(q(-1,2),q(100-i*i,100+i*i),q(20*i,100+i*i)));
admissible(w,[low,source,...high]);
check(cmp(dist2(w,low,origin),sq(h))<0n,"low layer");
check(cmp(dist2(w,low,source),one)===0n,"low true unit activation");
check(high.every(y=>cmp(dist2(w,y,origin),r)===0n && cmp(dist2(w,low,y),q(1813,1875))===0n &&
  far(w,low,y)),"actual high deletions on outer sphere");
check([...high,source].every(y=>[...high,source].every(z=>!far(w,y,z))),"independent deletions");
const labels = Array.from({length:8},(_,i)=>i);
const pinned: readonly (readonly Point[])[] = labels.map((i)=>[
  high[i]!, ...(i===3 ? [source] : []), ...contacts.slice(i,i+1),
]);
const moved: readonly (readonly Point[])[] = mode === "frozen" ? pinned : labels.map(i=>[
  ...(i===3 ? [...high,source] : []), ...contacts.slice(i,i+1),
]);
const legalHigh = (C: readonly (readonly Point[])[]): boolean =>
  C.every(A=>A.every(y=>A.every(z=>!far(w,y,z))));
const rainbow = (C: readonly (readonly Point[])[]): boolean =>
  C.every(A=>A.some(y=>far(w,low,y)));
check(legalHigh(pinned) && legalHigh(moved),"legal high assignments");
check(rainbow(pinned),"pinned rainbow");
check(!rainbow(moved),"adaptive high assignment must extend");

// h=.45 gives a realizable forbidden triangle at the actual cap, not at diameter 1.
const aa = q(9,20), pp = q(347,1000);
const ww = diagonal(sub(r,sq(pp)));
const tri = [axis(aa),axis(n(pp),one),axis(n(pp),q(-1))] as const;
const triSource = axis(q(-11,20));
admissible(ww,[...tri,triSource]);
check(cmp(dist2(ww,tri[0],triSource),one)===0n,"wide h true unit activation");
check(tri.every((y,i)=>tri.slice(i+1).every(z=>far(ww,y,z))),"wide h triangle");
const hc = mode === "widen" ? aa : h;
check(cmp(add(add(sq(hc),r),mul(q(2),mul(hc,g))),sq(t))<0n,"h cap inequality");
check(cmp(mul(q(4),sub(r,sq(g))),sq(t))<0n,"independent neighbour cap");
check(cmp(sq(mul(q(2),h)),sq(t))<0n,"independent low layer");
console.log("Exact controls passed: activations, both signs, cutoff tie, adaptive reassignment, radius boundary.");
