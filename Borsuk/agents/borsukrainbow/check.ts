type Q = readonly [bigint, bigint];
type Pt = readonly [Q, Q, Q, Q, Q, Q, Q];

const q = (n: number, d = 1): Q => [BigInt(n), BigInt(d)];
const z = q(0), one = q(1), two = q(2), r = q(1, 3), h = q(4, 9), D = q(23, 25);
const neg = ([a, b]: Q): Q => [-a, b];
const add = ([a, b]: Q, [c, d]: Q): Q => [a*d+b*c, b*d];
const sub = (a: Q, b: Q): Q => add(a, neg(b));
const mul = ([a, b]: Q, [c, d]: Q): Q => [a*c, b*d];
const div = ([a, b]: Q, [c, d]: Q): Q => c < 0n ? [-a*d, -b*c] : [a*d, b*c];
const sq = (a: Q): Q => mul(a, a);
const cmp = (a: Q, b: Q): bigint => sub(a, b)[0];
const lt = (a: Q, b: Q): boolean => cmp(a, b) < 0n;
const le = (a: Q, b: Q): boolean => cmp(a, b) <= 0n;
const eq = (a: Q, b: Q): boolean => cmp(a, b) === 0n;
const ids = [0, 1, 2, 3, 4, 5, 6] as const;
const origin: Pt = [z,z,z,z,z,z,z];
const trans = (a: Q, b = z, c = z, d = z, e = z): Pt => [z,z,a,b,c,d,e];
const dot = (m: Pt, a: Pt, b: Pt): Q =>
  ids.reduce((s, i) => add(s, mul(m[i], mul(a[i], b[i]))), z);
const minus = (a: Pt, b: Pt): Pt =>
  [sub(a[0],b[0]),sub(a[1],b[1]),sub(a[2],b[2]),sub(a[3],b[3]),sub(a[4],b[4]),sub(a[5],b[5]),sub(a[6],b[6])];
const d2 = (m: Pt, a: Pt, b: Pt): Q => dot(m, minus(a,b), minus(a,b));
const n2 = (m: Pt, a: Pt): Q => d2(m, a, origin);

function check(c: boolean, label: string): asserts c {
  if (!c) throw new Error(label);
}

function admissible(m: Pt, points: readonly Pt[], contacts: readonly Pt[]): void {
  check(m.every((v) => lt(z,v)), "positive metric");
  const all = [...points,...contacts];
  for (const p of all) {
    check(le(n2(m,p),r), "radius");
    for (const t of all) check(le(d2(m,p,t),one), "all source-pair compatibility");
  }
  for (const [i,p] of contacts.entries()) {
    check(eq(n2(m,p),r), "outer contact");
    for (const t of contacts.slice(i+1)) check(eq(d2(m,p,t),one), "unit contact edge");
  }
  check(contacts.length === 3 && ids.every((i) => eq(contacts.reduce((s,p) => add(s,p[i]),z),z)),
    "three balanced contacts");
  check(lt(one,mul(q(4),r)), "not a two-contact row");
}

const mode = Deno.args[0] ?? "";
check(["","weak","naked-pack","drop-active","centres-only","lift-vertices","drop-polar-buffer","merge-apices"]
  .includes(mode), "unknown mode");
const far = (v: Q): boolean => mode === "weak" ? lt(sq(D),v) : le(sq(D),v);

const contacts: Pt[] = [
  [one,z,z,z,z,z,z],
  [q(-1,2),q(1,2),z,z,z,z,z],
  [q(-1,2),q(-1,2),z,z,z,z,z],
];
const a = q(11,25), b = q(14,25), k = q(-599,1650), mu = sub(r,sq(k)), t = q(1,100);
const x = trans(a), y = trans(neg(b)), w = trans(k,one);
const v = Array.from({length:7}, (_,i) => trans(q(-1,2),z,q(100-i*i,100+i*i),q(20*i,100+i*i)));
const highs = [...v,w];

for (const n of [100, 10000, 1000000]) {
  const s = q(1,n), u = mul(mu,sq(s)), C = div(sub(one,u),add(one,u)), V = div(mul(two,s),add(one,u));
  const kap = sub(mul(two,t),add(sq(t),mul(mu,sq(mul(s,t)))));
  const m: Pt = [r,one,one,mu,q(1,12),q(1,12),kap];
  const xp = trans(sub(C,b),V), yp = trans(sub(t,b),mul(s,t),z,z,one);
  admissible(m,[x,xp,y,yp,...highs],contacts);
  const lows = [x,xp], sources = mode === "drop-active" ? [y] : [y,yp];
  const active = lows.flatMap((p) => sources.filter((p0) => eq(d2(m,p,p0),one)));
  check(active.length === 4, "all four unit activations");
  check(lows.every((p) => lt(n2(m,p),sq(h))) &&
    sources.every((p) => lt(sq(sub(one,h)),n2(m,p)) && lt(n2(m,p),r)), "sharp layers");
  check(highs.every((p) => eq(n2(m,p),r)), "outer sites persist");
  const delta2 = sq(mul(two,s));
  check(lt(d2(m,x,xp),delta2), "maximum packing of two demands has size one");
  check(eq(d2(m,y,yp),mul(two,t)) && lt(delta2,d2(m,y,yp)),
    "maximum packing of four live unit pairs can keep both sources at only the sampled low");
  check(eq(d2(m,x,w),sq(D)), "literal cutoff equality");
  check(v.every((p) => eq(d2(m,x,p),q(1813,1875)) && far(d2(m,xp,p))), "seven persistent deletions");
  const rainbow = (p: Pt): boolean => highs.every((p0) => far(d2(m,p,p0)));
  check(!rainbow(xp), "packed demand passes true cutoff");
  check(rainbow(mode === "naked-pack" ? xp : x), "unpacked demand loses the eighth tag");

  // Tags 0..7 on highs; sources tag 0, contacts tags 0..2.
  const tagged = [...highs,y,yp,...contacts].map((p,i) => [p,i<8 ? i : i<10 ? 0 : i-10] as const);
  check(tagged.every(([p,i]) => tagged.every(([q0,j]) => i!==j || !far(d2(m,p,q0)))), "legal high tags");
  check(tagged.filter(([,i]) => i===7).every(([p]) => !far(d2(m,xp,p))), "eighth tag safe at packed demand");
  const repaired = [...highs,y,yp];
  check(repaired.every((p) => repaired.every((p0) => lt(d2(m,p,p0),sq(D)))) &&
    contacts.every((p) => repaired.every((p0) => lt(d2(m,p,p0),sq(D)))), "joint retag repairs exact subsystem");

  // Drop the true outer support sites from a finite polar: a new candidate need not be in H.
  const outerCandidate = trans(add(a,q(1,1000)));
  const finiteContains = lt(n2(m,outerCandidate),sq(h)) &&
    [...highs,...contacts].every((p) => le(d2(m,outerCandidate,p),one));
  check(finiteContains, "finite polar outer candidate");
  const realContains = mode === "drop-polar-buffer" ? finiteContains : le(d2(m,outerCandidate,y),one);
  check(!realContains, "finite polar need not equal actual clipped polar");

  const ms: Pt = [r,one,one,mu,q(1,12),q(1,12),sub(mul(mul(two,C),t),sq(t))];
  const xm = trans(sub(C,b),neg(V)), wm = trans(k,q(-1)), ys = trans(sub(t,b),z,z,z,one);
  admissible(ms,[xp,xm,w,wm,y,ys,...v],contacts);
  check(lt(d2(ms,xp,xm),sq(mul(q(4),s))) && lt(n2(ms,xm),sq(h)), "symmetric subsystem packing");
  for (const [probe,other,pivot] of [[xp,xm,w],[xm,xp,wm]] as const) {
    check([probe,other].every((p0) => eq(d2(ms,p0,y),one) && eq(d2(ms,p0,ys),one)), "two live sources");
    check(lt(d2(ms,probe,pivot),sq(D)) && lt(sq(D),d2(ms,other,pivot)) &&
      v.every((p0) => far(d2(ms,probe,p0)) && far(d2(ms,other,p0))),
    "either maximum packing can miss a different legal rainbow");
  }
  const joined = [...v,w,wm,y,ys];
  check(joined.every((p0) => joined.every((p1) => !far(d2(ms,p0,p1)))) &&
    contacts.every((p0) => joined.every((p1) => !far(d2(ms,p0,p1)))), "symmetric tags remain legal");
}

// Two high centres pass the naked test, but a whole product reaches a true tie.
const c = q(433,625), r4 = sub(one,sq(c));
const hm: Pt = [r,one,one,r4,one,one,one];
const hs = q(1,1000), hu = mul(r4,sq(hs)), hc = div(sub(one,hu),add(one,hu)), hv = div(mul(two,hs),add(one,hu));
const p = trans(q(1,2)), pp = trans(mul(hc,q(1,2)),mul(hv,q(1,2))), g = trans(mul(neg(c),q(1,2)),q(1,2));
const opp = (p0: Pt): Pt => minus(origin,p0);
admissible(hm,[p,pp,g,opp(p),opp(pp),opp(g)],contacts);
check([p,pp,g].every((p0) => eq(d2(hm,p0,opp(p0)),one)), "all high centres have actual unit activations");
check(lt(d2(hm,pp,p),sq(hs)) && !far(d2(hm,pp,g)) &&
  far(d2(hm,mode === "centres-only" ? pp : p,g)), "high product crosses cutoff although centres pass");

// Concave lift objective can be negative at both vertices and positive inside.
const phi = (u: Q, s: Q): Q => sub(s,sq(u));
const s0 = q(1,32);
const maxAt = mode === "lift-vertices" ? q(1,4) : z;
check(lt(phi(q(-1,4),s0),z) && lt(phi(q(1,4),s0),z) && lt(z,phi(maxAt,s0)), "lift maximum need not be a vertex");

// Endpoint join: coordinate 0 axial, coordinate 6 apex side, 1..5 sphere.
const jm: Pt = [r,one,one,one,one,one,q(95,432)];
const apex: Pt = [q(-7,12),z,z,z,z,z,one];
const apex2: Pt = [q(-7,12),z,z,z,z,z,q(-1)];
const p0: Pt = [q(-1),z,z,z,z,z,z];
const sphere = [1,2,3,4,5].flatMap((axis) => [q(1,2),q(-1,2)].map((v0): Pt =>
  [q(1,2),axis===1?v0:z,axis===2?v0:z,axis===3?v0:z,axis===4?v0:z,axis===5?v0:z,z]));
const p1 = sphere[0], p2 = sphere[1];
check(p1 !== undefined && p2 !== undefined, "two sphere contacts");
admissible(jm,[...sphere,apex,apex2],[p0,p1,p2]);
check(eq(d2(jm,apex,apex2),q(95,108)) && eq(d2(jm,p0,apex),q(5,18)), "compatible distinct apices");
check(sphere.every((p0) => eq(d2(jm,apex,p0),q(31,36)) && eq(d2(jm,apex2,p0),q(31,36))), "whole-sphere distance constants");
const apex2Tag = mode === "merge-apices" ? 0 : 1;
check(!far(d2(jm,apex,apex2)) || apex2Tag !== 0, "joined apices spend two different tags");
const gap = sub(sq(D),mul(two,r));
check(eq(gap,q(337,1875)) && lt(sq(q(3,10)),mul(q(3),sq(gap))) &&
  lt(sub(r,gap),q(4,25)) && lt(q(4,25),q(3,10)), "same-side apex dot product positive");
check(lt(sq(sub(mul(two,sq(D)),one)),q(1,2)), "two versus three simplex ray sums exceed diameter cap");
console.log("Exact controls passed: packing, true unit ties, products, polar lift, double apex.");
