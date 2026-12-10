function direction(s,d,f) {
  const norm=Math.hypot(3-5*s,Math.sqrt(5)*s,Math.sqrt(15)*d,Math.sqrt(15)*f);
  return [(3-5*s)/norm,Math.sqrt(5)*s/norm,Math.sqrt(15)*d/norm,Math.sqrt(15)*f/norm];
}
function capture(s,d,f) { return Math.hypot(2-5*s,Math.sqrt(15)*f)/Math.hypot(3-5*s,Math.sqrt(5)*s,Math.sqrt(15)*d,Math.sqrt(15)*f); }
function g(u,v,a) {
  const k=(2*Math.cos(a)+Math.sqrt(5)*Math.sin(a))/3, l=(Math.sqrt(5)*Math.cos(a)-2*Math.sin(a))/3;
  return k*(u[0]*v[0]-u[1]*v[1])-l*(u[0]*v[1]+u[1]*v[0])+u[2]*v[3]+u[3]*v[2];
}
function edge(p,lo,hi) {
  if (!p(lo) || p(hi)) throw Error('bad bracket');
  for (let i=0;i<46;i++) { const m=(lo+hi)/2; if(p(m)) lo=m; else hi=m; } return lo;
}
function fixture(r,beta) {
  const M=1/(2*r)-1, H=.13962, delta=H-beta;
  const d1=edge(d=>capture(0,d,0)>M,0,.38)-1e-7, s3=edge(s=>capture(s,0,-s)>M,0,.1)-1e-7;
  const x1=direction(0,d1,0), y3=direction(s3,0,-s3);
  const d2=edge(d=>g(direction(0,d,0),y3,delta)>M,0,.15)+1e-6;
  const s4=edge(s=>g(x1,direction(s,0,-s),beta)>M,0,.1)+1e-6;
  let y2=direction(s4,0,-s4), x2=direction(0,d2,0);
  let margins=[g(x1,y3,H),g(x2,y3,delta),g(x1,y2,beta),g(x2,y2,0)].map(v=>2*r*(1+v)-1);
  return {r,beta,d1,s3,d2,s4,margins};
}
for(const r of [.30924,.309269,.30927]) for(const beta of [.112,.114]) {
  try { const out=fixture(r,beta); console.log(JSON.stringify(out)); }
  catch(error) { console.log(r,beta,String(error)); }
}
