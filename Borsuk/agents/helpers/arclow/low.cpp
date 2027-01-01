// Outward low/common-owner check. Length unit 1/U, squared unit 1/S.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstddef>
#include <cstdio>

using Int = std::int64_t;
struct Interval { Int lo, hi; };
using Box = std::array<Interval, 5>; // x,y,X,Y,r; actual second ordinate -Y
constexpr Int U = 3000000, S = U*U, T = 9999*(U/10000);
constexpr Int cap = 20000000;
Int sq(Int n) { return n*n; }
Int up(Int a, Int b) { assert(a >= 0 && b > 0); return (a+b-1)/b; }
Int root(Int n) {
    assert(n >= 0 && n < 4*S);
    Int lo=0, hi=2*U;
    while (hi-lo>1) {
        const Int mid=(lo+hi)/2;
        if (sq(mid)<=n) lo=mid; else hi=mid;
    }
    return lo;
}
Int ceil_root(Int n) { const Int a = root(n); return a+(sq(a)!=n); }

struct ContactBounds { Int u0,u1,v0,v1,m; };
ContactBounds bounds(Interval r) {
    const Int rl = root(r.lo), rh = ceil_root(r.hi);
    const Int c = up(U*(S/2-r.lo), r.lo);
    const Int u0 = rl*(U-up(2*sq(c),U))/U;
    const Int u1 = up(S-2*r.lo,2*rl);
    const Int v0 = root(r.lo-sq(u0)), v1 = root(r.lo-sq(u1));
    return {u0,u1,v0,v1,U*v1/(rh+u1)};
}

bool narrow(Interval& x, Interval& y, Int m) {
    x.lo = std::max(x.lo,m*y.lo/U); y.lo = std::max(y.lo,m*x.lo/U);
    x.hi = std::min(x.hi,up(U*y.hi,m)); y.hi = std::min(y.hi,up(U*x.hi,m));
    return x.lo <= x.hi && y.lo <= y.hi;
}
Int total(Interval x, Interval y, Interval r, ContactBounds p) {
    const Int far = std::min(p.u0*x.lo+p.v0*y.lo, p.u1*x.lo+p.v1*y.lo);
    return std::min(r.hi,S-r.lo-2*far);
}

enum class Result { empty, unresolved, limit };
struct Search {
    Int gate, nodes=0;
    Box terminal{};
    Result visit(Box b) {
        if (nodes==cap) return Result::limit;
        ++nodes;
        auto& [x,y,X,Y,r] = b;
        const auto p = bounds(r);
        if (!narrow(x,y,p.m) || !narrow(X,Y,p.m)) return Result::empty;
        const Int n = total(x,y,r,p), N = total(X,Y,r,p);
        const Int h2 = n-sq(x.lo)-sq(y.lo), k2 = N-sq(X.lo)-sq(Y.lo);
        if (h2<0 || k2<0) return Result::empty;
        const Int h = std::min(gate,ceil_root(h2)), k = ceil_root(k2);
        // Negated dot product; either owner inequality can tighten it.
        const Int w = std::min({y.hi*Y.hi-x.lo*X.lo,
            (y.hi-p.m*x.lo/U)*Y.hi, (Y.hi-p.m*X.lo/U)*y.hi});
        if (w<=0 || n+N+2*(h*k+w)<=sq(T)) return Result::empty;
        const Int dx = std::max(x.hi-X.lo,X.hi-x.lo);
        if (sq(dx)+sq(y.hi+Y.hi)+sq(h+k)<=sq(T)) return Result::empty;
        std::size_t j = b.size();
        Int best = 0;
        for (std::size_t i=0;i<b.size();++i) {
            const Int width = b[i].hi-b[i].lo;
            if (width<2) continue;
            const Int score = i==4 ? std::max<Int>(1,width/U) : width*2;
            if (score>best) { best=score; j=i; }
        }
        if (j==b.size()) { terminal=b; return Result::unresolved; }
        const Interval old=b[j];
        const Int mid=(old.lo+old.hi)/2;
        b[j].hi=mid;
        const auto left=visit(b);
        if (left!=Result::empty) return left;
        b[j]={mid,old.hi};
        return visit(b);
    }
};
struct Case { Int lo,hi,gate; };
int main() {
    // All r endpoints represented exactly; gate values in thousandths.
    constexpr std::array<Case,4> cases{{
        {3220*(S/10000),S/3,270},
        {3220*(S/10000),3277*(S/10000),300},
        {3277*(S/10000),3310*(S/10000),290},
        {3310*(S/10000),S/3,285}}};
    bool ok = true;
    for (const auto [lo,hi,g] : cases) {
        const Int R=ceil_root(hi), G=g*(U/1000);
        const Int simple=2*hi+2*G*R;
        assert(simple<=sq(T)); // covers every pair whose planar dot is nonnegative
        const Interval z{0,R};
        Search s{G};
        const auto result=s.visit({z,z,z,z,{lo,hi}});
        std::printf("r=[%.9f,%.9f] g=%.3f nodes=%lld %s nonnegative-dot margin=%lld/%lld\n",
            double(lo)/S,double(hi)/S,double(G)/U,static_cast<long long>(s.nodes),
            result==Result::empty?"EMPTY":(result==Result::limit?"LIMIT":"OPEN"),
            static_cast<long long>(sq(T)-simple),static_cast<long long>(S));
        if (result==Result::unresolved) {
            for (const auto [a,b]:s.terminal)
                std::printf("[%lld,%lld] ",static_cast<long long>(a),static_cast<long long>(b));
            std::puts("");
        }
        ok &= result==Result::empty;
    }
    return !ok;
}
