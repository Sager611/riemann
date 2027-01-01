// Outward upper Riemann sum on the ordered-axis chamber.
#include <algorithm>
#include <array>
#include <bit>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>

namespace rings {
constexpr long long D=1000000000;
struct Pair { long long u,v; };
struct Band { long long lo,hi,s; };
struct Bin { long long cut; std::vector<Pair> caps; };
struct Tile { std::vector<Bin> north,south; std::vector<Band> boxes; };
}

namespace {
using I64 = std::int64_t;
using I128 = __int128_t;
constexpr I64 inf_ratio = 1000000LL*rings::D;
constexpr int K = 1<<23, MaxDepth = 54, WeightBits = 40;
constexpr double Inf = std::numeric_limits<double>::infinity();
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);
void need(bool good, const char* text) { if (!good) throw std::runtime_error(text); }
double up(double x) {
    if (x==0) return std::numeric_limits<double>::denorm_min();
    if (x==Inf) return x;
    auto b=std::bit_cast<std::uint64_t>(x);
    return std::bit_cast<double>(x>0 ? b+1 : b-1);
}
double dn(double x) { return -up(-x); }

struct I {
    double l, h;
    I():l(0),h(0) {}
    explicit I(double x):l(x),h(x) {}
    I(double a,double b):l(a),h(b) {}
};
I operator-(I x) { return {-x.h,-x.l}; }
I operator+(I x,I y) { return {dn(x.l+y.l),up(x.h+y.h)}; }
I operator-(I x,I y) { return x+-y; }
I operator*(I x,I y) {
    const auto [a,b]=std::minmax({x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h});
    return {dn(a),up(b)};
}
I inv(I x) {
    // All callers have already ruled out zero.
    return {dn(1/x.h),up(1/x.l)};
}
I sq(I x) {
    const double a=x.l*x.l,b=x.h*x.h;
    return {x.l<=0 && x.h>=0 ? 0 : dn(std::min(a,b)),up(std::max(a,b))};
}
I rt(I x) {
    const double l=std::max(0.,x.l), h=std::max(0.,x.h);
    double a=std::max(0.,dn(std::sqrt(l))), b=up(std::sqrt(h));
    // Validate the sqrt guesses with directed squares.
    if (a>0 && up(a*a)>l) {
        a=std::max(0.,dn(a));
        if (a>0 && up(a*a)>l) a=0;
    }
    if (h==0) b=0;
    else if (dn(b*b)<h) {
        b=up(b);
        if (dn(b*b)<h) b=std::max(1.,h);
    }
    return {a,b};
}
I rational(I64 x, I64 y) {
    need(x>=-(I64(1)<<53) && x<=(I64(1)<<53) && y>0 && y<=(I64(1)<<53),
         "nonpositive divisor or inexact binary64 integer");
    return I(double(x))*inv(I(double(y)));
}
I scale(I64 x) { return rational(x, rings::D); }
bool excludes_zero(I x) { return x.l>0 || x.h<0; }

using Pt = std::array<int,3>;
using Tet = std::array<Pt,4>;
using Raw = std::array<I64,5>;
constexpr Tet root{{{0,0,0},{0,0,K},{0,K,K},{K,K,K}}};
Raw proj(Pt x) {
    I64 s=x[0]+x[1]+x[2]+K;
    return {-s,5LL*x[0]-s,5LL*x[1]-s,5LL*x[2]-s,5LL*K-s};
}
I64 dot(Raw a,Raw b) {
    I64 x=0;
    for (int j=0;j<5;++j) x+=a[j]*b[j];
    return x;
}
I gram(const std::array<Raw,4>& v) {
    // All Gram entries enter the lower bound. Cauchy–Schwarz bounds the upper
    // by the largest diagonal; P[4]-P[0]=5K gives the universal lower floor.
    I64 lo=dot(v[0],v[0]),hi=lo;
    for (int k=0;k<4;++k) {
        hi=std::max(hi,dot(v[k],v[k]));
        for (int m=0;m<=k;++m) lo=std::min(lo,dot(v[k],v[m]));
    }
    lo=std::max(lo,I64(25)*K*K/2);
    need(0<lo && lo<=hi && hi<=(I64(1)<<53),"invalid or inexact Gram bounds");
    return {double(lo),double(hi)};
}
struct Cell {
    std::array<I,5> c, p, north, south;
    I density;
    explicit Cell(const Tet& t) {
        std::array<Raw,4> v{};
        for (int k=0;k<4;++k) v[k]=proj(t[k]);
        const I n=gram(v), norm_inv=inv(rt(n));
        density=sq(I(double(25LL*K*K))*inv(n));
        const I cscale=rt(I(1.25))*norm_inv;
        for (int j=0;j<5;++j) {
            I64 pl=v[0][j],ph=pl,nl=v[0][4]-pl,nh=nl,sl=pl-v[0][0],sh=sl;
            for (const auto& w:v) {
                pl=std::min(pl,w[j]);ph=std::max(ph,w[j]);
                nl=std::min(nl,w[4]-w[j]);nh=std::max(nh,w[4]-w[j]);
                sl=std::min(sl,w[j]-w[0]);sh=std::max(sh,w[j]-w[0]);
            }
            p[j]=I(double(pl)/K,double(ph)/K); // exact rescaling
            c[j]=I(double(pl),double(ph))*cscale;
            north[j]=I(double(nl),double(nh))*norm_inv;
            south[j]=I(double(sl),double(sh))*norm_inv;
            north[j].l=std::max(0.,north[j].l); south[j].l=std::max(0.,south[j].l);
        }
    }
};
bool split(const Tet& t,Tet& a,Tet& b) {
    I64 dmax=-1;
    int u=0,v=0;
    for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) {
        const auto x=proj(t[i]),y=proj(t[j]);
        const I64 d=dot(x,x)+dot(y,y)-2*dot(x,y);
        if (d>dmax) { dmax=d; u=i; v=j; }
    }
    Pt p{};
    for (int k=0;k<3;++k) {
        const int s=t[u][k]+t[v][k];
        if (s%2!=0) return false;
        p[k]=s/2;
    }
    a=t; b=t; a[u]=p; b[v]=p;
    return true;
}

struct Strip {
    I64 u,v;
    I U,V;
    explicit Strip(rings::Pair p) : u(p.u),v(p.v),U(u==inf_ratio?I(0):scale(u)),V(v==inf_ratio?I(0):scale(v)) {}
};
struct NodeCaps {
    double cut=Inf; // required lower bound on nearest-rival gap; Inf is empty.
    std::vector<Strip> cap;
};
using CapsTree = std::vector<NodeCaps>;
CapsTree tree(const std::vector<rings::Bin>& bins) {
    const std::size_t n=bins.size();
    CapsTree out(2*n);
    for (std::size_t j=0;j<n;++j) {
        const auto& b=bins[j];
        if (b.caps[0].u==-inf_ratio) continue;
        auto& dst=out[n+j];
        dst.cut=scale(b.cut).l;
        for (auto p:b.caps) {
            need(p.u>-inf_ratio && p.v>-inf_ratio && p.u<=inf_ratio && p.v<=inf_ratio,"invalid cap");
            dst.cap.emplace_back(p);
        }
    }
    for (std::size_t j=n-1;j>0;--j) {
        const auto& a=out[2*j];
        const auto& b=out[2*j+1];
        auto& dst=out[j];
        if (a.cap.empty()) { dst=b; continue; }
        if (b.cap.empty()) { dst=a; continue; }
        dst.cut=std::min(a.cut,b.cut);
        for (std::size_t t=0;t<a.cap.size();++t)
            dst.cap.emplace_back(rings::Pair{std::max(a.cap[t].u,b.cap[t].u),std::max(a.cap[t].v,b.cap[t].v)});
    }
    return out;
}

bool high_norm(const std::array<double,4>& z) {
    I w,s;
    for (double a:z) { w=w+I(a); s=s+sq(I(a)); }
    return (s-sq(w)*inv(I(5))).h>=1;
}
struct Pole {
    std::array<I,4> p{},g{},p_inv{};
    std::array<double,4> cap{};
    std::array<bool,4> nonzero{};
    I dual; // lower-bound witness: (1+b²)*dual.l > dual.h excludes a signed side b.
    Pole(const Cell& c,bool n) {
        std::array<double,4> gm{};
        double s=0;
        for (int j=0;j<4;++j) {
            const int k=n ? j : 4-j;
            p[j]=n ? c.p[k] : -c.p[k]; g[j]=n ? c.north[k] : c.south[k];
            gm[j]=.5*(g[j].l+g[j].h); s+=gm[j];
            cap[j]=rt(I(2)-sq(g[j])).h;
            nonzero[j]=excludes_zero(p[j]);
            if (nonzero[j]) p_inv[j]=inv(p[j]);
        }
        // Choose nonnegative multipliers from the centre; any choice is valid.
        // The projected witness squared norm is S+W²-G², where G=sum(w*g).
        int m=4;
        for (int j=3;j>=0 && gm[j]<=s/(m+1);--j) { s-=gm[j]; --m; }
        I W,G,S;
        for (int j=0;j<m;++j) {
            const I w(std::max(0.,gm[j]-s/(m+1)));
            W=W+w; G=G+w*g[j]; S=S+sq(w);
        }
        G.l=std::max(0.,G.l);
        dual={sq(G).l,(S+sq(W)).h};
    }

    bool possible(const NodeCaps& f,const std::array<std::size_t,4>& tiers) const {
        const Strip& worst=f.cap[tiers[3]]; // Every shift is decreasing in tier.
        const I b=worst.u<0 ? worst.U : worst.V;
        if ((worst.u<0 || worst.v<0) && ((I(1)+sq(b))*I(dual.l)).l>dual.h) return false;
        std::array<I,4> z{},l{},h{},terms{};
        I total;
        for (int j=0;j<4;++j) {
            const auto& s=f.cap[tiers[j]];
            if (s.u!=inf_ratio && s.v!=inf_ratio && I128(s.u)+s.v<0) return false;
            const double a=s.u==inf_ratio ? -cap[j] : std::max(-cap[j],-(s.U*g[j]).h);
            const double b1=s.v==inf_ratio ? cap[j] : std::min(cap[j],(s.V*g[j]).h);
            if (a>b1) return false;
            z[j]={a,b1};
            terms[j]=p[j]*z[j];
            total=total+terms[j];
        }
        if (excludes_zero(total)) return false;
        for (int j=0;j<4;++j) {
            l[j]=p[j]*I(z[j].l); h[j]=p[j]*I(z[j].h);
        }
        std::array<I,16> vals{};
        std::array<bool,16> high{};
        for (int j=0;j<16;++j) {
            std::array<double,4> x{};
            for (int k=0;k<4;++k) x[k]=(j>>k)&1 ? z[k].h : z[k].l;
            high[j]=high_norm(x);
            vals[j]=((j&1)?h[0]:l[0])+((j&2)?h[1]:l[1])+((j&4)?h[2]:l[2])+((j&8)?h[3]:l[3]);
            if (high[j] && !excludes_zero(vals[j])) return true;
        }
        // At fixed q, a vertex of the box cut by one plane is a corner or
        // lies on an edge. Squared norm is convex on the cut and on each edge.
        for (int j=0;j<16;++j) for (int k=0;k<4;++k) {
            if ((j>>k)&1) continue;
            const int r=j|(1<<k);
            if (!(high[j] || high[r])) continue; // convex along any edge
            if ((vals[j].l>0 && vals[r].l>0) || (vals[j].h<0 && vals[r].h<0)) continue;
            if (!nonzero[k]) return true; // do not divide by an interval containing zero
            I s1;
            std::array<double,4> x{};
            for (int m=0;m<4;++m) if (m!=k) {
                const bool right=(j>>m)&1;
                x[m]=right ? z[m].h : z[m].l;
                s1=s1+(right ? h[m] : l[m]);
            }
            I f=(-s1)*p_inv[k];
            f.l=std::max(f.l,z[k].l); f.h=std::min(f.h,z[k].h);
            if (f.l>f.h) continue;
            x[k]=f.l;
            if (high_norm(x)) return true;
            x[k]=f.h;
            if (high_norm(x)) return true;
        }
        return false;
    }

    bool possible(const CapsTree& t,const std::array<std::size_t,4>& tiers,std::size_t j=1) const {
        const auto& f=t[j];
        if (f.cap.empty() || g[3].h<f.cut || !possible(f,tiers)) return false;
        if (2*j>=t.size()) return true;
        return possible(t,tiers,2*j) || possible(t,tiers,2*j+1);
    }
};

// H(c) is the upper-envelope support of the outward rectangles. Query a
// precomputed interval for H over every intersected dyadic c-bin.
struct Support {
    static constexpr int N=4096, Half=N/2;
    std::array<I,2*N> tree{};
    explicit Support(const std::vector<rings::Band>& boxes) {
        need(!boxes.empty(),"empty band list");
        struct Band { I a,b,s; };
        std::vector<Band> bands;
        for (auto [a,b,s]:boxes) {
            need(a<=b && s>=0,"invalid band");
            bands.push_back({scale(a),scale(b),scale(s)});
        }
        for (int j=0;j<N;++j) {
            const I c(double(j-Half)/Half,double(j+1-Half)/Half);
            const I t=rt(I(1)-sq(c));
            I h(-Inf);
            for (const auto& b:bands) {
                const I a=c*b.a+t*b.s, d=c*b.b+t*b.s;
                h={std::max({h.l,a.l,d.l}),std::max({h.h,a.h,d.h})};
            }
            tree[N+j]=h;
        }
        for (int j=N-1;j>0;--j) {
            auto a=tree[2*j],b=tree[2*j+1];
            tree[j]={std::min(a.l,b.l),std::max(a.h,b.h)};
        }
    }
    I get(I c) const {
        const I e=I(1)+I(std::clamp(c.l,-1.,1.),std::clamp(c.h,-1.,1.));
        int a=std::clamp(int(e.l*Half),0,N-1)+N, b=std::clamp(int(e.h*Half),0,N-1)+N+1;
        I h(Inf,-Inf);
        const auto add=[&](I x) { h={std::min(h.l,x.l),std::max(h.h,x.h)}; };
        while (a<b) {
            if (a&1) add(tree[a++]);
            if (b&1) add(tree[--b]);
            a/=2; b/=2;
        }
        return h;
    }
};

struct Exp {
    static constexpr int S=512, N=4*S;
    const I floor=I(1)*inv(I(20));
    std::array<I,2*N+1> values{};
    Exp() {
        for (int k=0;k<=N;++k) {
            const I x(double(k)/S);
            I term(1),sum(1);
            for (int j=1;j<=24;++j) { term=term*x*inv(I(j)); sum=sum+term; }
            // For x<=4, sum of terms 25 onward < 2^-26.
            sum.h=(sum+I(0x1p-26)).h;
            values[N+k]=sum;
            values[N-k]=inv(sum);
        }
    }
    I score(I x) const {
        const int l=int(std::floor(std::clamp(x.l,-4.,4.)*S));
        const int h=int(std::ceil(std::clamp(x.h,-4.,4.)*S));
        return {std::clamp(values[N+l].l,floor.l,20.),std::clamp(values[N+h].h,floor.h,20.)};
    }
};
I arg(const std::array<I,5>& h) {
    I sum,minimum(Inf);
    for (I x:h) {
        sum=sum+x;
        minimum={std::min(minimum.l,x.l),std::min(minimum.h,x.h)};
    }
    return I(20)*sum+I(40)*minimum-I(69); // 20*5*.5+40*.45+1
}
struct Checker {
    Support support;
    CapsTree north,south;
    const Exp& exp;
    const std::vector<double>& gaps;
    const I tau;
    Checker(const rings::Tile& t,const Exp& e,const std::vector<double>& g,I cutoff)
      :support(t.boxes),north(tree(t.north)),south(tree(t.south)),exp(e),gaps(g),tau(cutoff) {}
    unsigned mask(const Cell& c,bool n) const {
        const auto& g=n ? c.north : c.south;
        const I gap=g[n ? 3 : 1];
        if (gap.l<tau.h) {
            unsigned labels=0;
            for (int j=0;j<5;++j) if (g[j].l<=tau.h) labels|=1U<<j;
            // Each possibly irregular pole contributes its upper near-tie
            // mask. Its apex already covers any regular chord on this leaf.
            return labels;
        }
        std::array<std::size_t,4> tiers{};
        for (int j=0;j<4;++j) {
            const double lo=g[n ? j : 4-j].l;
            tiers[j]=std::size_t(std::upper_bound(gaps.begin(),gaps.end(),lo)-gaps.begin()-1);
        }
        return Pole(c,n).possible(n?north:south,tiers) ? (n ? 16U : 1U) : 0U;
    }
    I evaluate(const Tet& t) const {
        const Cell c(t);
        const unsigned labels=mask(c,true)|mask(c,false);
        const int count=std::popcount(labels);
        if (count==1) return {dn(-20*c.density.h),0};
        std::array<I,5> h{};
        for (int j=0;j<5;++j)
            h[j]=count ? support.get(c.c[j]) : I(1)-support.get(-c.c[j]);
        const I w=c.density*exp.score(arg(h));
        return count ? I(dn(-20*c.density.h),(I(count-1)*w).h) : -w;
    }
};

struct Node {
    Tet t;
    double priority;
    I64 weight;
    int depth;
    std::size_t serial;
    bool operator<(const Node& n) const {
        return priority==n.priority ? serial>n.serial : priority<n.priority;
    }
};
I128 contribution(const Node& n) { return I128(n.weight)*(I128(1)<<(MaxDepth-n.depth)); }
// This integer numerator is for 6 times the chamber integral, rounded up.
std::string decimal(I128 x) {
    std::string s;
    const bool neg=x<0;
    if (neg) x=-x;
    do { s+=char('0'+int(x%10)); x/=10; } while (x!=0);
    if (neg) s+='-';
    std::reverse(s.begin(),s.end());
    return s;
}
double display(I128 x) { return std::ldexp(double(x),-MaxDepth-WeightBits); }
// FNV-1a, canonical little-endian 64-bit words (including signed weights).
struct Witness {
    std::uint64_t hash=0xcbf29ce484222325ULL;
    void add(std::uint64_t x) {
        for (int b=0;b<8;++b,x>>=8) {
            hash^=x&255;
            hash*=0x100000001b3ULL;
        }
    }
    void add(const Tet& t) {
        for (const auto& p:t) for (int x:p) add(std::uint64_t(x));
    }
};
int verify(const Checker& f,int index,int initial,std::size_t budget,int maxdepth) {
    using Clock=std::chrono::steady_clock;
    const auto start=Clock::now();
    std::priority_queue<Node> nodes;
    std::size_t evaluated=0, frozen=0;
    I128 sum=0;
    Witness witness;
    const bool fixed=initial==maxdepth;
    const auto insert=[&](const Tet& t,int d) {
        need(!fixed || d==initial,"prematurely frozen fixed-depth cell");
        const I w=f.evaluate(t);
        need(std::isfinite(w.h) && std::abs(w.h)<512,"integrand outside range");
        const auto k=I64(std::ceil(std::ldexp(w.h,WeightBits)));
        if (fixed) { witness.add(t); witness.add(std::uint64_t(k)); }
        // Priority affects only order; every active/frozen leaf is in the exact sum.
        double priority=std::ldexp(w.h-w.l,-d);
        if (w.h==0) priority*=.30;
        const Node n{t,priority,k,d,evaluated};
        sum+=contribution(n);
        if (d<maxdepth) nodes.push(n); else ++frozen;
        ++evaluated;
    };
    const auto seed=[&](const auto& self,const Tet& t,int d)->void {
        Tet a{},b{};
        if (d==initial || !split(t,a,b)) { insert(t,d); return; }
        self(self,a,d+1); self(self,b,d+1);
    };
    seed(seed,root,0);
    if (fixed) {
        need(evaluated==(std::size_t(1)<<initial),"fixed-depth leaf count mismatch");
        const double seconds=std::chrono::duration<double>(Clock::now()-start).count();
        std::printf("fixed %d %d %zu %s / 2^%d %016llx approx %.9g sec %.3f\n",index,initial,evaluated,
                    decimal(sum).c_str(),MaxDepth+WeightBits,static_cast<unsigned long long>(witness.hash),display(sum),seconds);
        std::fflush(stdout);
        return sum<0 ? 0 : 1;
    }
    const auto report=[&](const char* stage) {
        const double seconds=std::chrono::duration<double>(Clock::now()-start).count();
        std::printf("tile %d %s approx %.9g numerator %s / 2^%d eval %zu active %zu frozen %zu sec %.3f\n",
                    index,stage,display(sum),decimal(sum).c_str(),MaxDepth+WeightBits,
                    evaluated,nodes.size(),frozen,seconds);
        std::fflush(stdout);
    };
    report("coarse");
    std::size_t next=2*evaluated;
    while (sum>=0 && evaluated+2<=budget && !nodes.empty()) {
        const auto x=nodes.top(); nodes.pop();
        Tet a{},b{};
        if (!split(x.t,a,b)) { ++frozen; continue; }
        sum-=contribution(x);
        insert(a,x.depth+1); insert(b,x.depth+1);
        if (evaluated>=next) { report("refine"); next=2*evaluated; }
    }
    report(sum<0?"negative":"unresolved");
    return sum<0 ? 0 : 1;
}

} // namespace

int main(int argc,char** argv) try {
    need(std::fegetround()==FE_TONEAREST,"requires round-to-nearest binary64");
    volatile double denorm=std::numeric_limits<double>::denorm_min();
    need(denorm+denorm>denorm,"requires gradual underflow");
    std::ifstream in("tiles.txt");
    std::size_t count=0;
    in>>count;
    need(count>0 && count<=32,"invalid tier count");
    std::vector<double> gaps(count);
    for (double& g : gaps) { I64 v=0; in>>v; g=v==0 ? 0. : scale(v).h; }
    need(gaps.front()==0. && std::is_sorted(gaps.begin(),gaps.end()),"invalid tier order");
    I64 tau_num=0, tau_den=0; in>>tau_num>>tau_den;
    need(tau_num>0 && I128(tau_num)*200<=tau_den,"invalid regular-gap cutoff");
    const I tau=rational(tau_num,tau_den);
    std::size_t bins=0; in>>bins;
    need(bins>0 && bins<=1024 && std::has_single_bit(bins),"invalid bin count");
    std::size_t tile_count=0; in>>tile_count;
    need(tile_count==8 || tile_count==16,"invalid tile count");
    std::vector<rings::Tile> tiles(tile_count);
    for (auto& tile : tiles) {
        std::size_t size=0; in>>size;
        need(size>0 && size<=128,"bad support count");
        tile.boxes.resize(size);
        for (auto& row : tile.boxes) in>>row.lo>>row.hi>>row.s;
        for (auto* pole : {&tile.north,&tile.south}) {
            pole->resize(bins);
            for (auto& b : *pole) {
                in>>b.cut;
                need(0<=b.cut && b.cut<=rings::D,"bad gap cut");
                b.caps.resize(count);
                for (auto& row : b.caps) in>>row.u>>row.v;
            }
        }
    }
    need(bool(in),"invalid tiles.txt");
    need(argc<=5,"usage: integral [tile=0/all [coarse-depth=10 [eval-limit=131072 [max-depth=42]]]]");
    const int only=argc>1 ? std::stoi(argv[1]) : 0, initial=argc>2 ? std::stoi(argv[2]) : 10;
    const int budget=argc>3 ? std::stoi(argv[3]) : 131072, depth=argc>4 ? std::stoi(argv[4]) : 42;
    need(only>=-1 && only<=int(tile_count) && (only!=-1 || tile_count==16) &&
         initial>=0 && initial<=27 && depth>=initial && depth<=MaxDepth &&
         (initial==depth || budget>=(1<<initial)) && budget<=1800000,"invalid resource limit");
    int status=0;
    const Exp exp;
    for (int j=1;j<=int(tile_count);++j)
        if ((only==0 && j<=8) || only==j || (only==-1 && j>=9))
            status |= verify(Checker(tiles[std::size_t(j-1)],exp,gaps,tau),j,initial,std::size_t(budget),depth);
    return status;
} catch (const std::exception& e) {
    std::fprintf(stderr,"error: %s\n",e.what());
    return 2;
}


