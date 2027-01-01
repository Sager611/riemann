// Reuse the locally corrected interval, pole, and chamber primitives.
#define main integral_main
#include "integral.cpp"
#undef main

namespace {
void gram_regression() {
    // The audited depth-5 cell: its last vertex realizes both test values.
    const Tet t{{{0,0,K/2},{0,0,K},{0,K/4,3*K/4},{K/4,K/4,3*K/4}}};
    const Cell c(t);
    need(c.density.h>=up(1600./729.),"Gram regression: density upper");
    need(sq(I(c.north[0].h)).l>=up(40./27.),"Gram regression: pole-gap upper");
}

struct Bound {
    int flags;
    I64 weight;
};

int possible(const Checker& f,const Cell& c,int mask) {
    return (((mask&1) && Pole(c,true).possible(f.north)) ? 1 : 0)
         | (((mask&2) && Pole(c,false).possible(f.south)) ? 2 : 0);
}

Bound bound(const Checker& f,const Tet& t,int mask) {
    const Cell c(t);
    const int flags=std::popcount(unsigned(possible(f,c,mask)));
    std::array<I,5> h{};
    for (int j=0;j<5;++j)
        h[j]=flags ? f.support.get(c.c[j]) : I(1)-f.support.get(-c.c[j]);
    const I w=c.density*f.exp.score(arg(h));
    const double endpoint=flags ? w.h : w.l;
    need(std::isfinite(endpoint) && endpoint>=0 && endpoint<128,"weight outside range");
    const double dyadic=std::ldexp(endpoint,WeightBits);
    return {flags,I64(flags ? std::ceil(dyadic) : std::floor(dyadic))};
}

struct Totals {
    std::array<I128,3> s{};
    I128 volume=0;
    std::size_t leaves=0;
    void add(Bound b,int depth) {
        const I128 v=I128(1)<<(MaxDepth-depth);
        s[b.flags]+=I128(b.weight)*v;
        volume+=v;
        ++leaves;
    }
    void report(int index,int depth,std::size_t stopped) const {
        need(volume==(I128(1)<<MaxDepth),"leaf volume mismatch");
        const auto [z,l,m]=s;
        const I128 a=l+2*m, d=z+l+m;
        need(d>0,"zero slope");
        constexpr int grid=10000;
        const I128 bps=grid*a/d+1;
        const I128 remainder=grid*a-bps*d;
        need(remainder<0,"nonnegative strict grid numerator");
        std::printf("tile %d depth %d leaves %zu early %zu Z %s L %s M %s bps %s sign %s\n",
                    index,depth,leaves,stopped,decimal(z).c_str(),decimal(l).c_str(),
                    decimal(m).c_str(),decimal(bps).c_str(),decimal(remainder).c_str());
        std::fflush(stdout);
    }
};

Totals fixed(const Checker& f,int depth,int prefilter,std::size_t& stopped) {
    Totals out;
    const auto visit=[&](const auto& self,const Tet& t,int d,int mask)->void {
        Tet a{}, b{};
        if (d==depth) out.add(bound(f,t,mask),d);
        else if (!split(t,a,b)) { ++stopped; out.add(bound(f,t,mask),d); }
        else {
            // Impossibility for a whole parent is inherited by both children.
            if (d==prefilter && mask) mask=possible(f,Cell(t),mask);
            self(self,a,d+1,mask); self(self,b,d+1,mask);
        }
    };
    visit(visit,root,0,3);
    return out;
}
} // namespace

int main(int argc,char** argv) try {
    need(std::fegetround()==FE_TONEAREST,"requires round-to-nearest binary64");
    volatile double denorm=std::numeric_limits<double>::denorm_min();
    need(denorm+denorm>denorm,"requires gradual underflow");
    gram_regression();
    need(argc<=5,"usage: ratio [depth=16 [first-tile=1 [last-tile=8 [prefilter-depth=-1]]]]");
    const int depth=argc>1 ? std::stoi(argv[1]) : 16;
    const int first=argc>2 ? std::stoi(argv[2]) : 1;
    const int last=argc>3 ? std::stoi(argv[3]) : 8;
    const int prefilter=argc>4 ? std::stoi(argv[4]) : -1;
    need(depth>=0 && depth<=27 && first>=1 && first<=last && last<=8 &&
         prefilter>=-1 && prefilter<depth,"invalid limits");
    const auto tiles=rings::tiles();
    need(tiles.size()==8,"expected eight ordered tiles");
    const Exp exp;
    for (int j=first;j<=last;++j) {
        std::size_t stopped=0;
        const Checker f(tiles[std::size_t(j-1)],exp);
        const Totals totals=fixed(f,depth,prefilter,stopped);
        totals.report(j,depth,stopped);
    }
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr,"error: %s\n",e.what());
    return 2;
}
