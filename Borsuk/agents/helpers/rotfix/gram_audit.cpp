// Independently derive centered-vector Gram entries from uncentered coordinates.
#define main integral_main
#include "integral.cpp"
#undef main

namespace {
constexpr int grid=8388608;
constexpr Tet chamber{{{0,0,0},{0,0,grid},{0,grid,grid},{grid,grid,grid}}};
static_assert(chamber==root && grid==K);

I128 sum(const Pt& x) { return I128(grid)+x[0]+x[1]+x[2]; }
I128 entry(const Pt& x,const Pt& y) {
    I128 product=I128(grid)*grid;
    for (int j=0;j<3;++j) product+=I128(x[j])*y[j];
    return 25*product-5*sum(x)*sum(y);
}
I128 distance(const Pt& x,const Pt& y) {
    I128 s=0,q=0;
    for (int j=0;j<3;++j) {
        const I128 d=I128(x[j])-y[j];
        s+=d; q+=d*d;
    }
    return 25*q-5*s*s;
}
I128 volume6(const Tet& t) {
    I128 a[3][3]{};
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) a[i][j]=I128(t[i+1][j])-t[0][j];
    const auto d=a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
                +a[0][1]*(a[1][2]*a[2][0]-a[1][0]*a[2][2])
                +a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);
    return d<0 ? -d : d;
}
struct Audit {
    int depth;
    std::size_t leaves=0;
    Witness witness;
    void leaf(const Tet& t) {
        // The determinant check independently certifies every leaf's dyadic weight.
        need(volume6(t)==(I128(grid)*grid*grid>>depth),"leaf volume mismatch");
        std::array<Raw,4> v{};
        for (int i=0;i<4;++i) {
            const auto [x,y,z]=t[i];
            need(0<=x && x<=y && y<=z && z<=grid,"outside ordered chamber");
            v[i]=proj(t[i]);
        }
        I128 lo=entry(t[0],t[0]),hi=lo;
        for (int i=0;i<4;++i) for (int j=0;j<4;++j) {
            const I128 g=entry(t[i],t[j]);
            need(dot(v[i],v[j])==g,"Gram entry mismatch");
            lo=std::min(lo,g); hi=std::max(hi,g);
        }
        // Barycentric products are nonnegative and sum to one. The independent
        // lower floor follows from 2*norm² >= (P[4]-P[0])² = (5*grid)².
        lo=std::max(lo,I128(25)*grid*grid/2);
        need(0<lo && lo<=hi && hi<=(I128(1)<<53),"independent Gram range inexact");
        const auto bounds=gram(v);
        need(bounds.l==double(lo) && bounds.h==double(hi),"Gram range mismatch");
        witness.add(t);
        witness.add(std::uint64_t(lo)); witness.add(std::uint64_t(hi));
        ++leaves;
    }
    void visit(const Tet& t,int d) {
        if (d==depth) { leaf(t); return; }
        I128 best=-1;
        int u=0,v=0;
        for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) {
            const I128 q=distance(t[i],t[j]);
            if (q>best) { best=q; u=i; v=j; }
        }
        Tet a=t,b=t;
        for (int j=0;j<3;++j) {
            const int s=t[u][j]+t[v][j];
            need(s%2==0,"independent midpoint not exact");
            a[u][j]=b[v][j]=s/2;
        }
        Tet aa{},bb{};
        need(split(t,aa,bb) && a==aa && b==bb,"split mismatch");
        visit(a,d+1); visit(b,d+1);
    }
};
}
int main(int argc,char** argv) try {
    const int depth=argc==2 ? std::stoi(argv[1]) : 16;
    need(argc<=2 && depth>=0 && depth<=18,"invalid audit depth");
    Audit a{depth,0,{}};
    a.visit(chamber,0);
    need(a.leaves==(std::size_t(1)<<depth),"Gram leaf count mismatch");
    std::printf("gram %d %zu %016llx\n",depth,a.leaves,static_cast<unsigned long long>(a.witness.hash));
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr,"audit error: %s\n",e.what());
    return 2;
}
