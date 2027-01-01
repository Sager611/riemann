#define main integral_main
#include "../rotintegral/integral.cpp"
#undef main

int main() {
    std::vector<Tet> level{root};
    const I64 k2=I64(K)*K;
    int first=-1;
    for (int d=0;d<=16;++d) {
        std::vector<Tet> next;
        std::size_t bad=0;
        for (const Tet& t:level) {
            I64 lo=dot(proj(t[0]),proj(t[0]));
            for (int i=0;i<4;++i)
                for (int j=0;j<i;++j) lo=std::min(lo,dot(proj(t[i]),proj(t[j])));
            lo=std::max(lo,25*k2/2);
            for (int i=0;i<4;++i) {
                const I64 n=dot(proj(t[i]),proj(t[i]));
                if (n>=lo) continue;
                if (first<0 || (d==16 && bad==0)) {
                    const Cell c(t);
                    const I exact=sq(I(double(25*k2))*inv(I(double(n))));
                    const I gap=I(double(5LL*K))*inv(rt(I(double(n))));
                    need(c.density.h<exact.l && c.north[0].h<gap.l,"unexpected overlap");
                    std::printf("depth=%d vertex=%d density.h=%.17g true_density.l=%.17g\n",d,i,c.density.h,exact.l);
                    std::printf("north[0].h=%.17g true_gap.l=%.17g\n",c.north[0].h,gap.l);
                    std::printf("Gram: chosen lower=%.17g K^2, omitted diagonal=%.17g K^2\n",
                                double(lo)/double(k2),double(n)/double(k2));
                    for (const auto& v:t)
                        std::printf("vertex=(%.17g,%.17g,%.17g)\n",double(v[0])/K,double(v[1])/K,double(v[2])/K);
                }
                if (first<0) first=d;
                ++bad;
                break;
            }
            if (d==16) continue;
            Tet a{},b{};
            need(split(t,a,b),"unexpected frozen cell");
            next.push_back(a);
            next.push_back(b);
        }
        if (d==16) std::printf("fixed-depth Gram failures %zu / %zu\n",bad,level.size());
        level.swap(next);
    }
    const double d=std::nextafter(1.,Inf), prod=-20*d;
    const double residual=std::fma(-20.,d,-prod);
    std::printf("priority endpoint: d=%a rounded=%a exact minus rounded=%a\n",d,prod,residual);
    return first==5 && residual<0 ? 0 : 1;
}
