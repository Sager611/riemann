// Numerical pilot only. Coordinates sum to zero. See MAP.md.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <vector>
using Vec = std::array<double,9>;
static int N;
static double dot(const Vec& a,const Vec& b) {
    double z=0;
    for(int i=0;i<N;i++) z+=a[i]*b[i];
    return z;
}
static Vec mul(Vec a,double b) {
    for(int i=0;i<N;i++) a[i]*=b;
    return a;
}
static Vec sub(Vec a,const Vec& b) {
    for(int i=0;i<N;i++) a[i]-=b[i];
    return a;
}
static double d2(const Vec& a,const Vec& b) {
    Vec z=sub(a,b);
    return dot(z,z);
}
static Vec unit(const Vec& a) { return mul(a,1/std::sqrt(dot(a,a))); }
static Vec center(Vec a,int n) {
    double s=0;
    for(int i=0;i<n;i++) s+=a[i];
    for(int i=0;i<n;i++) a[i]-=s/n;
    return a;
}
static Vec bits(int j) {
    Vec a{};
    for(int i=0;i<N;i++) a[i]=(j>>i)&1;
    return a;
}
struct Lens {
    int m;
    double r;
    Vec p[9]{};
    Lens(int count,double rad,int frame):m(count),r(rad) {
        for(int i=0;i<m;i++) p[i]=mul(unit(center(bits(1<<i),m)),std::sqrt(r));
        auto reflect=[&](Vec v) {
            v=unit(v);
            for(int i=0;i<m;i++) p[i]=sub(p[i],mul(v,2*dot(p[i],v)));
        };
        if(frame==1) {
            // Map the m coordinate axes to normalized indicators of balanced blocks.
            Vec target[9]{},a{},b{};
            for(int j=0;j<N;j++) { target[j%m][j]=1; b[j]=1; }
            b=unit(b);
            for(int i=0;i<m;i++) {
                target[i]=unit(target[i]);
                for(int j=0;j<N;j++) a[j]+=target[i][j]/std::sqrt(m);
            }
            for(int i=0;i<m;i++) {
                Vec v{};
                for(int k=0;k<m;k++)
                    for(int j=0;j<N;j++) v[j]+=p[i][k]*target[k][j];
                p[i]=v;
            }
            if(d2(a,b)>1e-12) reflect(sub(a,b));
        } else if(frame>1) {
            uint32_t seed=uint32_t(frame);
            for(int k=0;k<8;k++) {
                Vec v{};
                for(int j=0;j<N;j++) {
                    seed=1664525u*seed+1013904223u;
                    v[j]=double(seed);
                }
                reflect(center(v,N));
            }
        }
    }
    Vec point(const Vec& p0) const {
        Vec v=unit(mul(center(p0,N),-1));
        double t=std::sqrt(r);
        for(int i=0;i<m;i++) {
            double u=dot(p[i],v);
            t=std::min(t,u+std::sqrt(1-r+u*u));
        }
        return mul(v,t);
    }
};
struct Pair {double q;Vec a,b;};
static double refine(const Lens& l,Pair z,int cone) {
    for(double h=.5;h>1e-7;h*=.5) {
        for(int round=0;round<12;round++) {
            double old=z.q;
            for(int k=0;k<2;k++) {
                Vec y=l.point(z.b);
                for(int i=0;i<N;i++) if(i!=cone)
                    for(double dx : {-h,h}) {
                        Vec x=z.a;
                        x[i]=std::clamp(x[i]+dx,0.,1.);
                        if(dot(x,x)<.01) continue;
                        double q=d2(l.point(x),y);
                        if(q>z.q) {z.a=x;z.q=q;}
                    }
                std::swap(z.a,z.b);
            }
            if(z.q<=old+1e-14) break;
        }
    }
    return z.q;
}
static std::array<double,2> estimate(const Lens& l,double cap) {
    int last=(1<<N)-1;
    Vec p[512];
    for(int j=1;j<last;j++) p[j]=l.point(bits(j));
    double raw=0,improved=0;
    for(int i=0;i<N;i++) {
        Pair best{};
        for(int j=1;j<last;j++) if(!(j>>i&1))
            for(int k=1;k<j;k++) if(!(k>>i&1)) {
                double d=d2(p[j],p[k]);
                if(d>best.q) best={d,bits(j),bits(k)};
            }
        raw=std::max(raw,best.q);
        improved=std::max(improved,refine(l,best,i));
        if(improved>cap+1e-12) break;
    }
    return {raw,improved};
}
// Threshold colouring on the first frame's sample. Values 1/0/-1 = yes/no/unknown.
using Mask=uint64_t;
struct Graph {
    Mask edge[62]{};
    int nodes=0;
    int solve(Mask rest,Mask* cl,int used) {
        if(!rest) return 1;
        if(++nodes>100000) return -1;
        int score=-1,v=0;
        for(Mask b=rest;b;b&=b-1) {
            int w=__builtin_ctzll(b),s=__builtin_popcountll(edge[w]&rest);
            for(int k=0;k<used;k++) if(edge[w]&cl[k]) s+=64;
            if(s>score) {score=s;v=w;}
        }
        Mask bit=Mask(1)<<v;
        for(int k=0;k<std::min(N,used+1);k++) if(!(cl[k]&edge[v])) {
            cl[k]|=bit;
            int ans=solve(rest^bit,cl,std::max(used,k+1));
            cl[k]^=bit;
            if(ans!=0) return ans;
        }
        return 0;
    }
};
static std::array<double,2> finite(const Lens& l) {
    std::vector<Vec> sites;
    for(int j=1;j<(1<<N)-1;j++) sites.push_back(l.point(bits(j)));
    std::vector<double> near(sites.size(),4);
    for(int i=0;i<62;i++) {
        auto it=std::max_element(near.begin()+i,near.end());
        std::swap(sites[i],sites[it-near.begin()]);
        std::swap(*it,near[i]);
        for(unsigned j=i+1;j<sites.size();j++)
            near[j]=std::min(near[j],d2(sites[i],sites[j]));
    }
    double lo=0,hi=2;
    for(int t=0;t<20;t++) {
        double mid=(lo+hi)/2;
        Graph g;
        for(int i=0;i<62;i++) for(int j=0;j<62;j++)
            if(d2(sites[i],sites[j])>mid) g.edge[i]|=Mask(1)<<j;
        Mask cl[9]{};
        int ok=g.solve((Mask(1)<<62)-1,cl,0);
        if(ok<0) break;
        (ok?hi:lo)=mid;
    }
    return {std::sqrt(lo),std::sqrt(hi)};
}
static void row(int n,int m,double r) {
    N=n+1;
    auto bounds=finite(Lens(m,r,0));
    double raw=2,refined=2;
    int best=0;
    for(int f=0;f<18;f++) {
        auto a=estimate(Lens(m,r,f),refined);
        if(a[1]<refined-1e-12) {raw=a[0];refined=a[1];best=f;}
    }
    std::printf("%d %d %.6f finite %.6f..%.6f rays %.6f refined %.6f frame %d\n",
        n,m,r,bounds[0],bounds[1],std::sqrt(raw),std::sqrt(refined),best);
    std::fflush(stdout);
}
int main(int argc,char** argv) {
    if(argc==1) {
        row(5,0,.32);
        row(5,6,5./12);
    } else if(argv[1][0]=='5') {
        row(5,2,.25);
        for(int m=3;m<=6;m++) {
            double top=(m-1.)/(2*m);
            for(double r : {.2933,.31,.32,1./3,.35,.375,.385,.40,.405,.41,.415,5./12})
                if(r<=top) row(5,m,r);
        }
    } else {
        for(int n=6;n<=8;n++)
            for(double r : {.28,.2933,.31,.32,1./3}) row(n,3,r);
    }
}
