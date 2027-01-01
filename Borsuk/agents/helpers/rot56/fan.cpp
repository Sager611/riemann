// Finite point-chord test. No bound on continuum cell diameters.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

constexpr int D=N_DIM, K=D+1, T=4, C=T+2*K;
using Point=std::array<double,D>;
using Frame=std::array<Point,K>;
using Row=std::array<double,C>;
using Scores=std::array<double,K>;
constexpr std::array<double,T> thresholds{.995,.999,.9999,.99999};
double dot(const Point& a,const Point& b){
    double s=0; for(int j=0;j<D;++j)s+=a[j]*b[j]; return s;
}
double d2(const Point& a,const Point& b){
    double s=0; for(int j=0;j<D;++j){double d=a[j]-b[j]; s+=d*d;} return s;
}

extern "C" int grow(int n,int core,int mode,int seed,double cap,const Point* in,int32_t* out){
    // borsukcomplete56/sample.cpp: radial directions and inward lattice rounding.
    constexpr int M=10000000;
    if(core>n || (core==0&&mode>=0) || (mode<0&&core!=n))return -1;
    std::mt19937 gen(seed);
    std::vector<Point> p(n);
    std::vector<double> s(n);
    std::copy_n(in,core,p.begin());
    for(int i=0;i<n;++i){
        Point& y=p[i];
        if(i>=core){
            for(double& z:y){
                double u=(gen()+.5)/4294967296.,v=(gen()+.5)/4294967296.;
                z=std::sqrt(-2*std::log(u))*std::cos(6.283185307179586*v);
            }
            if(mode==1&&(i-core)%4==0)for(int j=0;j<2;++j)y[(i+j)%D]=0;
            if(mode>=2&&i-core<64)for(int j=0;j<D;++j)y[j]=.12*y[j]-p[(i-core)%core][j];
            if(mode==3&&(i-core)%2)for(int j=0;j<D;++j)y[j]=-p[i-1][j];
            double norm=std::sqrt(dot(y,y));
            if(!(norm>0))return -2;
            for(double& z:y)z/=norm;
            double b=std::sqrt(cap)/M;
            for(int j=0;j<i;++j){
                double a=dot(y,p[j]);
                if(b*b-2*a*b+s[j]>1)b=a+std::sqrt(a*a+1-s[j]);
            }
            for(double& z:y)z*=b;
        }
        s[i]=dot(y,y);
        if(!(s[i]>0&&s[i]<=cap/(double(M)*M)+1e-10))return -3;
        for(int j=0;j<D;++j)out[i*D+j]=static_cast<int32_t>(std::llround((M-20)*y[j]));
    }
    return 0;
}

struct Edge{uint16_t i,j; unsigned char lev;};

extern "C" int fan(int n,const Point* x,int nf,const Frame* grid,int np,const int* prefix,
                    Row* out,double* checks,int* edges){
    if(n<=0||n>65535||nf<=0||np<=0||prefix[np-1]!=n)return -1;
    std::vector<Edge> pairs;
    int pre=0;
    double md=0, mr=0;
    std::array<int,T> counts{};
    for(int i=0;i<n;++i){
        mr=std::max(mr,dot(x[i],x[i]));
        for(int j=0;j<i;++j){
            double z=d2(x[i],x[j]); md=std::max(md,z);
            if(z<thresholds[0]*thresholds[0])continue;
            if(pairs.size()>=8000000)return -2;
            int lev=0;
            for(double t:thresholds)if(z>=t*t)++lev;
            for(int k=0;k<lev;++k)++counts[k];
            pairs.push_back({static_cast<uint16_t>(i),static_cast<uint16_t>(j),static_cast<unsigned char>(lev)});
        }
        if(i+1==prefix[pre]){
            checks[2*pre]=md; checks[2*pre+1]=mr;
            std::copy(counts.begin(),counts.end(),edges+T*pre++);
        }
    }
    std::vector<unsigned char> colour(n);
    for(int f=0;f<nf;++f){
        Scores h{},g{};
        h.fill(-std::numeric_limits<double>::infinity());
        g=h;
        int i=0;
        size_t e=0;
        std::array<unsigned,T> hit{};
        for(int p=0;p<np;++p){
            for(;i<prefix[p];++i){
                Scores d{};
                for(int k=0;k<K;++k){
                    d[k]=dot(grid[f][k],x[i]);
                    h[k]=std::max(h[k],d[k]); g[k]=std::max(g[k],-d[k]);
                }
                double best=*std::max_element(d.begin(),d.end());
                unsigned mask=0;
                for(int k=0;k<K;++k)if(d[k]==best)mask|=1u<<k;
                colour[i]=static_cast<unsigned char>(mask);
            }
            for(;e<pairs.size()&&pairs[e].i<i;++e){
                const Edge& a=pairs[e];
                unsigned m=colour[a.i]&colour[a.j];
                if(m & ~hit[a.lev-1])for(int k=0;k<a.lev;++k)hit[k]|=m;
            }
            Row& row=out[f*np+p];
            for(int k=0;k<T;++k)row[k]=std::popcount(hit[k]);
            for(int k=0;k<K;++k){row[T+k]=h[k];row[T+K+k]=g[k];}
        }
    }
    return 0;
}
