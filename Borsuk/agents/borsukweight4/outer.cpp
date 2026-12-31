// Numerical separation oracle for the sharp one-cell envelope.
// A timeout, near-degeneracy or ambiguous comparison counts as a possible bad cell.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <vector>
namespace outer {
using V=std::array<double,4>;
using Fan=std::array<V,5>;
using Mask=std::uint64_t;
struct Vertex {
    V p{};
    Mask lo=0,hi=0;
};
struct Plane{
    V dir{};
    double rhs=0;
    double gap=0;
};
static V delta(const V& a,const V& b){V x{};for(int j=0;j<4;j++)x[j]=a[j]-b[j];return x;}
static double dot(const V& a,const V& b){double s=0;for(int j=0;j<4;j++)s+=a[j]*b[j];return s;}
static double sq(const V& a){return dot(a,a);}
static V scale(const V& x,double k){V y{};for(int i=0;i<4;i++)y[i]=k*x[i];return y;}
struct Cell{
    const V* x;
    int n,depth;
    double R;
    std::vector<Vertex> poly,tmp;
    std::vector<double> gap;
    int used=0;
    void start(const Fan& g,int c){
        poly.clear();
        used=5;
        poly.push_back({{},15,0});
        int j=0;
        for(int i=0;i<5;i++)if(i!=c){
            poly.push_back({scale(g[i],-4*(R+1e-8)),31u^(1u<<j),0});
            j++;
        }
    }
    bool clip(const Plane& h){
        gap.clear();tmp.clear();
        if(used>=128||poly.empty()||poly.size()>380)return false;
        // Move the entire plane outwards past any almost-incidences.
        double cut=h.rhs+1e-9;
        for(int rep=0;rep<6;rep++){
            bool clear=true;
            for(const auto& v:poly)if(std::abs(dot(v.p,h.dir)-cut)<1e-10){
                cut+=3e-10;clear=false;
            }
            if(clear)break;
            if(rep==5)return false;
        }
        for(const auto& v:poly){
            double s=dot(v.p,h.dir)-cut;
            if(s<0)tmp.push_back(v);
            gap.push_back(s);
        }
        if(tmp.empty()||tmp.size()==poly.size())return false;
        int e=0,rem=0;
        for(size_t i=0;i<poly.size();i++)if(gap[i]>0){
            int d=0;
            rem++;
            for(size_t j=0;j<poly.size();j++)if(i!=j){
                const auto& a=poly[i];const auto& b=poly[j];
                Mask u=a.lo&b.lo,w=a.hi&b.hi;
                if(std::popcount(u)+std::popcount(w)!=3)continue;
                d++;
                if(gap[j]>0)continue;
                V q{};
                for(int l=0;l<4;l++)q[l]=(b.p[l]*gap[i]-a.p[l]*gap[j])/(gap[i]-gap[j]);
                if(used<64)u|=Mask(1)<<used;else w|=Mask(1)<<(used-64);
                tmp.push_back({q,u,w});
                e++;
            }
            if(d!=4)return false;
        }
        if(e<4||rem==0)return false;
        poly.swap(tmp);
        used++;
        return true;
    }
    Plane separate(const V& v)const{
        double R2=sq(v),r=std::sqrt(R2);
        Plane h;
        if(r>R+1e-8)h={scale(v,1/r),R,r-R};
        double best=(1+h.gap)*(1+h.gap);
        int hit=-1;
        for(int i=0;i<n;i++){
            double d=sq(delta(v,x[i]));
            if(d>best){best=d;hit=i;}
            if((i==63||i==255)&&best>1.18)break;
        }
        if(hit>=0){
            double d=std::sqrt(best);
            V a=scale(delta(v,x[hit]),1/d);
            h={a,1+dot(a,x[hit]),d-1};
        }
        return h;
    }
    int solve(){
        while(used<depth+5){
            double best=1-2e-8;
            size_t a=0,b=0;
            for(size_t i=1;i<poly.size();i++)for(size_t j=0;j<i;j++){
                double v=sq(delta(poly[i].p,poly[j].p));
                if(v>best){a=i;b=j;best=v;}
            }
            if(a==b)return 0;
            Plane p=separate(poly[a].p),q=separate(poly[b].p);
            if(q.gap>p.gap)std::swap(p,q);
            if(p.gap<=1e-8)return 1;
            if(!clip(p))return 2;
            if(q.gap>=.75*p.gap&&q.gap>1e-8&&used<depth+5)clip(q);
        }
        return 2;
    }
};
}
extern "C" int boundcells(int n,const outer::V* x,int m,const outer::Fan* g,double* out,double R,int depth){
    outer::Cell z{x,n,depth,R,{},{},{},5};
    for(int i=0;i<m;i++){
        int maybe=0,amb=0,cost=0,worst=0;
        for(int j=0;j<5;j++){
            z.start(g[i],j);
            int k=z.solve();
            maybe+=k>0;amb+=k>1;cost+=z.used-5;worst=std::max(worst,z.used-5);
        }
        out[4*i]=maybe;out[4*i+1]=amb;out[4*i+2]=cost;out[4*i+3]=worst;
    }
    return 0;
}
