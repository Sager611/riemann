// Polytope clipping shared with the denser W trial.
#include "outer.cpp"
namespace {
using namespace outer;
static V dif(const V& a,const V& b){return outer::delta(a,b);}
static double dist(const V& v){return outer::sq(v);}
struct Cone: Cell{
    const double* br=nullptr;
    const V* ax=nullptr;
    const double* range=nullptr;
    int slab=0, prefix=0;
    V worst(int i,V a)const{
        if(i>=prefix)return x[i];
        double e=br[i];
        if(e<=0)return x[i];
        V d=ax[i/2];
        double ad=outer::dot(a,d), norm=std::sqrt(dist(a));
        double lo=std::max(-e,range[2*i]), hi=std::min(e,range[2*i+1]);
        if(lo>hi){lo=-e;hi=e;}
        double t=std::clamp(norm?e*ad/norm:0.,lo,hi);
        V w=dif(a,outer::scale(d,ad)), b=x[i];
        double s=dist(w);
        if(s<1e-28){
            w={}; w[std::abs(d[0])<.9?0:1]=1;
            w=dif(w,outer::scale(d,outer::dot(w,d)));
            s=dist(w);
        }
        double f=std::sqrt(std::max(0.,e*e-t*t)/s);
        for(int k=0;k<4;k++)b[k]+=t*d[k]+f*w[k];
        return b;
    }
    double excess(const V& v,int i)const{
        if(slab==1)return dist(dif(v,worst(i,dif(x[i],v))))-1.;
        double t=br?br[i]*br[i]:1.;
        return dist(dif(v,x[i]))-t;
    }
    Plane separate(const V& v)const{
        if(!br)return Cell::separate(v);
        double r=std::sqrt(dist(v));
        Plane h;
        if(r>R+1e-8)h={outer::scale(v,1/r),R,r-R};
        for(int i=0;i<n;i++){
            V y=dif(v,x[i]);
            if(!slab){
                double s=dist(y);
                if(s>(br[i]+h.gap)*(br[i]+h.gap)){
                    double b=std::sqrt(s);
                    V a=outer::scale(y,1/b);
                    h={a,br[i]+outer::dot(a,x[i]),b-br[i]};
                }
            }else if(slab==1){
                V z=worst(i,outer::scale(y,-1));
                V w=dif(v,z);
                double b=std::sqrt(dist(w));
                if(b>1+h.gap){
                    V a=outer::scale(w,1/b);
                    h={a,1+outer::dot(a,z),b-1};
                }
            }else{
                double b=std::sqrt(dist(y));
                if(b<=1+h.gap)continue;
                V a=outer::scale(y,1/b),z=worst(i,a);
                double rhs=1+outer::dot(a,z);
                double gap=outer::dot(a,v)-rhs;
                if(gap>h.gap)h={a,rhs,gap};
            }
        }
        return h;
    }
    double radius(const V& u)const{
        double r=R;
        for(int i=0;i<n;i++){
            int tries=slab==1?4:1;
            for(int j=0;j<tries;j++){
                V z=slab==1?worst(i,dif(x[i],outer::scale(u,r))):x[i];
                double a=outer::dot(u,z);
                double b=slab?1.:(br?br[i]*br[i]:1.);
                if(r*r-2*r*a+dist(z)<=b+1e-14)break;
                r=a+std::sqrt(std::max(0.,b+a*a-dist(z)));
            }
        }
        return r;
    }
    V feasible(const V& v,const Fan& f,int c)const{
        // Project to nonnegative generator coordinates, then clip radially.
        V p{};
        for(int j=0;j<5;j++)if(j!=c){
            double s=.8*std::max(0.,outer::dot(v,dif(f[c],f[j])));
            for(int k=0;k<4;k++)p[k]-=s*f[j][k];
        }
        double t=std::sqrt(dist(p));
        if(t<1e-8)return {};
        double r=radius(outer::scale(p,1/t));
        return outer::scale(p,std::clamp((r-1e-8)/t,0.,1.));
    }
    int classify(const Fan& f,int c,V* witness=nullptr){
        start(f,c);
        while(used<depth+5){
            double best=1-2e-8;
            size_t a=0,b=0;
            for(size_t i=1;i<poly.size();i++)for(size_t j=0;j<i;j++){
                double v=dist(dif(poly[i].p,poly[j].p));
                if(v>best){a=i;b=j;best=v;}
            }
            if(a==b)return 0;
            V va=poly[a].p,vb=poly[b].p;
            V p1=feasible(va,f,c),p2=feasible(vb,f,c);
            if(dist(dif(p1,p2))>1+1e-8){
                if(witness){witness[0]=p1;witness[1]=p2;}
                return 1;
            }
            Plane p=separate(va),q=separate(vb);
            if(q.gap>p.gap)std::swap(p,q);
            if(p.gap<=1e-8||!clip(p))return 2;
            if(q.gap>=.75*p.gap&&q.gap>1e-8&&used<depth+5)clip(q);
        }
        return 2;
    }
};
struct Joint{
    static constexpr int limit=220;
    V buf[limit]{};
    double br[limit]{};
    Cone cell;
    const Fan& f;
    int nodes=0,base=0,best=0;
    std::array<V,10> first{},opt{};
    unsigned upper=0,seen=0;
    explicit Joint(const V* x0,int n0,const Fan& f0,double r,int depth,const double* b=nullptr,
            int slab=0,const V* a=nullptr,const double* ra=nullptr):
        cell{{buf,n0,depth,r,{},{},{},5}},f(f0),base(n0){
        if(n0>limit-10)std::abort();
        std::copy(x0,x0+n0,buf);
        if(b){
            std::fill(br,br+limit,1.);
            std::copy(b,b+n0,br);
            cell.br=br;
            cell.slab=slab;
            cell.prefix=n0;
            cell.ax=a;
            cell.range=ra;
        }
    }
    bool install(V p,V q,int k,int n,int mode){
        double d=std::sqrt(dist(dif(p,q)));
        if(d<=1)return false;
        V a=p,b=q;
        double t=(1-1/d)*(mode==1?.001:mode==2?.999:.5);
        for(int i=0;i<4;i++){a[i]+=t*(q[i]-p[i]);b[i]=a[i]+(q[i]-p[i])/d;}
        for(auto& u:{a,b}){
            if(dist(u)>cell.R*cell.R+2e-10)return false;
            for(int j=0;j<5;j++)if(outer::dot(u,dif(f[k],f[j]))< -1e-10)return false;
            for(int i=0;i<n;i++)if(cell.excess(u,i)>2e-10)return false;
        }
        buf[n]=a;buf[n+1]=b;return true;
    }
    void commit(int n,unsigned mask){
        int count=(n-base)/2;
        if(best<count){
            best=count;
            std::copy(buf+base,buf+n,opt.begin());
            seen=mask;
        }
    }
    void dfs(unsigned mask,int n,int mode,int maxnodes){
        unsigned rest=upper&~mask;
        if(!rest||best==std::popcount(upper))return;
        for(int i=0;i<5;i++){
            int k=mode==2?4-i:i;
            if(!(rest&(1u<<k)))continue;
            if(nodes++>=maxnodes)return;
            V p=first[2*k],q=first[2*k+1];
            if(!install(p,q,k,n,mode)){
                cell.n=n;
                V w[2]{};
                if(cell.classify(f,k,w)!=1||!install(w[0],w[1],k,n,mode))continue;
            }
            unsigned now=mask|(1u<<k);
            commit(n+2,now);
            dfs(now,n+2,mode,maxnodes);
            if(best==std::popcount(upper))break;
        }
    }
    void run(double* res,int budget,V* unary=nullptr){
        unsigned lo=0;
        for(int k=0;k<5;k++){
            int state=cell.classify(f,k,first.data()+2*k);
            if(state==1 && cell.br)for(int j=0;j<2;j++)for(int i=0;i<base;i++)
                if(cell.excess(first[2*k+j],i)>2e-10)state=2;
            if(state)upper|=1u<<k;
            if(state==1){
                lo|=1u<<k;
                if(unary){unary[2*k]=first[2*k];unary[2*k+1]=first[2*k+1];}
            }
        }
        for(int mode=0;mode<3&&best<std::popcount(upper);mode++){
            nodes=0;
            dfs(0,base,mode,budget);
        }
        res[0]=std::popcount(lo);
        res[1]=std::popcount(upper);
        res[2]=best;
        res[3]=seen;
        for(int j=0;j<2*best;j++)for(int k=0;k<4;k++)res[4+4*j+k]=opt[j][k];
    }
};
}
extern "C" int joint(int count,const outer::Fan* g,int n,const outer::V* pts,int stride,
        double radius,int depth,int budget,double* out){
    for(int i=0;i<count;i++){
        Joint c(pts+stride*i,n,g[i],radius,depth);
        c.run(out+44*i,budget);
    }
    return 0;
}

extern "C" int robust(int count,const outer::Fan* g,int n,const outer::V* pts,const double* radii,

        double radius,int depth,int budget,double* out){

    for(int i=0;i<count;i++){

        Joint c(pts+n*i,n,g[i],radius,depth,radii+n*i);

        c.run(out+44*i,budget);

    }

    return 0;

}
extern "C" int lenscount(int count,const outer::Fan* g,int n,const outer::V* pts,const double* es,
        const outer::V* d,const double* range,double radius,int depth,int budget,int mode,double* out,
        outer::V* unary){
    for(int i=0;i<count;i++){
        Joint c(pts+n*i,n,g[i],radius,depth,es+n*i,mode,d+(n/2)*i,range+2*n*i);
        c.run(out+44*i,budget,unary?unary+10*i:nullptr);
    }
    return 0;
}
