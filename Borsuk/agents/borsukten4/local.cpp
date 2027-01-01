// The clipping algorithm and meridian optimizers are shared with the denser W trial.
#include "../borsukweight4/analytic.cpp"
#include "../borsukweight4/outer.cpp"
namespace {
using namespace outer;
static V dif(const V& a,const V& b){return outer::delta(a,b);}
static double dist(const V& v){return outer::sq(v);}
struct Cone: Cell{
    double radius(const V& u)const{
        double r=R;
        for(int i=0;i<n;i++){
            double a=outer::dot(u,x[i]);
            if(r*r-2*r*a+dist(x[i])>1)r=a+std::sqrt(1+a*a-dist(x[i]));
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
        return outer::scale(p,std::min(1.,(r-1e-8)/t));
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
    int mask(const Fan& f)const{
        // Ten directions, one per pair; pair with disjoint indices gives a chord.
        int good=0;
        for(int j=0;j<5;j++)for(int k=0;k<j;k++){
            V a=outer::scale(dif(f[j],outer::scale(f[k],-1)), -std::sqrt(2./3.));
            if(radius(a)>std::sqrt(.3)+1e-8){
                int edge=(1<<j)|(1<<k);
                for(int l=0;l<j;l++)for(int m=0;m<l;m++)if(k!=l&&k!=m){
                    V b=outer::scale(dif(f[l],outer::scale(f[m],-1)),-std::sqrt(2./3.));
                    if(radius(b)>std::sqrt(.3)+1e-8)good|=31^(edge|(1<<l)|(1<<m));
                }
            }
        }
        return good;
    }
};
}
extern "C" int measure(int count,const outer::Fan* g,int n,const outer::V* pts,int stride,
        double radius,int depth,double* out){
    Cone c{{pts,n,depth,radius,{},{},{},5}};
    for(int i=0;i<count;i++){
        c.x=pts+stride*i;
        int rigid=c.mask(g[i]),yes=0,amb=0,steps=0;
        for(int j=0;j<5;j++){
            if(rigid&(1<<j)){yes++;continue;}
            int kind=c.classify(g[i],j);
            yes+=kind==1;
            amb+=kind==2;
            steps+=c.used-5;
        }
        out[i*4]=yes;out[i*4+1]=amb;out[i*4+2]=std::popcount(unsigned(rigid));out[i*4+3]=steps;
    }
    return 0;
}
extern "C" double supports(int kind,double mix,int n,const Vec* dirs,Vec* x){
    Body t(kind,mix);
    for(int i=0;i<n;i++)x[i]=t.point(dirs[i]);
    return t.resid;
}
extern "C" int getwitness(const outer::Fan* g,int n,const outer::V* pts,double radius,int depth,outer::V* out){
    Cone c{{pts,n,depth,radius,{},{},{},5}};
    int mask=0;
    for(int i=0;i<5;i++)if(c.classify(*g,i,out+2*i)==1)mask|=1<<i;
    return mask;
}
namespace {
struct Joint{
    static constexpr int limit=220;
    V buf[limit]{};
    Cone cell;
    const Fan& f;
    int nodes=0,base=0,best=0;
    std::array<V,10> first{},opt{};
    unsigned upper=0,seen=0;
    explicit Joint(const V* x0,int n0,const Fan& f0,double r,int depth):
        cell{{buf,n0,depth,r,{},{},{},5}},f(f0),base(n0){
        if(n0>limit-10)std::abort();
        std::copy(x0,x0+n0,buf);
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
            for(int i=0;i<n;i++)if(dist(dif(u,buf[i]))>1+2e-10)return false;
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
    void run(double* res,int budget){
        unsigned lo=0;
        for(int k=0;k<5;k++){
            int state=cell.classify(f,k,first.data()+2*k);
            if(state)upper|=1u<<k;
            if(state==1)lo|=1u<<k;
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
