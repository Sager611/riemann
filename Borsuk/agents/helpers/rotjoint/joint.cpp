// Numerical only. Run from repository root; fixed fan and Haar-distributed axis.
#include "../../borsukweight4/outer.cpp"
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <random>

using namespace outer;
using P=std::array<double,2>;
constexpr double pi=std::numbers::pi_v<double>;
struct Disk {double a,s,r;}; // centre (a,-s), radius r
using D=std::vector<Disk>;
struct Params {double r,a,l;};
static D rings(Params p){
    double R=std::sqrt(p.r),th=p.r==1./3?pi/3:std::asin(.5/R),g=std::max(0.,3*th-pi);
    double phi=p.a*g,beta=pi-2*th+(p.a+(1-p.a)*p.l)*g;
    return {{0,0,R},{R*std::cos(phi),R*std::sin(phi),1},
             {-R*std::cos(beta),R*std::sin(beta),1}};
}
struct Geo {
    D d;
    std::vector<P> corners;
    explicit Geo(D disks):d(disks){
        for(const auto& e:d){
            double t=std::sqrt(std::max(0.,e.r*e.r-e.s*e.s));
            admit({e.a-t,0});admit({e.a+t,0});
        }
        for(size_t i=1;i<d.size();i++) for(size_t j=0;j<i;j++){
            auto e=d[i],f=d[j];
            double a=f.a-e.a,s=e.s-f.s,t=std::hypot(a,s);
            double u=(e.r*e.r-f.r*f.r+t*t)/(2*t),v=e.r*e.r-u*u;
            if(v<0)continue;
            double w=std::sqrt(v);
            for(double sign:{-1.,1.})
                admit({e.a+(u*a-sign*w*s)/t,-e.s+(u*s+sign*w*a)/t});
        }
    }
    void admit(P p){
        if(p[1]<-1e-10)return;
        for(auto e:d)if(std::hypot(p[0]-e.a,p[1]+e.s)>e.r+1e-10)return;
        corners.push_back(p);
    }
    P maximizer(double c)const{
        double s=std::sqrt(std::max(0.,1-c*c)),h=0;
        P at{};
        for(P p:corners){
            const double v=c*p[0]+s*p[1];
            if(v>h){h=v;at=p;}
        }
        for(auto e:d){
            P p{e.a+e.r*c,-e.s+e.r*s};
            if(p[1]<-1e-10 || c*p[0]+s*p[1]<=h)continue;
            bool ok=true;
            for(auto f:d)if(std::hypot(p[0]-f.a,p[1]+f.s)>f.r+1e-10){ok=false;break;}
            if(ok){h=c*p[0]+s*p[1];at=p;}
        }
        return at;
    }
    double support(double c)const{
        const P x=maximizer(c);
        return c*x[0]+std::sqrt(std::max(0.,1-c*c))*x[1]+1e-9;
    }
};
// At lambda=0 the opposite-azimuth contact distance is 1. Sample mandatory
// opposite support points from the positive cone of radial and chord normals.
static D patches(Params p,int steps){
    D d=rings(p);
    for(int i=1;i<=2;i++){
        const Disk x=d[i],y=d[3-i];
        for(int k=0;k<=(p.l==0?steps:0);k++){
            const double t=double(k)/steps;
            const double a=(1-t)*x.a/d[0].r+t*(x.a-y.a);
            const double s=(1-t)*x.s/d[0].r+t*(x.s+y.s);
            const double n=std::hypot(a,s);
            Disk e{x.a-a/n,std::abs(x.s-s/n),1};
            const bool duplicate=std::any_of(d.begin(),d.end(),[&](Disk f){
                return std::abs(e.a-f.a)+std::abs(e.s-f.s)<1e-12 && f.r==1;
            });
            if(!duplicate)d.push_back(e);
        }
    }
    return d;
}
static V add(const V& x,const V& y){return delta(x,scale(y,-1));}
struct Test:Cell{
    const Geo* geo=nullptr;
    V q{};
    double radius(const V& u)const{
        double a=std::clamp(dot(u,q),-1.,1.),s=std::sqrt(std::max(0.,1-a*a)),r=R;
        for(size_t j=1;j<geo->d.size();j++){
            auto e=geo->d[j];double b=a*e.a-s*e.s;
            r=std::min(r,b+std::sqrt(b*b+e.r*e.r-e.a*e.a-e.s*e.s));
        }
        return r;
    }
    V ray(const V& p,double limit)const{
        double t=std::sqrt(sq(p));
        if(t<1e-10)return {};
        double r=radius(scale(p,1/t))-1e-9;
        return scale(p,std::min(limit,r)/t);
    }
    V feasible(const V& v,const Fan& f,int c)const{
        V p{};
        for(int j=0;j<5;j++)if(j!=c)p=delta(p,scale(f[j],.8*std::max(0.,dot(v,delta(f[c],f[j])))));
        return ray(p,std::sqrt(sq(p)));
    }
    Plane separate(const V& v)const{
        double r=std::sqrt(sq(v)),a=dot(v,q);
        V w=delta(v,scale(q,a));double s=std::sqrt(sq(w));
        Plane h;
        if(r>R+1e-9)h={scale(v,1/r),R,r-R};
        for(int j=1;j<3;j++){
            auto e=geo->d[j];double z=std::hypot(a-e.a,s+e.s);
            if(z-e.r<=h.gap)continue;
            // For an axial vertex choose any unit vector in the transverse space.
            V u=w;double n=s;
            if(n<1e-14){
                V vk{};int k=0;
                for(int l=1;l<4;l++)if(std::abs(q[l])<std::abs(q[k]))k=l;
                vk[k]=1;u=delta(vk,scale(q,q[k]));n=std::sqrt(sq(u));
            }
            V x=delta(scale(q,e.a),scale(u,e.s/n));
            V b=scale(delta(v,x),1/std::sqrt(sq(delta(v,x))));
            h={b,e.r+dot(b,x),z-e.r};
        }
        return h;
    }
    int classify(const Fan& f,int c){
        std::array<int,4> js{};int k=0;
        for(int j=0;j<5;j++)if(j!=c)js[k++]=j;
        for(int j=1;j<4;j++){
            V a=ray(scale(add(f[js[0]],f[js[j]]),-1),R);
            V b=ray(scale(add(f[js[1+j%3]],f[js[1+(j+1)%3]]),-1),R);
            if(sq(delta(a,b))>1+1e-8)return 1;
        }
        start(f,c);
        while(used<depth+5){
            double best=1-2e-8;
            size_t a=0,b=0;
            for(size_t i=1;i<poly.size();i++)for(size_t j=0;j<i;j++){
                double v=sq(delta(poly[i].p,poly[j].p));
                if(v>best){a=i;b=j;best=v;}
            }
            if(a==b)return 0;
            V va=poly[a].p,vb=poly[b].p;
            if(sq(delta(feasible(va,f,c),feasible(vb,f,c)))>1+1e-8)return 1;
            Plane p=separate(va),r=separate(vb);
            if(r.gap>p.gap)std::swap(p,r);
            if(p.gap<=1e-8||!clip(p))return 2;
            if(r.gap>=.75*p.gap&&r.gap>1e-8&&used<depth+5)clip(r);
        }
        return 2;
    }
};
#include "compatible.hpp"
struct Stat {
    double sum=0,sqsum=0;int n=0;
    void add(double x){sum+=x;sqsum+=x*x;n++;}
    double mean()const{return sum/n;}
    double se()const{return std::sqrt(std::max(0.,sqsum-sum*sum/n)/(n*(n-1.)));}
};
static double weight(double sum,double min){return std::exp(std::clamp(20*(sum-2.5)+40*(min-.45)-1,-std::log(20.),std::log(20.)));}
static double score(int u,double low,double high){return u==0?-low:(u-1)*high;}
// Orthogonal projection to span(q,u) commutes with the shift by u and
// contracts transverse radius. Maximise u.z over D intersect (D+u) there.
static double shifted(const Geo& geo,double a,double b){
    std::vector<Disk> disk;
    for(const Disk e:geo.d)for(double s:{-e.s,e.s}){
        if(s==0 && std::signbit(s))continue;
        disk.push_back({e.a,s,e.r});
        disk.push_back({e.a+a,s+b,e.r});
    }
    double h=-2;
    auto admit=[&](double x,double y){
        const double v=a*x+b*y;
        if(v<=h)return;
        for(Disk e:disk)if(std::hypot(x-e.a,y-e.s)>e.r+1e-10)return;
        h=v;
    };
    for(size_t i=0;i<disk.size();i++){
        const Disk e=disk[i];
        admit(e.a+e.r*a,e.s+e.r*b);
        for(size_t j=0;j<i;j++){
            const Disk f=disk[j];
            const double x=f.a-e.a,y=f.s-e.s,t=std::hypot(x,y);
            if(t<1e-12)continue;
            const double u=(e.r*e.r-f.r*f.r+t*t)/(2*t),v=e.r*e.r-u*u;
            if(v< -1e-12)continue;
            const double w=std::sqrt(std::max(0.,v));
            for(double sign:{-1.,1.})admit(e.a+(u*x-sign*w*y)/t,e.s+(u*y+sign*w*x)/t);
        }
    }
    return h<-1?geo.support(a):std::min(geo.support(a),h+1e-8);
}
struct Core {
    const Geo& geo;
    std::vector<double> h;
    double step;
    Core(const Geo& g,int mesh):geo(g),step(pi/mesh){
        for(int i=0;i<=mesh;i++)h.push_back(shifted(g,std::cos(i*step),std::sin(i*step)));
    }
    double support(double c)const{
        const double angle=std::acos(c);
        const size_t j=std::min(size_t(angle/step),h.size()-2);
        // Positive conic interpolation of the two enclosing unit normals.
        return std::min(geo.support(c),
             (h[j]*std::sin((j+1)*step-angle)+h[j+1]*std::sin(angle-j*step))/std::sin(step));
    }
};
#include "supports.hpp"
struct One { double upper,lo,hi; int u,mask; bool bad; };
static One one(Test& test,const Fan& f,const V& q,const Core* core=nullptr,int known=-1){
    test.q=q;
    int u=0,mask=0;
    double sp=0,sm=0,mp=1,mm=1;bool fail=false;
    for(int i=0;i<5;i++){
        if(known<0 && test.classify(f,i)!=0){u++;mask|=1<<i;}
        double c=std::clamp(dot(f[i],q),-1.,1.);
        const double hi=core?core->support(c):test.geo->support(c);
        const double lo=1-(core?core->support(-c):test.geo->support(-c));
        fail|=lo>hi+1e-8;
        sp+=hi;mp=std::min(mp,hi);sm+=lo;mm=std::min(mm,lo);
    }
    const double hi=weight(sp,mp),lo=weight(sm,mm);
    if(known>=0)u=known;
    return {score(u,lo,hi),lo,hi,u,mask,fail};
}
static Test tester(const Geo& geo,int depth){
    Test test;test.geo=&geo;test.R=geo.d[0].r;test.depth=depth;return test;
}
static std::pair<One,One> evaluate(Test& a,Test& b,const Core& core,const Fan& f,
                               const V& q,int mode,int mesh,int tight,double merge){
    const Geo& outer=*a.geo;
        const One x=one(a,f,q);
        One y=mesh>2?one(a,f,q,&core,x.u):mode>=2?x:one(b,f,q);
        if(mode==2){
            y.u=clique(a,f,x.mask,tight,merge,8);
            y.upper=score(y.u,y.lo,y.hi);
        }
        if(mode==3){
            y=x;
            if(x.u>1)y.hi=std::min(x.hi,expclip(20*upper_objective(outer,f,q,false,tight)-69));
            if(x.u==0)y.lo=std::max(x.lo,expclip(71-20*upper_objective(outer,f,q,true,tight)));
            y.upper=score(y.u,y.lo,y.hi);
        }
        if(mode==4&&x.u>1){
            y.hi=std::min(x.hi,conditioned(a,f,x.mask,tight,merge,x.hi)/(x.u-1));
            y.upper=score(y.u,y.lo,y.hi);
        }
    return {x,y};
}
static void row(Params p,const Fan& f,const std::vector<V>& qs,int depth,int steps,int mode,int mesh,int tight,double merge){
    const Geo outer(rings(p)),patch(patches(p,steps));
    const Core core(outer,mesh);
    Test a=tester(outer,depth),b=tester(patch,depth);
    Stat base,patchOnly,mixed,ub,shift,weightShift,countShift;
    int bad=0,baselineBetter=0,reduced=0;
    for(const V& q:qs){
        const auto [x,y]=evaluate(a,b,core,f,q,mode,mesh,tight,merge);
        if(mode==1){ub.add(y.upper);bad+=y.bad;continue;}
        const int u=std::min(x.u,y.u);
        const double wo=score(x.u,y.lo,y.hi),bound=score(u,y.lo,y.hi);
        bad+=x.bad||y.bad;
        base.add(x.upper);patchOnly.add(y.upper);mixed.add(wo);ub.add(bound);
        shift.add(bound-x.upper);weightShift.add(wo-x.upper);countShift.add(bound-wo);
        baselineBetter+=x.u<y.u;reduced+=y.u<x.u;
    }
    std::printf("%.8f %.4f %.4f %zu %d %d %zu %.7f %.7f %.7f %.7f %.7f %.7f %.7f %.7f %.7f %.7f %d %d %d\n",
         p.r,p.a,p.l,qs.size(),depth,steps,patch.d.size(),base.mean(),base.se(),patchOnly.mean(),mixed.mean(),
         ub.mean(),ub.se(),shift.mean(),shift.se(),weightShift.mean(),countShift.mean(),bad,baselineBetter,reduced);
    std::fflush(stdout);
}
static void grid(Params p,const Fan& f,std::mt19937_64& rng,int n,int reps,int depth,
                 int steps,int mode,int mesh,int tight,double merge){
    const Geo outer(rings(p)),patch(patches(p,steps));
    const Core core(outer,mesh);
    Test a=tester(outer,depth),b=tester(patch,depth);
    std::uniform_real_distribution<double> unif;
    const double norm=std::sqrt(5.)*pi*pi/10;
    std::puts("rep axes base upper diff rho_norm bad_width");
    Stat base,upper,diff;
    for(int rep=0;rep<reps;rep++){
        double xsum=0,ysum=0,wsum=0;
        int nbad=0,naxes=0;
        for(int i=0;i<n;i++)for(int j=i;j<n;j++)for(int k=j;k<n;k++){
            std::array<double,3> t{(i+unif(rng))/n,(j+unif(rng))/n,(k+unif(rng))/n};
            std::sort(t.begin(),t.end());
            std::array<double,5> s{0,t[0],t[1],t[2],1};
            const double avg=(1+t[0]+t[1]+t[2])/5;
            V z{};
            double zz=0;
            for(int l=0;l<5;l++){s[l]-=avg;z=add(z,scale(f[l],s[l]));zz+=s[l]*s[l];}
            const V q=scale(z,1/std::sqrt(sq(z)));
            const int mult=i==k?1:(i==j||j==k)?3:6;
            const double w=mult/(zz*zz*n*n*n*norm);
            const auto [x,y]=evaluate(a,b,core,f,q,mode,mesh,tight,merge);
            xsum+=w*x.upper;ysum+=w*std::min(y.upper,score(std::min(x.u,y.u),y.lo,y.hi));
            wsum+=w;nbad+=x.bad||y.bad;naxes++;
        }
        base.add(xsum);upper.add(ysum);diff.add(ysum-xsum);
        std::printf("%d %d %.8f %.8f %.8f %.8f %d\n",rep,naxes,xsum,ysum,ysum-xsum,wsum,nbad);std::fflush(stdout);
    }
    std::printf("summary %d %.8f %.8f %.8f %.8f %.8f %.8f\n",reps,
                base.mean(),base.se(),upper.mean(),upper.se(),diff.mean(),diff.se());
}
int main(int argc,char** argv){
    int n=argc>1?std::atoi(argv[1]):512,depth=argc>2?std::atoi(argv[2]):85,mode=argc>3?std::atoi(argv[3]):0;
    unsigned long seed=argc>4?std::strtoul(argv[4],nullptr,10):43169;
    if(n<2||depth<1||depth>120)return 2;
    Fan f{};
    for(int k=0;k<4;k++){
        double s=std::sqrt(1.25/((k+1.)*(k+2.)));
        for(int i=0;i<=k;i++)f[i][k]=s;
        f[k+1][k]=-(k+1)*s;
    }
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> gauss;
    std::vector<V> qs;
    for(int i=0;i<n;i++){
        V q{};for(double& x:q)x=gauss(rng);
        qs.push_back(scale(q,1/std::sqrt(sq(q))));
    }
    const int steps=argc>5?std::atoi(argv[5]):4;
    if(steps<1||steps>24)return 2;
    const double r=argc>6?std::atof(argv[6]):.314;
    const double a=argc>7?std::atof(argv[7]):0.;
    const double l=argc>8?std::atof(argv[8]):0.;
    const int mesh=argc>9?std::atoi(argv[9]):2;
    if(mesh<2||mesh>2048)return 2;
    const int tight=argc>10?std::atoi(argv[10]):40;
    const double merge=argc>11?std::atof(argv[11]):.995;
    if(tight<0||tight>115||merge<0||merge>1)return 2;
    const int strata=argc>12?std::atoi(argv[12]):0;
    if(strata>0){
        rng.seed(seed);
        grid({r,a,l},f,rng,strata,n,depth,steps,mode,mesh,tight,merge);
    }else{
        std::puts("r alpha lambda N depth steps disks base SEbase patch_only weight_only upper SEupper diff SEdiff weight_diff count_diff bad baseBetter reduced");
        row({r,a,l},f,qs,depth,steps,mode,mesh,tight,merge);
    }
}
