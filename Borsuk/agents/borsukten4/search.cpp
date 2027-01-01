// Finder only. Output is checked separately in verify.cpp.
#include "../borsukweight4/outer.cpp"
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <cstdint>
namespace search{
using A=std::array<double,5>;
using S=std::array<A,4>;
using X=std::array<A,10>;
using P=std::array<A,2>;
static double dot(const A&a,const A&b){double z=0;for(int i=0;i<5;i++)z+=a[i]*b[i];return z;}
static A add(A a,double t,const A&b){for(int i=0;i<5;i++)a[i]+=t*b[i];return a;}
static A mul(A a,double t){for(double& y:a)y*=t;return a;}
static A proj(A a){double s=0;for(double v:a)s+=v;for(double& v:a)v-=s/5;return a;}
static A unit(A a){return mul(a,1/std::sqrt(dot(a,a)));}
static A basis(int j){A a{};a[j]=1;return unit(proj(a));}
static double mix=1;
static X support(const A& q){
    X x{};
    for(int i=0;i<5;i++){
        A p=basis(i);
        if(dot(q,p)<0)p=mul(p,-1);
        double t=dot(p,q);
        A z=t*t>=.75?mul(q,1/std::sqrt(3)):
            add(add(p,-1/std::sqrt(12),q),-.5,unit(add(p,-t,q)));
        z=add(mul(z,mix),.5*(1-mix),p);
        x[2*i]=z;x[2*i+1]=add(z,-1,p);
    }
    return x;
}
using outer::V;
static V into(A a){
    V t{};
    for(int i=0;i<4;i++){
        double d=0;
        for(int j=0;j<=i;j++)d+=a[j];
        t[i]=(d-(i+1)*a[i+1])/std::sqrt((i+1.)*(i+2));
    }
    return t;
}
static outer::Fan frame(){
    outer::Fan f{};
    for(int i=0;i<5;i++)f[i]=into(basis(i));
    return f;
}
static const outer::Fan f=frame();
static A out(V v){
    A x{};
    for(int i=0;i<5;i++)x[i]=outer::dot(v,f[i])*std::sqrt(.8);
    return x;
}
struct Hunt:outer::Cell{
    double size=1;
    outer::Plane cut(V v)const{
        double r=std::sqrt(outer::sq(v));
        outer::Plane h{};
        if(r>R+1e-8)h={outer::scale(v,1/r),R,r-R};
        double best=(size+h.gap)*(size+h.gap);
        int hit=-1;
        for(int i=0;i<n;i++){
            double d=outer::sq(outer::delta(v,x[i]));
            if(d>best){best=d;hit=i;}
        }
        if(hit>=0){
            double d=std::sqrt(best);
            V a=outer::scale(outer::delta(v,x[hit]),1/d);
            h={a,size+outer::dot(a,x[hit]),d-size};
        }
        return h;
    }
    V feasible(V v,int label){
        A a=out(v);
        for(double& h:a)h=std::min(h,a[label]);
        v=into(proj(a));
        double l=std::sqrt(outer::sq(v));
        if(l<1e-8)return {};
        V e=outer::scale(v,1/l);
        double r=R;
        for(int i=0;i<n;i++){
            double b=outer::dot(e,x[i]);
            double c=outer::sq(x[i])-size*size;
            if(r*r-2*r*b+c>0)r=b+std::sqrt(b*b-c);
        }
        return outer::scale(e,r);
    }
    bool find(int k,P& w){
        start(f,k);
        for(int rep=0;rep<depth;rep++){
            double best=1.0000002;size_t a=0,b=0;
            for(size_t i=1;i<poly.size();i++)for(size_t j=0;j<i;j++){
                double v=outer::sq(outer::delta(poly[i].p,poly[j].p));
                if(v>best){a=i;b=j;best=v;}
            }
            if(a==b)return false;
            V av=poly[a].p,bv=poly[b].p;
            V u=feasible(av,k),v=feasible(bv,k);
            if(outer::sq(outer::delta(u,v))>1.0000002){w={out(u),out(v)};return true;}
            outer::Plane p=cut(av),q=cut(bv);
            if(q.gap>p.gap)std::swap(p,q);
            if(!clip(p))return false;
            if(q.gap>.65*p.gap)clip(q);
        }
        return false;
    }
};
static std::uint64_t nodes=0,hits=0,dead=0,joint=0;
static double mass=0,lost=0,reward=0;
static FILE* file=nullptr;
static void record(const P& w,int k){
    if(!file)return;
    std::fputc(k,file);
    for(const auto& v:w)for(int j=0;j<5;j++)if(j!=k){
        std::int32_t q=std::lround((v[k]-v[j])*1000000000.);
        std::fwrite(&q,4,1,file);
    }
}
static void run(const S& s,int depth,int stop){
    nodes++;
    A q{};
    for(const auto& v:s)q=add(q,.25,v);
    q=unit(proj(q));
    double cs=1,lower=2,upper=0;
    int a=-1,b=-1;
    double longest=0;
    for(int i=0;i<4;i++){
        A t=proj(s[i]),v=unit(t);
        upper=std::max(upper,dot(t,t));
        lower=std::min(lower,dot(t,q));
        cs=std::min(cs,dot(q,v));
        for(int j=0;j<i;j++){
            A z=add(s[i],-1,s[j]);
            if(dot(z,z)>longest){a=i;b=j;longest=dot(z,z);}
        }
    }
    double dv=std::ldexp(1.,-depth),upperMass=dv/std::pow(lower,4),lowerMass=dv/(upper*upper);
    X x=support(q);
    std::array<V,10> dirs{};
    for(int i=0;i<10;i++)dirs[i]=into(x[i]);
    double r=1-mix*std::sqrt((1/(cs*cs)-1)/3)-3e-7;
    Hunt hunt{{dirs.data(),10,70,.5*(1-mix)+mix/std::sqrt(3)-3e-7,{},{},{},5},r};
    if(mix==1){hunt.depth=50;}
    int winners=0;
    P wit[2]{};
    int ks[2]{};
    if(r>.936){
        for(int k: {2,1,3,0,4})if(hunt.find(k,wit[winners])){
            ks[winners++]=k;
            if(winners==2||(mix==1&&depth>21))break;
        }
    }
    if(winners>=2 || (mix==1 && winners)){
        hits++;mass+=lowerMass;
        if(winners==2){joint++;reward+=lowerMass;}
        if(file){
            std::fputc(winners,file);
            for(int i=0;i<winners;i++)record(wit[i],ks[i]);
        }
        return;
    }
    if(depth>=stop){
        if(dead++<3)std::printf("fail %.9f %.9f %.9f %.9f %.9f %.5g\n",q[0],q[1],q[2],q[3],q[4],1-r);
        lost+=upperMass;
        if(file)std::fputc(0,file);
        return;
    }
    if(file)std::fputc(3,file);
    S t=s;
    t[a]=mul(add(s[a],1,s[b]),.5);run(t,depth+1,stop);
    t[b]=t[a];t[a]=s[a];run(t,depth+1,stop);
}
int main0(int argc,char** argv){
    S s{};
    for(int i=0;i<4;i++)for(int j=4-i;j<=4;j++)s[i][j]=1;
    if(argc>2)file=std::fopen(argv[2],"wb");
    mix=argc==4?.8:1;
    run(s,0,argc>1?std::atoi(argv[1]):18);
    std::printf("nodes %llu pass %llu fail %llu both %llu mass %.12f lost %.12f reward %.12f factor %.8f\n",(unsigned long long)nodes,(unsigned long long)hits,(unsigned long long)dead,(unsigned long long)joint,mass,lost,reward,lost?reward/lost:0.);
    if(file)std::fclose(file);
    return 0;
}
}
int main(int argc,char** argv){return search::main0(argc,argv);}
