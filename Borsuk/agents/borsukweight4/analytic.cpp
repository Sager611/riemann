// Analytic profiles and adaptive unit-direction boxes. Floating point, NOT a proof.
#include <algorithm>
#include <array>
#include <cmath>
#include <bit>
#include <cstdint>
using Vec=std::array<double,4>;
using Fan=std::array<Vec,5>;
static double dot(const Vec& a,const Vec& b){double s=0;for(int j=0;j<4;j++)s+=a[j]*b[j];return s;}
static Vec ax(const Vec& a,double c,const Vec& b){Vec x{};for(int j=0;j<4;j++)x[j]=a[j]+c*b[j];return x;}
static Vec mul(double c,const Vec& a){Vec x{};for(int j=0;j<4;j++)x[j]=c*a[j];return x;}
static double sq(const Vec& x){return dot(x,x);}
static Vec unit(const Vec& x){return mul(1/std::sqrt(sq(x)),x);}
constexpr double half=.3535533905932737622, rho=.866025403784438647,lim=.816496580927726033, sn=.577350269189625765;
struct Arc{
    Vec p{},q{},e{},f{},a{};
    Arc(const Vec& x,const Vec& y):p(x),q(y),e(unit(ax(x,1,y))),f(ax(x,-1,y)),a(mul(-half,e)){}
    Vec best(const Vec& u)const{
        double c=dot(e,u),s=dot(f,u);
        if(c<=0||std::abs(s)*lim>=sn*c)return s>0?p:q;
        return ax(a,rho/std::sqrt(c*c+s*s),ax(mul(c,e),s,f));
    }
    double furthest(const Vec& x)const{
        Vec y=best(ax(a,-1,x));return sq(ax(x,-1,y));
    }
};
constexpr Vec v0={.5,half,0,0},v1={-.5,half,0,0},v2={0,-half,.5,0},v3={0,-half,-.5,0};
struct Body{
    int kind;
    double mix;
    double resid=0;
    std::array<Arc,3> arcs;
    Body(int k,double t):kind(k),mix(t),arcs{k==1?Arc(v0,v1):Arc(v2,v3),k==1?Arc(v0,v2):Arc(v1,v2),k==1?Arc(v0,v3):Arc(v1,v3)}{}
    Vec best(const Vec& u)const{
        Vec x=v0;
        double h=dot(x,u);
        for(const auto& a:arcs){Vec y=a.best(u);double d=dot(y,u);if(d>h){h=d;x=y;}}
        return x;
    }
    double err(const Vec& x)const{
        double t=sq(ax(x,-1,v0));for(const auto& a:arcs)t=std::max(t,a.furthest(x));return t-1;
    }
    Vec point(const Vec& u){
        Vec p{};
        if(kind==0){
            double t=u[0];
            Vec z=u;z[0]=0;
            if(t<=-rho)p=ax({sn,0,0,0},1,u);
            else if(t>=rho)p={sn,0,0,0};
            else if(t<=0)p=ax({-sn/2,0,0,0},.5,unit(z));
            else p=ax(ax({-sn/2,0,0,0},-.5,unit(z)),1,u);
        }else{
            double t=std::hypot(u[2],u[3]);
            Vec d={u[0],u[1],t,0};
            Vec x=best(d);
            double a=err(ax(x,-1,d));
            if(a>3e-14){
                Vec other=ax(best(mul(-1,d)),1,d);
                double b=err(other);
                if(b<a){x=other;a=b;}
            }
            resid=std::max(resid,a);
            p={x[0],x[1],0,0};
            if(t>0){p[2]=x[2]*u[2]/t;p[3]=x[2]*u[3]/t;}
        }
        return ax(mul(mix,p),.5*(1-mix),u);
    }
};
struct Tree{
    Body body;
    int maxdepth,budget;
    const Fan *g=nullptr;
    unsigned yes=0,maybe=0;
    int nodes=0;
    void rec(Vec z,int j,double radius,int depth,unsigned mask){
        mask&=~yes;
        if(!mask)return;
        nodes++;
        if(nodes>budget){maybe|=mask;return;}
        Vec u=unit(z),p=body.point(u),q=ax(p,-1,u);
        std::array<double,5> a{},b{};
        double mx=-1,my=-1;
        for(int i=0;i<5;i++){
            mx=std::max(mx,a[i]=dot(p,(*g)[i]));
            my=std::max(my,b[i]=dot(q,(*g)[i]));
        }
        double t=1;
        for(int i=0;i<4;i++)if(i!=j){
            double d=std::max(0.,std::abs(z[i])-radius);t+=d*d;
        }
        // Angular Lipschitz bound for the normal chart and each endpoint.
        double gap=std::sqrt(7.5/t)*radius+3e-6;
        unsigned active=0;
        for(int i=0;i<5;i++)if(mask&(1u<<i)){
            if(a[i]==mx&&b[i]==my){
                double tail=2;
                for(int l=0;l<5;l++)if(l!=i)tail=std::min({tail,mx-a[l],my-b[l]});
                if(tail>3e-6){yes|=1u<<i;continue;}
            }
            if(a[i]>=mx-gap&&b[i]>=my-gap)active|=1u<<i;
        }
        if(!active)return;
        if(depth==maxdepth){maybe|=active;return;}
        if(depth>=6)active&=~maybe;
        radius*=.5;
        for(int k=0;k<8&&active;k++){
            Vec y=z;
            int bit=1;
            for(int i=0;i<4;i++)if(i!=j){
                y[i]+=k&bit?radius:-radius;bit*=2;
            }
            rec(y,j,radius,depth+1,active);
            active&=~yes;
        }
    }
    void run(const Fan& f,double* out){
        yes=maybe=0;nodes=0;g=&f;
        for(int i=0;i<5;i++)out[i]=dot(f[i],body.point(f[i]));
        for(int j=0;j<4;j++){
            Vec x{};x[j]=1;
            rec(x,j,1,0,31u);
        }
        out[5]=std::popcount(yes);out[6]=std::popcount(maybe|yes);out[7]=nodes;
    }
};
extern "C" double analytic(int kind,double mix,int n,const Fan* grid,double* out,int depth,int budget){
    Tree t{Body(kind,mix),depth,budget};
    for(int i=0;i<n;i++)t.run(grid[i],out+i*8);
    return t.body.resid;
}
