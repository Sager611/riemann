// Cubic dual pricing, with outward integer intervals and exact polytope clipping.
// Floating point only proposes separating normals, cut order and split order.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>

using L=std::int64_t;
using Z=__int128_t;
using Mask=__uint128_t;
constexpr L Q=L{1}<<43, D=L{1}<<20, V=L{1}<<26;
constexpr int NC=120,NV=540;
static int pop(Mask m){return std::popcount(std::uint64_t(m))+std::popcount(std::uint64_t(m>>64));}
static int tz(Mask m){return std::uint64_t(m)?std::countr_zero(std::uint64_t(m)):64+std::countr_zero(std::uint64_t(m>>64));}
static L fl(Z a,Z b){return L(a/b-(a<0&&a%b!=0));}
static L ce(Z a,Z b){return -fl(-a,b);}
struct I{L l=0,h=0;};
static I rat(L a,L b=1){return {fl(Z(a)*Q,b),ce(Z(a)*Q,b)};}
static I operator+(I a,I b){return {a.l+b.l,a.h+b.h};}
static I operator-(I a){return {-a.h,-a.l};}
static I operator-(I a,I b){return a+-b;}
static I operator*(I a,I b){
    auto p={Z(a.l)*b.l,Z(a.l)*b.h,Z(a.h)*b.l,Z(a.h)*b.h};
    return {fl(std::min(p),Q),ce(std::max(p),Q)};
}
static I div(I a,L b){return {fl(a.l,b),ce(a.h,b)};}
static I inv(I a){
    if(a.l<=0)std::abort();
    return {fl(Z(Q)*Q,a.h),ce(Z(Q)*Q,a.l)};
}
static I sq(I a){
    Z x=Z(a.l)*a.l,y=Z(a.h)*a.h;
    return {a.l<=0&&a.h>=0?0:fl(std::min(x,y),Q),ce(std::max(x,y),Q)};
}
static I abs(I a){return {a.l<=0&&a.h>=0?0:std::min(std::abs(a.l),std::abs(a.h)),
                           std::max(std::abs(a.l),std::abs(a.h))};}
static L fsqrt(Z n){
    L s=L(std::sqrt(static_cast<long double>(n)));
    while(Z(s)*s>n)--s;
    while(Z(s+1)*(s+1)<=n)++s;
    return s;
}
static I root(I a){
    if(a.h<0)std::abort();
    L s=fsqrt(Z(a.h)*Q);
    return {fsqrt(Z(std::max(L(0),a.l))*Q),s+(Z(s)*s!=Z(a.h)*Q)};
}
static double mid(I a){return (double(a.l)+double(a.h))/(2*Q);}
static I exp_pt(L x){
    if(x<0)return inv(exp_pt(-x));
    I term=rat(1),sum=term,t={x,x};
    if(x>12*Q)std::abort();
    for(int k=1;k<=50;k++){term=div(term*t,k);sum=sum+term;}
    return {sum.l,(sum+div(term*t,51)*inv(rat(1)-div(t,52))).h};
}
static I clipped_exp(L x){
    if(x<=-4*Q)return rat(1,20);
    if(x>=4*Q)return rat(20);
    I w=exp_pt(x);
    return {std::clamp(w.l,rat(1,20).l,rat(20).l),
            std::clamp(w.h,rat(1,20).h,rat(20).h)};
}
using N=std::array<I,5>;
using F=std::array<double,5>;
using Row=std::array<L,5>;
using Tet=std::array<Row,4>;
static I dot(const N& a,const N& b){
    I s{};
    for(int i=0;i<5;i++)s=s+a[i]*b[i];
    return s;
}
static I norm(const N& a){
    I s{};
    for(I x:a)s=s+sq(x);
    return root(s);
}
static N project(N a){
    I s{};
    for(I x:a)s=s+x;
    for(I& x:a)x=x-div(s,5);
    return a;
}
static N unit(N a){
    I r=inv(norm(a));
    for(I& x:a)x=x*r;
    return a;
}
static N unitrow(const Row& r){
    N a{};
    for(int j=0;j<5;j++)a[j]={r[j],r[j]};
    return unit(project(a));
}
static std::array<N,25> dirs(){
    std::array<N,25> a{};
    for(int k=0;k<5;k++){N u{};u[k]=rat(1);a[k]=unit(project(u));}
    int t=0;
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
        N x{},y{};x[i]=y[i]=rat(1);x[j]=rat(-1);y[j]=rat(1);
        a[5+t]=unit(project(x));a[15+t]=unit(project(y));t++;
    }
    return a;
}
static const auto G=dirs();
static const I R=rat(9,16),k=inv(root(rat(4,5)));
static std::array<I,5> coef{rat(-4646937539LL,1000000000),rat(-11142483330LL,1000000000),
    rat(9470155073LL,1000000000),rat(26502146701LL,1000000000),rat(12084855770LL,1000000000)};

struct Local{
    N q{};
    std::array<N,4> corners{};
    I invcos{};
    std::array<N,50> X{};
    std::array<F,50> Xf{};
    std::array<I,25> tt{};
    bool hastt=false;
    I dif{},delta{},ball{};
    I upper{},weight{};
    Local(const Tet& t,bool build=true){
        Row m{};
        for(const auto& v:t)for(int j=0;j<5;j++)m[j]+=v[j]/4;
        q=unitrow(m);
        L c=Q;
        for(int i=0;i<4;i++){corners[i]=unitrow(t[i]);c=std::min(c,dot(q,corners[i]).l);}
        if(c<=0)std::abort();
        dif={0,Q-c};
        invcos=inv(I{c,c});
        delta=root(rat(2)*dif);
        if(!build || delta.h>Q/8)return;
        // The spherical-axis Lipschitz constant is 9/16 (meridian speed² =
        // (9+72*T3²)/256, transverse speed = |12*t²-3|/16).
        I theta=root(rat(1)-sq(I{c,c}))*inv(I{c,c});
        ball={Q,(rat(1)+R*theta).h};

        I p3{},p4{},p5{};
        std::array<I,5> t2{},t3{},t4{};
        L ma=0;
        for(int j=0;j<5;j++){
            t2[j]=sq(q[j]);t3[j]=t2[j]*q[j];t4[j]=sq(t2[j]);
            p3=p3+t3[j];p4=p4+t4[j];p5=p5+t4[j]*q[j];
            ma=std::max(ma,abs(q[j]).h);
        }
        ma=std::min(root(rat(4,5)).h,ma+delta.h);
        I M={ma,ma},M2=sq(M),M3=M2*M;
        N grad{};
        for(int j=0;j<5;j++)grad[j]=rat(3)*t2[j]*(coef[1]+rat(2)*coef[4]*p3)
                                     +rat(4)*t3[j]*coef[2]+rat(5)*t4[j]*coef[3];
        I hess=rat(6)*M*abs(coef[1])+rat(12)*M2*abs(coef[2])
             +rat(20)*M3*abs(coef[3])+rat(30)*M2*abs(coef[4]);
        upper=range(coef[0]+coef[1]*p3+coef[2]*p4+coef[3]*p5+coef[4]*sq(p3),grad,hess);

        N df{};
        std::array<I,5> f{};
        I z=rat(1);
        for(int j=0;j<5;j++){
            I s=q[j]*k,ss=sq(s);
            f[j]=div(s*(rat(4)*ss-rat(3)),16);
            df[j]=div((rat(12)*ss-rat(3))*k,16);
            z=z+rat(20)*f[j];
        }
        I log={12*Q,12*Q};
        for(int j=0;j<5;j++){
            N gg{};
            for(int i=0;i<5;i++)gg[i]=rat(i==j?60:20)*df[i];
            I g=range(z+rat(40)*f[j],gg,rat(90)*sq(k)*k*M);
            log={std::min(log.l,g.l),std::min(log.h,g.h)};
        }
        weight={clipped_exp(log.l).l,clipped_exp(log.h).h};
    }
    I range(I val,N grad,I hess)const{
        grad=project(grad);
        I radial=dot(grad,q);
        for(int i=0;i<5;i++)grad[i]=grad[i]-radial*q[i];
        I v{};
        for(const N& x:corners){
            I k=dot(grad,x);
            v={std::min(v.l,k.l),std::max(v.h,k.h)};
        }
        // Every q is a positive combination of unit corners renormalized
        // by a factor at most 1/c; only the radial term needs a cap bound.
        L err=(hess*dif).h;
        I w=val+(v*invcos)-(radial*dif);
        return {w.l-err,w.h+err};
    }
    void t_bounds(){
        for(int i=0;i<25;i++)tt[i]=range(dot(q,G[i]),G[i],I{});
        hastt=true;
    }
    void support(){
        for(int j=0;j<25;j++){
            I t=dot(q,G[j]),t2=sq(t);
            I c=rat(1,2)-div(t2*t,2),d=div(rat(12)*t2-rat(3),16);
            for(int i=0;i<5;i++){
                X[j][i]=c*G[j][i]+d*q[i];
                X[j+25][i]=X[j][i]-G[j][i];
                Xf[j][i]=mid(X[j][i]);Xf[j+25][i]=mid(X[j+25][i]);
            }
        }
    }
};

struct Vertex{
    std::array<Z,4> n{};
    Z d=1;
    Mask mask=0;
    std::array<L,4> low{},high{};
    F x{};
};
static Z det4(const std::array<std::array<L,4>,4>& a){
    auto d=[&](int i,int j,int k,int l){return Z(a[0][i])*a[1][j]*(Z(a[2][k])*a[3][l]-Z(a[2][l])*a[3][k]);};
    return d(0,1,2,3)-d(0,2,1,3)+d(0,3,1,2)-d(1,0,2,3)+d(1,2,0,3)-d(1,3,0,2)
          +d(2,0,1,3)-d(2,1,0,3)+d(2,3,0,1)-d(3,0,1,2)+d(3,1,0,2)-d(3,2,0,1);
}

struct Poly{
    const Local& loc;
    int label;
    std::array<int,4> ids{};
    std::array<Row,NC> planes{};
    int n=5;
    bool tight;
    std::vector<Vertex> vert,tmp;
    struct Seed{
        std::array<Row,NC> planes;
        std::vector<Vertex> vert;
        int n;
    };
    static Seed seed(const Local& t){
        Poly poly(t,4,false);
        for(unsigned mask=1;mask<16;mask++){
            Row p{};
            for(int j=0;j<4;j++)if(mask&(1u<<j))p[j]=D;
            int k=std::popcount(mask);
            p[4]=ce(Z((R*root(rat(k+k*k))).h)*D,Q)+1;
            poly.clip(p);
        }
        return {poly.planes,std::move(poly.vert),poly.n};
    }
    explicit Poly(const Local& t,int c,bool warm=true,bool sharp=false):loc(t),label(c),tight(sharp){
        for(int j=0,i=0;j<5;j++)if(j!=c)ids[i++]=j;
        vert.reserve(160);tmp.reserve(160);
        if(warm){
            static const Seed base=seed(t);
            n=base.n;planes=base.planes;vert=base.vert;
            for(Vertex& v:vert){
                const F x=v.x;
                v.x[label]=x[4];
                for(int j=0;j<4;j++)v.x[ids[j]]=x[j];
            }
            return;
        }
        for(int i=0;i<4;i++)planes[i][i]=-D;
        planes[4]={D,D,D,D,ce(Z((R*root(rat(20))).h)*D,Q)+1};
        vert.push_back(vertex(15));
        for(int j=0;j<4;j++)vert.push_back(vertex(31^(1u<<j)));
    }
    Vertex vertex(Mask mask)const{
        Vertex v;
        v.mask=mask;
        std::array<std::array<L,4>,4> a{};
        std::array<L,4> b{};
        int row=0;
        while(mask){
            const Row& p=planes[tz(mask)];
            for(int j=0;j<4;j++)a[row][j]=p[j];
            b[row++]=p[4];mask&=mask-1;
        }
        if(row!=4)std::abort();
        v.d=det4(a);
        if(v.d==0)std::abort();
        double s=0;
        for(int k=0;k<4;k++){
            for(int j=0;j<4;j++)std::swap(a[j][k],b[j]);
            Z num=det4(a);
            for(int j=0;j<4;j++)std::swap(a[j][k],b[j]);
            v.n[k]=v.d>0?num:-num;
            Z d=v.d>0?v.d:-v.d;
            v.low[k]=fl(v.n[k]*V,d);
            v.high[k]=ce(v.n[k]*V,d);
            if(v.low[k]<0||v.high[k]>3*V)std::abort();
            double g=(double(v.low[k])+double(v.high[k]))/(2*V);
            s+=g/5;v.x[ids[k]]=-g;
        }
        if(v.d<0)v.d=-v.d;
        auto active=v.mask;
        while(active){
            if(side(v,planes[tz(active)])!=0)std::abort();
            active&=active-1;
        }
        for(double& x:v.x)x+=s;
        return v;
    }
    static Z side(const Vertex& v,const Row& p){
        Z a=-Z(p[4])*v.d;
        for(int j=0;j<4;j++)a+=Z(p[j])*v.n[j];
        return a;
    }
    bool clip(Row p){
        if(n==NC||vert.size()>NV)return false;
        std::array<bool,NV> keep{};
        int count=0;
        for(int tries=0;;tries++){
            if(tries==7)return false;
            p[4]+=tries!=0;count=0;
            bool amb=false;
            for(std::size_t i=0;i<vert.size();i++){
                Z g=side(vert[i],p);
                amb|=g==0;
                keep[i]=g<0;count+=g<0;
            }
            if(!amb)break;
        }
        if(count==0||std::size_t(count)==vert.size())return false;
        planes[n]=p;
        tmp.clear();
        for(std::size_t i=0;i<vert.size();i++){
            if(keep[i]){tmp.push_back(vert[i]);continue;}
            for(std::size_t j=0;j<vert.size();j++)if(keep[j]){
                auto both=vert[i].mask&vert[j].mask;
                if(pop(both)==3)tmp.push_back(vertex(both|(Mask{1}<<n)));
            }
        }
        vert.swap(tmp);n++;
        return true;
    }
    static L dist_upper(const Vertex& a,const Vertex& b){
        L sq=0,l=0,h=0;
        for(int j=0;j<4;j++){
            L x=a.low[j]-b.high[j],y=a.high[j]-b.low[j];
            l+=x;h+=y;
            sq+=std::max(x*x,y*y);
        }
        return 5*sq-(l<=0&&h>=0?0:std::min(l*l,h*h));
    }
    static double distance(const F& a,const F& b){
        double z=0;
        for(int i=0;i<5;i++){double x=a[i]-b[i];z+=x*x;}
        return z;
    }
    std::pair<Row,double> cut(const Vertex& v)const{
        int face=-1;
        const F origin{};
        double r=mid(R),s=tight?1.:double(loc.ball.h)/Q;
        double d=std::sqrt(distance(v.x,origin)),best=d-r,len=d;
        double bestsq=std::max(0.,s+best);bestsq*=bestsq;
        for(int i=0;i<50;i++){
            double u=distance(v.x,loc.Xf[i]);
            if(u>bestsq){bestsq=u;len=std::sqrt(u);best=len-s;face=i;}
        }
        if(best<=1e-8||len<=1e-8)return {{},0};
        Row p{};
        N normal{};
        I sum{},ss{},rhs{};
        for(int i=0;i<4;i++){
            const F& x=face<0?origin:loc.Xf[face];
            p[i]=std::llround(D*(x[ids[i]]-v.x[ids[i]])/len);
            if(std::abs(p[i])>2*D)return {{},0};
            I a=rat(p[i],D);
            normal[ids[i]]=-a;
            sum=sum+a;ss=ss+sq(a);
            if(face>=0)rhs=rhs+a*(loc.X[face][label]-loc.X[face][ids[i]]);
        }
        I length=root(ss+sq(sum));
        rhs=rhs+length*(face<0?R:loc.ball);
        if(tight&&face>=0){
            normal[label]=sum;
            int k=face%25;
            I t=loc.tt[k],t2=sq(t);
            I c=rat(1,2)-div(t2*t,2),d=div(rat(12)*t2-rat(3),16);
            I w=dot(normal,G[k]);
            if(face>=25)c=c-rat(1);
            I h=c*w+d*loc.range(dot(normal,loc.q),normal,I{})+length;
            rhs.h=std::min(rhs.h,h.h);
        }
        p[4]=ce(Z(rhs.h)*D,Q)+1;
        if(std::abs(p[4])>6*D)return {{},0};
        return {p,best};
    }
    bool small(){
        while(n<NC){
            L ds=5*V*V-1;
            std::size_t a=0,b=0;
            for(std::size_t i=1;i<vert.size();i++)for(std::size_t j=0;j<i;j++){
                L v=dist_upper(vert[i],vert[j]);
                if(v>ds){a=i;b=j;ds=v;}
            }
            if(a==b)return true;
            auto p=cut(vert[a]),q=cut(vert[b]);
            if(q.second>p.second)std::swap(p,q);
            if(p.second==0)return false;
            if(clip(p.first)){if(q.second>.75*p.second)clip(q.first);}
            else if(q.second==0||!clip(q.first))return false;
        }
        return false;
    }
};

struct Search{
    unsigned long long nodes=0,passed=0,geom=0,volume=0;
    int depth=0,maxdepth;
    bool test(const Tet& t){
        Local loc(t);
        if(loc.delta.h>Q/8)return false;
        int need=5;
        for(int u=5;u>=0;u--){
            L bound=u>=1?(1-u)*loc.weight.h:loc.weight.l;
            if(loc.upper.h<=bound){need=5-u;break;}
        }
        if(need==0)return loc.upper.h<=-4*loc.weight.h;
        if(loc.upper.h>loc.weight.l)return false;
        loc.support();geom++;
        int possible=5;
        for(int i=0;i<5;i++){
            bool ruled=Poly(loc,i).small();
            if(!ruled){
                if(!loc.hastt)loc.t_bounds();
                ruled=Poly(loc,i,true,true).small();
                if(!ruled&&loc.delta.h<Q/64)ruled=Poly(loc,i,false,true).small();
            }
            if(ruled&&--need==0)return true;
            if(--possible<need)return false;
        }
        return false;
    }
    bool walk(const Tet& t,int d){
        nodes++;depth=std::max(depth,d);
        if(nodes%4096==0)std::cout<<"progress "<<nodes<<" "<<passed<<" "<<geom<<" "<<depth
                                 <<" volume "<<std::ldexp(double(volume),-maxdepth)<<std::endl;
        if(test(t)){passed++;volume+=1ULL<<(maxdepth-d);return true;}
        if(d>=maxdepth){
            Local z(t);
            std::cout<<"failed depth "<<d<<" Dhi "<<double(z.upper.h)/Q<<" C "
                     <<double(z.weight.l)/Q<<" "<<double(z.weight.h)/Q<<" q";
            for(I x:z.q)std::cout<<" "<<mid(x);
            std::cout<<" delta "<<double(z.delta.h)/Q<<std::endl;
            return false;
        }
        int a=0,b=1;Z best=0;
        for(int i=1;i<4;i++)for(int j=0;j<i;j++){
            Z s=0;
            for(int k=0;k<5;k++){L v=t[i][k]-t[j][k];s+=Z(v)*v;}
            if(s>best){a=j;b=i;best=s;}
        }
        Tet lo=t,hi=t;
        for(int j=0;j<5;j++)lo[b][j]=hi[a][j]=(t[a][j]+t[b][j])/2;
        return walk(lo,d+1)&&walk(hi,d+1);
    }
};
int main(int argc,char** argv){
    if(argc!=3)return 2;
    const int d=std::atoi(argv[1]);
    if(d<1||d>39)return 2;  // All bisections and representative sums remain exact.
    const L constant=std::atoll(argv[2]);
    if(constant<-5500000000LL||constant>-4000000000LL)return 2;
    coef[0]=rat(constant,1000000000);
    Tet t={Row{0,0,0,0,Q},Row{0,0,0,Q,Q},Row{0,0,Q,Q,Q},Row{0,Q,Q,Q,Q}};
    Search w{0,0,0,0,0,d};
    bool ok=w.walk(t,0);
    if(ok&&w.volume!=(1ULL<<d))std::abort();
    I mean=coef[0]+coef[2]*rat(2,5)+coef[4]*rat(3,40);
    std::cout<<"covered "<<ok<<" nodes "<<w.nodes<<" leaves "<<w.passed<<" geom "<<w.geom
             <<" depth "<<w.depth<<" mean_lower "<<double(mean.l)/Q<<std::endl;
    return !ok;
}
