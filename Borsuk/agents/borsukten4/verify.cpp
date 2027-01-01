// Standalone fixed-point interval checker, no geometry/search libraries or floating arithmetic.
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
namespace {
using I=__int128_t;
constexpr I D=I(1)<<43;
constexpr int scale=1<<23;
bool mixed=false;
void need(bool t){if(!t)throw std::runtime_error("invalid proof");}
I divlo(I a,I b){need(b>0);return a/b-(a%b<0);}
I divhi(I a,I b){return -divlo(-a,b);}
I isqrt(I v){
    need(v>=0);
    I x=1;
    while(x*x<=v)x*=2;
    I y=x/2;
    while(y+1<x){I z=(x+y)/2;if(z*z>v)x=z;else y=z;}
    return y;
}
struct Q{
    I l=0,h=0;
    Q()=default;
    Q(I a,I b):l(a),h(b){need(-100000*D<=l&&l<=h&&h<=100000*D);}
};
Q exact(int n){return Q(n*D,n*D);}
Q rat(I a,I b){return Q(divlo(a*D,b),divhi(a*D,b));}
Q operator+(Q a,Q b){return Q(a.l+b.l,a.h+b.h);}
Q operator-(Q a,Q b){return Q(a.l-b.h,a.h-b.l);}
Q operator*(Q a,Q b){
    I v[]={a.l*b.l,a.h*b.l,a.l*b.h,a.h*b.h};
    return Q(divlo(*std::min_element(v,v+4),D),divhi(*std::max_element(v,v+4),D));
}
Q inv(Q a){need(a.l>0);return Q(divlo(D*D,a.h),divhi(D*D,a.l));}
Q root(Q a){need(a.l>=0);return Q(isqrt(a.l*D),isqrt(a.h*D)+1);}
Q sq(Q a){return a*a;}
using V=std::array<Q,5>;
using Raw=std::array<long long,5>;
using Cell=std::array<Raw,4>;
Q dot(const V& a,const V& b){Q s;for(int i=0;i<5;i++)s=s+a[i]*b[i];return s;}
V sub(const V& a,const V& b){V x;for(int i=0;i<5;i++)x[i]=a[i]-b[i];return x;}
V mul(const V& a,Q t){V x;for(int i=0;i<5;i++)x[i]=a[i]*t;return x;}
V unit(const V&a){return mul(a,inv(root(dot(a,a))));}
Raw proj(Raw x){
    long long t=0;for(long long v:x)t+=v;
    for(long long& v:x)v=5*v-t;
    return x;
}
V rational(const Raw& a,long long b){
    V x;for(int i=0;i<5;i++)x[i]=rat(a[i],b);return x;
}
int byte(){
    int v=std::getchar();need(v!=EOF);return v;
}
V candidate(int k){
    Raw a{};
    for(int j=0;j<5;j++)if(j!=k){
        long long val=0;
        for(int b=0;b<4;b++)val+=static_cast<long long>(byte())<<(8*b);
        need(val<=1000000000);a[j]=-val;
    }
    V x=rational(proj(a),5000000000LL);
    need(dot(x,x).h<(mixed?sq(rat(1,10)+rat(4,5)*inv(root(exact(3)))):rat(1,3)).l);
    return x;
}
struct Data{
    std::array<V,10> x{};
    Q shrink{};
};
Data build(const V& q,const Raw& a,Q cs){
    Data d;
    need(cs.l>0);
    Q m=inv(sq(cs))-exact(1);
    d.shrink=(mixed?rat(4,5):exact(1))*root(Q(0,std::max(I(0),m.h))*rat(1,3));
    I n=0;for(auto u:a)n+=I(u)*u;
    for(int i=0;i<5;i++){
        Raw e{};e[i]=a[i]<0?-1:1;
        V p=unit(rational(proj(e),5));
        V z;
        if(I(5)*a[i]*a[i]>=3*n)z=mul(q,inv(root(exact(3))));
        else{
            V u=unit(sub(p,mul(q,dot(p,q))));
            z=sub(sub(p,mul(q,inv(root(exact(12))))),mul(u,rat(1,2)));
        }
        if(mixed)z=sub(mul(z,rat(4,5)),mul(p,rat(-1,10)));
        d.x[2*i]=z;d.x[2*i+1]=sub(z,p);
    }
    return d;
}
int prove(const Data& d){
    const int k=byte();need(k<5);
    V a=candidate(k),b=candidate(k);
    V y=sub(a,b);need(dot(y,y).l>D);
    Q r=exact(1)-d.shrink;
    need(r.l>0);
    for(auto& x:d.x)for(auto& u:{a,b}){
        V t=sub(x,u);
        need(dot(t,t).h<sq(r).l);
    }
    return k;
}
long long visits=0;
int area[3]={};
I good=0,bad=0;
void verify(const Cell& s,int depth){
    need(depth<=23&&++visits<=200000);
    int tag=byte();need(tag<=3);
    if(tag==3){
        int a=0,b=0;
        long long mx=-1;
        for(int i=1;i<4;i++)for(int j=0;j<i;j++){
            long long z=0;
            for(int t=0;t<5;t++){long long x=s[i][t]-s[j][t];z+=x*x;}
            if(z>mx){mx=z;a=i;b=j;}
        }
        Cell v=s;
        for(int t=0;t<5;t++){
            auto z=s[a][t]+s[b][t];need(z%2==0);v[a][t]=z/2;
        }
        verify(v,depth+1);
        v[b]=v[a];v[a]=s[a];verify(v,depth+1);
        return;
    }
    area[tag]++;
    Raw a{};
    for(auto& v:s)for(int j=0;j<5;j++)a[j]+=v[j];
    a=proj(a);
    V q=unit(rational(a,20LL*scale));
    I mind=2*D,mincos=D,maxn=0;
    for(auto& v:s){
        V u=rational(proj(v),5LL*scale);
        mind=std::min(mind,dot(q,u).l);
        mincos=std::min(mincos,dot(q,unit(u)).l);
        maxn=std::max(maxn,dot(u,u).h);
    }
    need(mind>0);
    Q mass=rat(1,1<<depth);
    if(tag==0){
        bad+=(mass*inv(sq(sq(Q(mind,mind))))).h;
        return;
    }
    Data d=build(q,a,Q(mincos,mincos));
    int k=prove(d);
    if(tag==2){
        need(k!=prove(d));
        good+=(mass*inv(sq(Q(maxn,maxn)))).l;
    }
}
}
int main(int argc,char**){
    mixed=argc==2;
    try{
        Cell s{};
        for(int i=0;i<4;i++)for(int j=4-i;j<=4;j++)s[i][j]=scale;
        verify(s,0);
        need(std::getchar()==EOF);
        if(mixed)need(good>0&&bad==0&&area[0]==0&&area[1]==0);
        else need(good>1100*bad&&100*good>106*D&&1000000*bad<961*D);
        std::printf("PASS: %lld nodes; %d unknown, %d single, %d double; reward >= %lld, loss <= %lld (units 2^-43)\n",visits,area[0],area[1],area[2],(long long)good,(long long)bad);
        return 0;
    }catch(const std::runtime_error&){std::printf("rejected at node %lld\n",visits);return 1;}
}
