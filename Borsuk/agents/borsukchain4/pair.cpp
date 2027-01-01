// Unit diameter. Outer integer intervals, including all triangle shapes.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
using I=std::int64_t;
constexpr I U=1000000,S=U*U,G=270000,T=999900;
I isq(I n){I r=I(std::sqrt(double(n)));while((r+1)*(r+1)<=n)++r;while(r*r>n)--r;return r;}
struct B{I l,h;};
B neg(B a){return {-a.h,-a.l};}
B sub(B a,B b){return {a.l-b.h,a.h-b.l};}
I min2(B a){return a.l<=0&&a.h>=0?0:std::min(a.l*a.l,a.h*a.h);}
I max2(B a){return std::max(a.l*a.l,a.h*a.h);}
I high(B a,B b){return std::max({a.l*b.l,a.h*b.l,a.h*b.h,a.l*b.h});}
struct Pt{B x,y;};
I d2(Pt a,Pt b){return min2(sub(a.x,b.x))+min2(sub(a.y,b.y));}
I upper(Pt a,Pt b){return max2(sub(a.x,b.x))+max2(sub(a.y,b.y));}
using Box=std::array<B,7>;
using Set=std::array<Pt,3>;
I nodes,depth,cut;
int mode;
I hmax(Pt a,B r,const Set& q){
    I h=std::min<I>((S+2)/3,r.h*r.h)-min2(a.x)-min2(a.y);
    for(Pt c:q)h=std::min(h,S-d2(a,c));
    if(mode!=1){
        if(a.x.h<0)return -1;
        for(int i=1;i<=2;i++)
            if(high(sub(r,q[i].x),a.x)+high(neg(q[i].y),a.y)<0)return -1;
    }
    return h;
}
bool visit(Box box,I lev){
    if(++nodes>15000000)return true;
    depth=std::max(depth,lev);
    B r=box[4];
    I r2=std::min((S+2)/3,r.h*r.h);
    Set q{{{r,{0,0}},{}, {}}};
    for(int j=5;j<7;j++){
        B& u=box[j];
        u.h=std::min(u.h,(S+2*r.l-1)/(2*r.l)-r.l);
        if(u.l>u.h)return false;
        I y=isq(std::max<I>(0,r.l*r.l-u.h*u.h)),v=isq(r2-u.l*u.l)+1;
        q[j-4]={neg(u),j==5?B{y,v}:B{-v,-y}};
    }
    if(d2(q[1],q[2])>S)return false;
    Pt a{box[0],box[1]},b{box[2],box[3]};
    if(a.y.h<0)return false; // reflect both sites and swap the contacts (see below)
    I h=hmax(a,r,q),k=hmax(b,r,q);
    if(h<0||k<0)return false;
    I D=upper(a,b);
    auto top=[](I x){return isq(x)+1;};
    if(!mode){
        I x=std::min(top(h),G),y=top(k);
        if(D+(x+y)*(x+y)<T*T)return false;
    }else{
        if(h<G*G||k<G*G)return false;
        I limit=0;
        for(I x:{G,top(h)})for(I y:{G,top(k)})
            limit=std::max(limit,1000*(D+x*x+y*y)-2*cut*x*y);
        if(limit<1000*T*T)return false;
    }
    int pick=-1;
    I mx=0;
    for(int i=0;i<7;i++){
        I v=box[i].h-box[i].l;
        if(v<2)continue;
        I score=v*(i==4?6:(i>4?1:3));
        if(score>mx){mx=score;pick=i;}
    }
    if(pick<0){
        for(B d:box)std::printf("%lld:%lld ",(long long)d.l,(long long)d.h);
        return true;
    }
    B old=box[pick];I mid=(old.l+old.h)/2;
    box[pick].h=mid;
    if(visit(box,lev+1))return true;
    box[pick]={mid,old.h};
    return visit(box,lev+1);
}
int main(){
    for(mode=0;mode<3;mode++){
        cut=mode==1?422:-439;
        B z{-577351,577351},p{180000,330000};
        Box box{{z,{0,577351},z,z,{567450,577351},p,p}};
        if(mode!=1)box[0].l=box[2].l=0;
        nodes=depth=0;
        bool bad=visit(box,0);
        std::printf("mode %d nodes %lld depth %lld %s\n",mode,(long long)nodes,(long long)depth,bad?"OPEN":"EMPTY");
        std::fflush(stdout);
    }
}
