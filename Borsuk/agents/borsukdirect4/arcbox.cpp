// Dyadic proof attempt: all arithmetic before printing is integral.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
using I=std::int64_t;
using Wide=__int128_t;
constexpr I B=10000, T=9999;
struct V{I x,y;};
constexpr V n[]={{-65358948,166087435},{-131983281,282867889},{-86054675,-242554127},{-39440849,-160772540}};
constexpr V q[]={{-110910996,-357504481},{-19392816,425138634},{-265445705,12147634},{436504376,-93474785}};
V sub(V a,V b){return {a.x-b.x,a.y-b.y};}
V add(V a,V b){return {a.x+b.x,a.y+b.y};}
I dot(V a,V b){return a.x*b.x+a.y*b.y;}
I dist(V a,I m){I x=std::max(I(0),std::abs(a.x)+m),y=std::max(I(0),std::abs(a.y)+m);return x*x+y*y;}
I upper(V a,V b,I m){return dot(a,b)+m*(std::abs(b.x)+std::abs(b.y));}
struct Segment {V a,b;I need;};
I k,nodes,limit=1000000,maxdepth,deep,leaves,eps;
constexpr int order[]={0,1,2,3};
bool site(V a,I h){
    if(3*dist(a,-h)>B*B)return false;
    // p0 in [.567,.578], p1,p2 in [-.33,-.18] x ±[.46,.56].
    for(V p:std::array<V,3>{{{5725,0},{-2550,5100},{-2550,-5100}}}){
        if(dist(sub(a,p),-h-(p.y?750:55))>B*B)return false;
    }
    return true;
}
bool ok(const Segment& x,const Segment& y,int i,int j,I h){
    V l=sub(n[i],n[j]),t=sub(q[i],q[j]);
    for(V a:{x.a,x.b})for(V b:{y.a,y.b}){
        V d=sub(a,b);
        if(upper(d,l,2*h)+2*eps*1000000000<0||dist(d,-2*h)>B*B)return false;
    }
    for(int s=0;s<2;s++){
        const Segment& u=s?y:x;
        const Segment& v=s?x:y;
        if(!u.need)continue;
        V sum=add(u.a,u.b);
        for(V b:{v.a,v.b}){
            V d=s?sub(add(b,b),sum):sub(sum,add(b,b));
            I z=upper(d,l,4*h)+4*eps*1000000000;
            if(z<0||Wide(z)*z*100<Wide(u.need)*dot(t,t)*k*k)return false;
        }
    }
    return true;
}
using Box=std::array<Segment,4>;
using List=std::array<Segment,16>;
struct Options {List list;int len;};
using Groups=std::array<Options,4>;
bool pass(Box box,I h,int depth);
bool join(Box box,int stage,Groups& choices,I h,int depth){
    if(stage==4){
        if(depth==maxdepth){leaves++;return true;}
        return pass(box,h/2,depth+1);
    }
    int i=order[stage];
    for(int u=0;u<choices[i].len;u++){
        box[i]=choices[i].list[u];
        bool yes=true;
        for(int j=0;j<stage;j++)if(!ok(box[i],box[order[j]],i,order[j],h)){yes=false;break;}
        if(yes&&join(box,stage+1,choices,h,depth))return true;
    }
    return false;
}
bool pass(Box box,I h,int depth){
    if(++nodes>limit)return true;
    deep=std::max<I>(deep,depth);
    Groups choices{};
    for(int i=0;i<4;i++){
        auto old=box[i];
        int j=i^1;
        V l=sub(n[i],n[j]),t=sub(q[i],q[j]);
        for(int a=0;a<4;a++)for(int b=0;b<4;b++){
            if(old.a.x==old.b.x&&old.a.y==old.b.y&&a>b)continue;
            V x=add(old.a,{(a&1)?h:-h,(a&2)?h:-h}),y=add(old.b,{(b&1)?h:-h,(b&2)?h:-h});
            if(!site(x,h)||!site(y,h)||dist(sub(x,y),-2*h)>B*B)continue;
            I need=std::max<I>(0,T*T-dist(sub(x,y),2*h));
            if(!eps&&Wide(need)*dot(t,t)*k*k>Wide(400)*B*B*dot(l,l))continue;
            choices[i].list[choices[i].len++]={x,y,need};
        }
        if(!choices[i].len)return false;
    }
    bool changed=true;
    while(changed){
        changed=false;
        for(int i:order)for(int j:order)if(i!=j){
            Options& u=choices[i];const Options& v=choices[j];
            for(int z=u.len-1;z>=0;z--){
                int t=0;
                while(t<v.len&&!ok(u.list[z],v.list[t],i,j,h))t++;
                if(t==v.len){u.list[z]=u.list[--u.len];changed=true;}
            }
            if(!u.len)return false;
        }
    }
    return join(box,0,choices,h,depth);
}
int main(){
    for(I e:{0,20,50,100,200})for(I a:{5,3}){
        if(e&&a!=5)continue;
        eps=e;nodes=deep=leaves=0;maxdepth=7;k=a;
        bool exists=pass({},2944,1);
        std::printf("eps %d k %d nodes %d deep %d %s\n",int(e),int(a),int(nodes),int(deep),!exists?"EMPTY":leaves?"survivor":"timeout");
        std::fflush(stdout);
    }
}
