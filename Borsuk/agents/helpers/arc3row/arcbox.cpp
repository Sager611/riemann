// Three-row variant of ../../borsukdirect4/arcbox.cpp; all tests are integral.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cinttypes>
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
constexpr I limit=1000000;
constexpr int maxdepth=7;
constexpr int label[]={0,1,2,4};
constexpr int triples[][3]={{0,1,2},{0,1,3},{0,2,3},{1,2,3}};
I k,nodes,deep,eps;
std::array<int,3> order;
I sample_h;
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
Box sample;
using List=std::array<Segment,16>;
struct Options {List list;int len;};
using Groups=std::array<Options,4>;
bool pass(Box box,I h,int depth);
bool join(Box box,int stage,Groups& choices,I h,int depth){
    if(stage==int(order.size())){
        if(depth==maxdepth){sample=box;sample_h=h;return true;}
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
    if(nodes==limit)return true; // Stop, not EMPTY; sample_h remains zero.
    ++nodes;
    deep=std::max<I>(deep,depth);
    Groups choices{};
    for(int i:order){
        auto old=box[i];
        int j=i^1;
        if(std::find(order.begin(),order.end(),j)==order.end())
            j=order[0]==i?order[1]:order[0];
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
int main(int argc,char** argv){
    if(argc>2||(argc==2&&std::strcmp(argv[1],"--eps50")!=0)){
        std::fputs("usage: arcbox [--eps50]\n",stderr);
        return EXIT_FAILURE;
    }
    eps=argc==2?50:0;
    for(auto& triple:triples)for(I a:{10,7,5}){
        std::copy_n(triple,order.size(),order.begin());
        nodes=deep=sample_h=0;k=a;
        bool stopped=pass({},2944,1);
        std::printf("rows %d%d%d eps %d k %d nodes %d depth %d %s",label[order[0]],label[order[1]],label[order[2]],int(eps),int(k),int(nodes),int(deep),!stopped?"EMPTY":sample_h?"LEAF":"CAP");
        if(sample_h){
            std::printf(" h=%" PRId64,sample_h);
            for(int i:order){
                const auto& s=sample[i];
                std::printf(" %d:(%" PRId64 ",%" PRId64 ");(%" PRId64 ",%" PRId64 ")",label[i],s.a.x,s.a.y,s.b.x,s.b.y);
            }
        }
        std::putchar('\n');
        std::fflush(stdout);
    }
}
