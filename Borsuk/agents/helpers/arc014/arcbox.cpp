#include <algorithm>
#include <array>
#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string_view>
#include <vector>

using I=std::int64_t;
using W=__int128_t;
using Mask=std::uint64_t;
constexpr I B=40000, T=39996, root=23552;
constexpr int depth_limit=9, limit=5000000, strips=15, bands=4;
constexpr Mask low=(Mask(1)<<strips)-1;
constexpr int first[]={0,1,4}, second[]={0,1,3,4};
struct V{I x,y; bool operator==(const V&) const=default;};
constexpr V n[]={{-65358948,166087435},{-131983281,282867889},{0,0},{322837752,-45628657},{-39440849,-160772540}};
constexpr V q[]={{-110910996,-357504481},{-19392816,425138634},{0,0},{-40754859,13692997},{436504376,-93474785}};
V operator+(V a,V b){return {a.x+b.x,a.y+b.y};}
V operator-(V a,V b){return {a.x-b.x,a.y-b.y};}
I dot(V a,V b){return a.x*b.x+a.y*b.y;}
I square(I x){return x*x;}
I dist(V a,I m){return square(std::max(I(0),std::abs(a.x)+m))+square(std::max(I(0),std::abs(a.y)+m));}
I upper(V a,V b,I m){return dot(a,b)+m*(std::abs(b.x)+std::abs(b.y));}
I gap(I a,I b,I lo,I hi){return std::max({lo-b,a-hi,I(0)});}
struct Rect{I xl,xh,yl,yh;};
I dmin(Rect a,Rect b){return square(gap(a.xl,a.xh,b.xl,b.xh))+square(gap(a.yl,a.yh,b.yl,b.yh));}
I isqrt(I v){
    I a=0,b=B+1;
    while(b-a>1){I m=(a+b)/2;if(square(m)<=v)a=m;else b=m;}
    return a;
}
I sqrt_up(I v){I a=isqrt(v);return a+(square(a)<v);}
struct Support{Mask pos,neg;};
Support operator&(Support a,Support b){return {a.pos&b.pos,a.neg&b.neg};}
bool viable(Support m){
    if(!m.pos||!m.neg)return false;
    for(int s=0;s<bands*strips;s+=strips)if(((m.pos>>s)&low)&&((m.neg>>s)&low))return true;
    return false;
}
struct Band{I hi;Rect p0;std::array<Rect,strips> pos,neg;};
std::array<Band,bands> contact{};
void init_contacts(){
    constexpr I rmin=322*B*B/1000,rmax=(B*B+2)/3;
    for(int t=0;t<bands;t++){
        const I rlo=rmin+(rmax-rmin)*t/bands;
        auto& b=contact[t];
        b.hi=rmin+(rmax-rmin)*(t+1)/bands;
        b.p0={isqrt(rlo),sqrt_up(b.hi),0,0};
        for(int s=0;s<strips;s++){
            I xl=(-33+s)*B/100,xh=xl+B/100;
            I yl=std::max(46*B/100,isqrt(rlo-square(xl)));
            I yh=std::min(56*B/100,sqrt_up(b.hi-square(xh)));
            b.pos[s]={xl,xh,yl,yh};
            b.neg[s]={xl,xh,-yh,-yl};
        }
    }
}
std::array<std::vector<Support>,depth_limit+1> cache;
constexpr Mask sentinel=Mask(1)<<63;
Support site(V a,I h,int depth){
    const I side=I(1)<<depth;
    const auto index=(a.x+root-h)/(2*h)+side*((a.y+root-h)/(2*h));
    auto& found=cache[depth][static_cast<std::size_t>(index)];
    if(found.pos!=sentinel)return found;
    found={0,0};
    I rho=dist(a,-h);
    Rect box{a.x-h,a.x+h,a.y-h,a.y+h};
    for(int t=0;t<bands;t++){
        const auto& b=contact[t];
        if(rho>b.hi||dmin(box,b.p0)>B*B)continue;
        Mask pos=0,neg=0;
        for(int s=0;s<strips;s++){
            if(dmin(box,b.pos[s])<=B*B)pos|=Mask(1)<<s;
            if(dmin(box,b.neg[s])<=B*B)neg|=Mask(1)<<s;
        }
        if(pos&&neg){
            found.pos|=pos<<(t*strips);
            found.neg|=neg<<(t*strips);
        }
    }
    return found;
}
struct Segment {V a,b;I need;Support support;};
int k,nodes,deep;
const int* order;
int count;
I sample_h;
bool ok(const Segment& x,const Segment& y,int i,int j,I h){
    if(!viable(x.support&y.support))return false;
    V l=n[i]-n[j],t=q[i]-q[j];
    for(V a:{x.a,x.b})for(V b:{y.a,y.b}){
        V d=a-b;
        if(upper(d,l,2*h)<0||dist(d,-2*h)>B*B)return false;
    }
    for(int s=0;s<2;s++){
        const Segment& u=s?y:x;
        const Segment& v=s?x:y;
        if(!u.need)continue;
        V sum=u.a+u.b;
        for(V b:{v.a,v.b}){
            V d=s?b+b-sum:sum-b-b;
            I z=upper(d,l,4*h);
            if(z<0||W(z)*z*100<W(u.need)*dot(t,t)*k*k)return false;
        }
    }
    return true;
}
using Box=std::array<Segment,5>;
Box sample;
struct Options{std::array<Segment,16> list;int len;};
using Groups=std::array<Options,5>;
bool pass(Box box,I h,int depth);
bool join(Box box,int stage,const Groups& choices,I h,int depth,Support common){
    if(stage==count){
        if(depth==depth_limit){sample=box;sample_h=h;return true;}
        return pass(box,h/2,depth+1);
    }
    int i=order[stage];
    for(int u=0;u<choices[i].len;u++){
        box[i]=choices[i].list[u];
        Support next=common&box[i].support;
        if(!viable(next))continue;
        bool yes=true;
        for(int j=0;j<stage;j++)if(!ok(box[i],box[order[j]],i,order[j],h)){yes=false;break;}
        if(yes&&join(box,stage+1,choices,h,depth,next))return true;
    }
    return false;
}
bool pass(Box box,I h,int depth){
    if(nodes==limit)return true;
    ++nodes;
    deep=std::max(deep,depth);
    Groups choices{};
    for(int idx=0;idx<count;idx++){
        int i=order[idx];
        auto old=box[i];
        for(int a=0;a<4;a++)for(int b=0;b<4;b++){
            if(old.a==old.b&&a>b)continue;
            V x=old.a+V{(a&1)?h:-h,(a&2)?h:-h},y=old.b+V{(b&1)?h:-h,(b&2)?h:-h};
            if(dist(x-y,-2*h)>B*B)continue;
            Support common=site(x,h,depth)&site(y,h,depth);
            if(!viable(common))continue;
            I need=std::max<I>(0,T*T-dist(x-y,2*h));
            bool yes=true;
            for(int jdx=0;jdx<count;jdx++)if(jdx!=idx){
                int j=order[jdx];
                V l=n[i]-n[j],t=q[i]-q[j];
                if(W(need)*dot(t,t)*k*k>W(400)*B*B*dot(l,l)){yes=false;break;}
            }
            if(yes)choices[i].list[choices[i].len++]={x,y,need,common};
        }
        if(!choices[i].len)return false;
    }
    bool changed=true;
    while(changed){
        changed=false;
        for(int a=0;a<count;a++)for(int b=0;b<count;b++)if(a!=b){
            int i=order[a],j=order[b];
            Options& u=choices[i];const Options& v=choices[j];
            for(int z=u.len-1;z>=0;z--){
                int t=0;
                while(t<v.len&&!ok(u.list[z],v.list[t],i,j,h))++t;
                if(t==v.len){u.list[z]=u.list[--u.len];changed=true;}
            }
            if(!u.len)return false;
        }
    }
    return join(box,0,choices,h,depth,{~Mask(0),~Mask(0)});
}
int main(int argc,char** argv){
    using namespace std::literals;
    if(argc!=3){std::fputs("usage: arcbox {014|0134} {10|7|5}\n",stderr);return EXIT_FAILURE;}
    auto rows=std::string_view(argv[1]),coef=std::string_view(argv[2]);
    if(rows=="014"sv){order=first;count=3;}
    else if(rows=="0134"sv){order=second;count=4;}
    else return EXIT_FAILURE;
    if(coef=="10"sv)k=10;
    else if(coef=="7"sv)k=7;
    else if(coef=="5"sv)k=5;
    else return EXIT_FAILURE;
    init_contacts();
    for(int d=1;d<=depth_limit;d++)cache[d].resize(std::size_t(1)<<(2*d),{sentinel,0});
    bool stopped=pass({},root/2,1);
    std::printf("rows %s eps 0 k %d nodes %d depth %d %s",argv[1],k,nodes,deep,!stopped?"EMPTY":sample_h?"LEAF":"CAP");
    if(sample_h){
        std::printf(" h=%" PRId64,sample_h);
        for(int j=0;j<count;j++){
            int i=order[j];
            const auto& s=sample[i];
            std::printf(" %d:(%" PRId64 ",%" PRId64 ");(%" PRId64 ",%" PRId64 ")",i,s.a.x,s.a.y,s.b.x,s.b.y);
        }
    }
    std::putchar('\n');
}
