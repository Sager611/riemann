// Integer verification of all pair distances by bounding pairs of boxes.
#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
#include <vector>
namespace {
using I=std::int64_t;
using P=std::array<I,4>;
constexpr I scale=I(1)<<30;
struct Box{
    P l{},h{};
    int s=0,e=0,a=-1,b=-1;
};
I sq(I x){return x*x;}
struct Check{
    const P* x;
    std::vector<int> order;
    std::vector<Box> boxes;
    explicit Check(const P* data,int n):x(data),order(n){
        std::iota(order.begin(),order.end(),0);
        build(0,n);
    }
    int build(int s,int e){
        Box b;
        b.l=x[order[s]];b.h=b.l;b.s=s;b.e=e;
        for(int i=s+1;i<e;i++)for(int j=0;j<4;j++){
            b.l[j]=std::min(b.l[j],x[order[i]][j]);
            b.h[j]=std::max(b.h[j],x[order[i]][j]);
        }
        int id=static_cast<int>(boxes.size());
        boxes.push_back(b);
        if(e-s>12){
            int k=0;
            for(int j=1;j<4;j++)if(b.h[j]-b.l[j]>b.h[k]-b.l[k])k=j;
            int m=(s+e)/2;
            std::nth_element(order.begin()+s,order.begin()+m,order.begin()+e,
                            [this,k](int i,int j){return x[i][k]<x[j][k];});
            int a=build(s,m),c=build(m,e);
            boxes[id].a=a;boxes[id].b=c;
        }
        return id;
    }
    bool pair(int i,int j,I lim)const{
        const Box& a=boxes[i];const Box& b=boxes[j];
        I hi=0;
        for(int k=0;k<4;k++)hi+=std::max(sq(a.h[k]-b.l[k]),sq(a.l[k]-b.h[k]));
        if(hi<=lim)return true;
        if(a.a<0&&b.a<0){
            for(int s=a.s;s<a.e;s++)for(int t=b.s;t<b.e;t++){
                I z=0;
                for(int k=0;k<4;k++)z+=sq(x[order[s]][k]-x[order[t]][k]);
                if(z>lim)return false;
            }
            return true;
        }
        if(i==j)return pair(a.a,a.a,lim)&&pair(a.a,a.b,lim)&&pair(a.b,a.b,lim);
        if(b.a<0||(a.a>=0&&a.e-a.s>=b.e-b.s))return pair(a.a,j,lim)&&pair(a.b,j,lim);
        return pair(i,b.a,lim)&&pair(i,b.b,lim);
    }
};
}
extern "C" int exactdiam(int n,const P* x,I slack){
    if(n<=0||n>1000000||slack<0||slack>=scale)return 0;
    for(int i=0;i<n;i++)for(I v:x[i])if(v < -5*scale/8||v > 5*scale/8)return 0;
    return Check(x,n).pair(0,0,sq(scale-slack));
}
