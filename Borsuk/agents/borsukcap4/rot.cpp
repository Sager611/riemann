// Count failures for two thresholds. Integer scores on rounded centred regular frames.
#include <cstdint>
#include <array>
#include <vector>
#include <algorithm>
#include <iostream>
using Z=std::int64_t;
using P=std::array<Z,4>;
constexpr Z N=10000000;
struct Edge{int i=0,j=0; Z sq=0;};
struct Win{int mask=0; int top=0;};
static Z dot(const P& x,const P& y){
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]+x[3]*y[3];
}
int main(){
    int n=0,k=0,r=0;
    if(!(std::cin>>n>>k>>r)||n<6||n>18000||k<4||k>5||r<1||r>4096)return 1;
    std::vector<P> x(n);
    for(P& p:x)for(Z& u:p)if(!(std::cin>>u)||u< -N||u>N)return 2;
    constexpr Z A=9999000,B=9950000;
    std::vector<Edge> e;
    for(int i=1;i<n;i++)for(int j=0;j<i;j++){
        P d{};
        for(int t=0;t<4;t++)d[t]=x[i][t]-x[j][t];
        Z v=dot(d,d);
        if(v>=(B-42)*(B-42))e.push_back({i,j,v});
        if(e.size()>1600000)return 3;
    }
    std::sort(e.begin(),e.end(),[](auto& a,auto& b){return a.sq>b.sq;});
    std::array<int,6> counts{};
    for(int t=0;t<r;t++){
        std::array<P,5> w{};
        for(auto& row:w)for(Z& z:row)if(!(std::cin>>z)||z< -100000000||z>100000000)return 4;
        std::vector<Win> y(n);
        auto winner=[&](int i){
            if(!y[i].mask){
                Z top=0;
                std::array<Z,5> s{};
                for(int l=0;l<5;l++){s[l]=dot(x[i],w[l]);if(l==0||s[l]>top){top=s[l];y[i].top=l;}}
                Z tol=400000000LL+(i<k?8400000000LL:0LL);
                for(int l=0;l<5;l++)if(s[l]+tol>=top)y[i].mask|=1<<l;
            }
            return y[i];
        };
        bool low=true,high=true,lower=true,upper=true,nom=true,nom2=true;
        for(auto [i,j,v]:e){
            if(!upper&&v<(A-42)*(A-42))break;
            if(!high&&!upper)break;
            Win a=winner(i),b=winner(j);
            bool same=(a.mask&b.mask)!=0;
            if(same){
                Z m=(i<k?21:0)+(j<k?21:0);
                if(v>=(B-m)*(B-m))lower=false;
                if(v>=(A-m)*(A-m))low=false;
                if(v>=B*B&&a.top==b.top)nom2=false;
                if(v>=A*A&&a.top==b.top)nom=false;
                if(a.mask==b.mask&&!(a.mask&(a.mask-1))){
                    if(v>=A*A)high=false;
                    if(v>=B*B)upper=false;
                }
            }
        }
        counts[0]+=low;counts[1]+=nom;counts[2]+=high;
        counts[3]+=lower;counts[4]+=nom2;counts[5]+=upper;
    }
    std::cout<<e.size();
    for(auto val:counts)std::cout<<" "<<val;
    std::cout<<"\n";
}
