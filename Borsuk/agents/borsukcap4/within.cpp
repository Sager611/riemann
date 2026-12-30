// Exact worst-pair audit, including any permitted co-winners.
#include <cstdint>
#include <array>
#include <vector>
#include <iostream>
using Z=std::int64_t;
using P=std::array<Z,4>;
constexpr Z N=10000000;
int main(){
    int n=0;if(!(std::cin>>n)||n<6||n>18000)return 1;
    std::vector<P> x(n);
    for(P& p:x)for(Z& u:p)if(!(std::cin>>u)||u< -N||u>N)return 2;
    std::vector<int> masks(n);
    while(std::cin>>masks[0]){
        for(int i=1;i<n;i++)if(!(std::cin>>masks[i])||masks[i]<1||masks[i]>31)return 3;
        Z best=-1;int a=0,b=0;
        for(int i=1;i<n;i++)for(int j=0;j<i;j++)if(masks[i]&masks[j]){
            Z q=0;
            for(int t=0;t<4;t++){Z z=x[i][t]-x[j][t];q+=z*z;}
            if(q>best){best=q;a=i;b=j;}
        }
        std::cout<<best<<" "<<a<<" "<<b<<"\n";
    }
    return 0;
}
