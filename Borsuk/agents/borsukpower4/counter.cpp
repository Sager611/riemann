#include <iostream>
#include <array>
#include <vector>
#include <cstdint>
#include <algorithm>
using Z=std::int64_t;
using P=std::array<Z,4>;
int main(){
    int n;if(!(std::cin>>n)||n<80||n>16384)return 1;
    std::vector<P>x(n);
    for(P&p:x)for(Z&z:p)if(!(std::cin>>z)||std::abs(z)>640000000)return 2;
    for(;;){
        std::array<std::array<Z,5>,5>w{};
        for(auto&r:w)for(Z&z:r){
            if(!(std::cin>>z))return 0;
            if(std::abs(z)>100000000)return 3;
        }
        std::array<std::vector<int>,5>sets{};
        for(int i=0;i<n;++i){
            std::array<Z,5>b{};
            for(int j=0;j<5;++j){
                Z y=w[j][4]*1000000000;
                for(int l=0;l<4;++l)y+=w[j][l]*x[i][l];
                b[j]=y;
            }
            Z m=*std::max_element(b.begin(),b.end());
            for(int j=0;j<5;++j)if(b[j]==m)sets[j].push_back(i);
        }
        for(const auto&a:sets){
            Z top=0;int u=0,v=0;
            for(std::size_t i=1;i<a.size();++i)for(std::size_t j=0;j<i;++j){
                Z d=0;
                for(int t=0;t<4;t++){Z h=x[a[i]][t]-x[a[j]][t];d+=h*h;}
                if(d>top){top=d;u=a[i];v=a[j];}
            }
            std::cout<<top<<' '<<u<<' '<<v<<' ';
        }
        std::cout<<std::endl;
    }
}