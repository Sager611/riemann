// Robust ordered halfspaces: each exact point can have several possible colours.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using I=std::int64_t;
using P=std::array<I,4>;
constexpr I S=100000000;
int main(int argc,char** v){
    if(argc!=4)return 1;
    std::ifstream in(v[1]),fit(v[2]);
    int k=std::stoi(v[3]),count=0;
    std::array<std::vector<std::pair<P,I>>,4> planes;
    for(auto& set:planes){
        int n;
        if(!(fit>>n)||n<0||n>53)return 2;
        count+=n;
        while(n--){
            P p;I h;
            for(I& a:p)if(!(fit>>a)||a< -2*S||a>2*S)return 3;
            if(!(fit>>h)||h< -10*S*S||h>10*S*S)return 4;
            set.emplace_back(p,h);
        }
    }
    if(count>53)return 5;
    I worst=0;
    std::array<std::vector<std::pair<P,int>>,5> part;
    for(int i=0;i<16384;i++){
        P x;
        for(auto& a:x)if(!(in>>a)||a< -S||a>S)return 6;
        for(int j=0;j<=4;j++){
            bool can=true,must=true;
            if(j<4)for(auto& [p,h]:planes[j]){
                I d=-h,e=0;
                for(int s=0;s<4;s++){d+=p[s]*x[s];e+=std::abs(p[s]);}
                if(i>=k)e=0;
                if(d>e)can=false;
                if(d> -e)must=false;
            }
            if(can){
                for(auto& [y,l]:part[j]){
                    I d=0;
                    for(int s=0;s<4;s++){I a=x[s]-y[s];d+=a*a;}
                    if(l<k)d+=20*S;
                    if(d>worst)worst=d;
                }
                part[j].emplace_back(x,i);
            }
            if(must)break;
        }
    }
    std::cout<<count<<" "<<worst<<"\n";
    return worst<=3*(938*S/1000)*(938*S/1000)?0:7;
}
