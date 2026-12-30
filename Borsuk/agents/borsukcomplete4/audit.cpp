// Input: integer grid ball centres; first k points stand for exact seed points within 2 lattice units.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using I=std::int64_t;
using P=std::array<I,4>;
constexpr I S=100000000, D2=3*S*S, eps=20*S;
static I sq(const P &x,const P &y){
    I a=0;
    for(int k=0;k<4;k++){I v=x[k]-y[k];a+=v*v;}
    return a;
}
int main(int argc,char** v){
    if(argc!=4)return 1;
    std::ifstream in(v[1]),labels(v[2]);int k=std::atoi(v[3]);
    std::string l;
    if(!(labels>>l)||k<3||k>int(l.size()))return 2;
    std::vector<P> p(l.size());
    I worst=0,diam=0,minrad=S*S;
    for(int i=0;i<int(l.size());i++){
        auto &x=p[i];
        if(l[i]<'0'||l[i]>'4')return 3;
        for(auto& a:x)if(!(in>>a)||a < -S||a>S)return 4;
        I r=sq(x,P{});
        minrad=std::min(minrad,r);
        if(i>=k&&r>S*S)return 5;
        for(int j=0;j<i;j++){
            I d=sq(x,p[j]);
            I upper=d+(j<k?eps:0);
            if(i>=k&&upper>D2){
                std::cerr<<"incompatible "<<i<<" "<<j<<" "<<upper-D2<<"\n";
                return 6;
            }
            diam=std::max(diam,d);
            if(l[i]==l[j])worst=std::max(worst,upper);
        }
    }
    std::cout<<l.size()<<" "<<worst<<" "<<diam<<" "<<minrad<<"\n";
}
