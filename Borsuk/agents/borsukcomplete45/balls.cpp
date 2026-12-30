// Learn an ordered union-complement cover using only sites from the sample.
// Every ball has common radius. Reject malformed, unbounded inputs.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using Z=std::int64_t;
using Pt=std::array<Z,4>;
constexpr Z M=10000000;
using Sites=std::vector<int>;
using Cloud=std::vector<Pt>;
static Z d2(const Pt& a,const Pt& b){
    Z s=0;
    for(int k=0;k<4;k++){Z u=a[k]-b[k];s+=u*u;}
    return s;
}
struct Edge{Z d=0;int a=-1,b=-1;};
static Edge far(const Cloud& x,const Sites& mask){
    Edge e{};
    for(int i:mask)for(int j:mask){
        if(i==j)break;
        Z d=d2(x[i],x[j]);
        if(e.d<d)e={d,i,j};
    }
    return e;
}
static std::pair<int,Z> fit(const Cloud& x,const Sites& train,Sites& rem,Sites& selected,Z limit,Z gate){
    Sites group;
    std::set_intersection(train.begin(),train.end(),rem.begin(),rem.end(),std::back_inserter(group));
    if(group.empty())return {0,0};
    Sites box=rem;
    for(int step=0;step<180;++step){
        auto [d,a,b]=far(x,box);
        if(d<=limit){
            Sites next;
            std::set_difference(rem.begin(),rem.end(),box.begin(),box.end(),std::back_inserter(next));
            rem.swap(next);
            return {1,d};
        }
        // Exclude the less compatible endpoint. Pick a site that maximises
        // the exclusion margin to eliminate nearby bad pairs at once.
        Z score=-1;int site=-1;
        for(int p:group){
            Z value=std::max(d2(x[p],x[a]),d2(x[p],x[b]));
            if(value>score){score=value;site=p;}
        }
        if(score<=gate)return {0,d};
        selected.push_back(site);
        box.erase(std::remove_if(box.begin(),box.end(),[&](int i){return d2(x[i],x[site])>gate;}),box.end());
    }
    return {0,0};
}
int main(int argc,char** argv){
    if(argc!=5)return 1;
    std::ifstream pts(argv[1]),labels(argv[2]);
    int n=0;if(!(pts>>n)||n<6||n>32000)return 2;
    Cloud x(n);
    for(auto& row:x)for(Z& v:row)if(!(pts>>v)||v< -M||v>M)return 3;
    std::string lab;
    if(!(labels>>lab)||int(lab.size())!=n)return 4;
    std::array<Sites,5> groups{};
    for(int i=0;i<n;++i){int c=lab[i]-'0';if(c<0||c>=5)return 5;groups[c].push_back(i);}
    int threshold=std::stoi(argv[3]),radius=std::stoi(argv[4]);
    if(threshold>10000||threshold<8000||radius>threshold||radius<8000)return 6;
    Z limit=Z(threshold)*threshold*1000000,gate=Z(radius)*radius*1000000;
    std::stable_sort(groups.begin(),groups.end(),[](auto& a,auto& b){return a.size()>b.size();});
    Sites rem(n);
    std::iota(rem.begin(),rem.end(),0);
    std::array<Sites,4> sites{};
    Z worst=0;
    for(int c=0;c<4;++c){
        auto [ok,d]=fit(x,groups[c],rem,sites[c],limit,gate);
        if(!ok)return 7;
        worst=std::max(worst,d);
        std::cout<<sites[c].size();
        for(int p:sites[c])std::cout<<" "<<p;
        std::cout<<"\n";
    }
    worst=std::max(worst,far(x,rem).d);
    if(worst>limit)return 8;
    std::cout<<worst<<"\n";
}
