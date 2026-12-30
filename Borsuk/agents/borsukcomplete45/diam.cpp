// Maximum squared within-label distance on the rounded sample. Unscaled integers.
#include <cstdint>
#include <array>
#include <vector>
#include <iostream>
#include <fstream>
#include <string>
using I=std::int64_t;
using P=std::array<I,4>;
int main(int argc,char** argv){
    if(argc!=3)return 1;
    std::ifstream pts(argv[1]),labels(argv[2]);
    int n=0;if(!(pts>>n)||n<6||n>32000)return 2;
    std::vector<P> x(n);
    for(auto& row:x)for(I& v:row)if(!(pts>>v)||v< -10000000||v>10000000)return 3;
    std::string pattern{};
    while(labels>>pattern){
        if(int(pattern.size())!=n)return 4;
        std::array<std::vector<int>,5> blocks{};
        for(int i=0;i<n;++i){
            int c=pattern[i]-'0';
            if(c<0||c>4)return 5;
            blocks[c].push_back(i);
        }
        I worst=-1;
        int a=0,b=0;
        for(auto& block:blocks){
            if(block.empty())return 6;
            for(int i:block)for(int j:block){
                if(j>=i)break;
                I q=0;
                for(int k=0;k<4;++k){I d=x[i][k]-x[j][k];q+=d*d;}
                if(q>worst){worst=q;a=i;b=j;}
            }
        }
        std::cout<<worst<<" "<<a<<" "<<b<<"\n";
    }
    return 0;
}
