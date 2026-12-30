// Independent lattice checks for every prefix, not a proof of continuum upper bounds.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using I=std::int64_t;
constexpr I M=10000000;
constexpr I square(I x){return x*x;}
static void require(bool b){if(!b)throw std::runtime_error("invalid sample");}

template<int N> void replay(int n,int core,I cap){
    using P=std::array<std::int32_t,N>;
    std::ifstream in("cloud",std::ios::binary);
    std::vector<P> x(n);
    require(sizeof(P)==N*4);
    in.read(reinterpret_cast<char*>(x.data()),n*sizeof(P));require(bool(in));
    std::vector<I> radius(n),farthest(n);
    for(int i=0;i<n;i++){
        for(I q:x[i]){require(-M<=q&&q<=M);radius[i]+=square(q);}
        require(radius[i]<=cap);
    }
    int old=0,k;
    I want,upper,d=0;
    std::string labels;
    while(std::cin>>k>>want>>upper>>labels){
        require(old<k&&k<=n&&int(labels.size())==k);
        for(char c:labels)require('0'<=c&&c<='0'+N);
        I got=0;
        for(int i=0;i<k;i++){
            for(int j=0;j<i;j++){
                if(i<old&&labels[i]!=labels[j])continue;
                I z=0;
                for(int l=0;l<N;l++)z+=square(I(x[i][l])-x[j][l]);
                d=std::max(d,z);
                farthest[i]=std::max(farthest[i],z);
                farthest[j]=std::max(farthest[j],z);
                if(labels[i]==labels[j])got=std::max(got,z);
            }
        }
        for(int i=core;i<k;i++)
            require(farthest[i]>=square(M-50)||cap-radius[i]<100*M);
        require(d<=M*M&&d==want&&got==upper);old=k;
    }
    require(old==n);
}
int main(){
    int dim,n,k;I r;
    if(!(std::cin>>dim>>n>>k>>r))return 1;
    require(n>0&&n<=32768&&k>0&&k<=n&&r>0&&r<M*M);
    if(dim==5)replay<5>(n,k,r);
    else if(dim==6)replay<6>(n,k,r);
    else return 1;
}
