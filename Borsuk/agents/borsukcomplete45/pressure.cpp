// Numerical separation oracle. Emit far conflicts including near ties.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
using P=std::array<double,4>;
using W=std::array<double,5>;
struct Member{int i;int competitor;double slack;};
int main(){
    int n=0;if(std::scanf("%d",&n)!=1||n<5||n>32000)return 1;
    std::vector<P> x(n);
    for(P& p:x)for(double& d:p)if(std::scanf("%lf",&d)!=1)return 2;
    double threshold=0,eps=0;
    while(std::scanf("%lf%lf",&threshold,&eps)==2){
        std::array<W,5> weights{},grad{};
        for(W& w:weights)for(double& v:w)if(std::scanf("%lf",&v)!=1)return 3;
        std::array<std::vector<Member>,5> cloud{};
        for(int i=0;i<n;++i){
            W s{};
            for(int c=0;c<5;++c){
                s[c]=weights[c][4];
                for(int j=0;j<4;++j)s[c]+=weights[c][j]*x[i][j];
            }
            int top=int(std::max_element(s.begin(),s.end())-s.begin());
            int alt=top==0?1:0;
            for(int k=0;k<5;++k)if(k!=top&&s[k]>s[alt])alt=k;
            for(int c=0;c<5;++c){
                int j=c==top?alt:top;
                double slack=s[c]-s[j];
                if(slack> -eps)cloud[c].push_back({i,j,slack});
            }
        }
        double high=0,loss=0;
        int violations=0;
        for(int c=0;c<5;++c){
            auto& g=cloud[c];
            for(int i=0;i<int(g.size());++i){
                auto a=g[i];
                auto u=x[a.i];
                for(int j=0;j<i;++j){
                    auto b=g[j];
                    auto v=x[b.i];
                    double d=0;
                    for(int k=0;k<4;++k){double t=u[k]-v[k];d+=t*t;}
                    const auto m=a.slack<b.slack?a:b;
                    if(m.slack>=0)high=std::max(high,d);
                    if(d<threshold*threshold)continue;
                    violations+=m.slack>=0;
                    double val=m.slack+eps;
                    double mult=(d-threshold*threshold)*val;
                    loss+=mult*val;
                    for(int t=0;t<5;++t){
                        double q=mult*(t==4?1.:x[m.i][t]);
                        grad[c][t]+=q;
                        grad[m.competitor][t]-=q;
                    }
                }
            }
        }
        std::printf("%.12g %.12g %d",high,loss,violations);
        for(auto& row:grad)for(double v:row)std::printf(" %.14g",v);
        std::printf("\n");std::fflush(stdout);
    }
    return 0;
}
