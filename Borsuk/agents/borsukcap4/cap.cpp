// Proposal optimizer, integer exact evaluation of every recorded final set.
#include <cstdint>
#include <array>
#include <vector>
#include <algorithm>
#include <iostream>
#include <cmath>
#include <numeric>
#include <random>
#include <limits>
using Z=std::int64_t;
using Wide=__int128;
using P=std::array<Z,4>;
using W=std::array<Z,5>;
constexpr Z N=10000000;
constexpr Z L=100000000;
using Sites=std::array<P,5>;
struct Edge{Z d=0;int a=0,b=0;};
struct Result{Z d=0;W off{};W heights{};int slope=0;};
struct Model{
    int n=0,k=0,tilt=0;
    Z low=9670000;
    Sites sites{};
    std::vector<P> x;
    std::vector<W> scores;
    std::vector<Edge> edges;
    std::vector<int> owners;
    std::mt19937 rng{12};
    static Z dot(const P& a,const P& b){
        Z v=0;
        for(int i=0;i<4;i++)v+=a[i]*b[i];
        return v;
    }
    void read(){
        if(!(std::cin>>n>>k)||n>18000||n<5||k<4||k>5)std::abort();
        x.resize(n);scores.resize(n);owners.resize(n);
        for(int i=0;i<k;i++)for(auto& u:sites[i])
            if(!(std::cin>>u)||u< -L||u>L)std::abort();
        for(int i=0;i<n;++i){
            for(auto& u:x[i])if(!(std::cin>>u)||u< -N||u>N)std::abort();
            for(int j=0;j<k;j++)scores[i][j]=dot(x[i],sites[j]);
        }
        // All lattice rows, including rounded copies. Score strips are audited separately.
        edges.reserve(3500000);
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            P u{};
            for(int t=0;t<4;t++)u[t]=x[i][t]-x[j][t];
            Z v=dot(u,u);
            if(v>=low*low)edges.push_back({v,i,j});
            if(edges.size()>7500000)std::abort();
        }
        std::sort(edges.begin(),edges.end(),[](auto& a,auto& b){return a.d>b.d;});
    }
    void setup(const W& off,int slope){
        for(int i=0;i<n;i++){
            int top=0;
            if(k==4&&slope){
                scores[i][4]=Z(slope)*x[i][3];
                if(tilt)scores[i][4]+=(tilt>0?1:-1)*scores[i][std::abs(tilt)-1]/2;
            }
            for(int j=1;j<k+int(k==4&&slope);j++)
                if(scores[i][j]+off[j]>scores[i][top]+off[top])top=j;
            owners[i]=top;
        }
    }
    Z conflict()const{
        for(auto [d,i,j]:edges)if(owners[i]==owners[j])return d;
        return low*low;
    }
    void pressure(W& off,int slope,Z limit,double rate,int maxpairs){
        setup(off,slope);
        std::array<double,5> g{};
        int count=0;
        auto penalty=[&](int i,int c){
            int second=c==0?1:0;
            for(int l=0;l<5;l++)if(c!=l&&scores[i][l]+off[l]>scores[i][second]+off[second])second=l;
            return std::pair<Z,int>{scores[i][c]+off[c]-scores[i][second]-off[second],second};
        };
        for(auto [d,i,j]:edges){
            if(d<=limit)break;
            if(owners[i]!=owners[j])continue;
            int c=owners[i];
            auto [gap,r]=std::min(penalty(i,c),penalty(j,c));
            double f=double(d-limit)*(double(gap)+1.e12);
            g[c]+=f;g[r]-=f;
            if(++count>=maxpairs)break;
        }
        double norm=0;
        for(double v:g)norm+=v*v;
        if(norm>0){
            norm=std::sqrt(norm);
            for(int j=0;j<5;j++)off[j]=std::clamp<Z>(off[j]-std::llround(rate*g[j]/norm),-500000000000000LL,500000000000000LL);
        }
    }
    Result opt(int slope,int steps,W init={}){
        W w=init;
        Result best{N*N*2,init,{},slope};
        for(int i=0;i<steps;i++){
            setup(w,slope);
            Z d=conflict();
            if(d<best.d){best.d=d;best.off=w;}
            if(best.d<=low*low)break;
            double f=double(i)/steps;
            Z gate=std::max(9250000LL*9250000LL,best.d-Z(2500000000000.*std::pow(.04,f)));
            pressure(w,slope,gate,4.e13*std::pow(.014,f),130);
        }
        return best;
    }
    Result cutoff(W off,int sign,bool multi){
        setup(off,0);
        auto works=[&](Z limit,W& h){
            h.fill(-N-1);
            size_t end=0;
            for(auto [d,i,j]:edges){
                if(d<=limit)break;
                ++end;
                if(owners[i]==owners[j]){
                    int l=multi?owners[i]:0;
                    h[l]=std::max(h[l],std::min(sign*x[i][3],sign*x[j][3]));
                }
            }
            if(!multi)h.fill(h[0]);
            for(size_t a=0;a<end;a++){
                const auto& g=edges[a];
                if(sign*x[g.a][3]<=h[owners[g.a]]&&sign*x[g.b][3]<=h[owners[g.b]])return false;
            }
            return true;
        };
        // For each conflict, free one of the endpoints on the low side.
        W h{},solution{};
        Z left=9670000LL*9670000LL-1,right=N*N;
        if(!works(right,solution))std::abort();
        while(right-left>25000000000LL){
            Z mid=(left+right)/2;
            if(works(mid,h)){right=mid;solution=h;}
            else left=mid;
        }
        return Result{right,off,solution,sign};
    }
    Result cap(W start,bool multi,int trials){
        Result best{N*N*2,{},{},0};
        std::normal_distribution<double> gauss;
        for(int j=0;j<trials;j++){
            W u=j==1?start:best.off;
            if(j==0)u.fill(0);
            if(j>=2)for(int i=0;i<4;i++)
                u[i]=std::clamp<Z>(u[i]+std::llround(gauss(rng)*3.e13*std::pow(.04,double(j)/trials)),-500000000000000LL,500000000000000LL);
            for(int s:{1,-1}){
                Result v=cutoff(u,s,multi);
                if(v.d<best.d)best=v;
            }
        }
        return best;
    }
    void emit(const char* type,Result best){
        std::cout<<type<<" "<<best.slope;
        for(auto v:best.off)std::cout<<" "<<v;
        for(auto v:best.heights)std::cout<<" "<<v;
        std::cout<<"\n";
    }
    void tilted(){
        if(k!=4)std::abort();
        Result best{N*N*2,{},{},0};
        int chosen=0;
        for(int t:{0,1,-1,2,-2,3,-3,4,-4}){
            tilt=t;
            for(int rate:{60000000,45000000,80000000,30000000,120000000}){
                for(int sign:{1,-1}){
                    Result candidate=opt(rate*sign,48);
                    if(candidate.d<best.d){
                        best=candidate;
                        chosen=t;
                    }
                    if(best.d<=low*low)break;
                }
                if(best.d<=low*low)break;
            }
            if(t==0)emit("pure",best);
            if(best.d<=low*low)break;
        }
        best.heights[0]=chosen;
        emit("tilted",best);
    }
    void run(){
        if(k==5){
            emit("nearest",Result{});
            emit("weighted",opt(0,200));
            return;
        }
        emit("cap",cap({},false,1));
        emit("per",cap({},true,1));
        Result axis{2*N*N,{},{},0};
        for(int s:{1,-1}){
            Result v=opt(s*60000000,95);
            if(v.d<axis.d)axis=v;
        }
        emit("axis",axis);
        Result free=axis;
        for(int a:{30000000,120000000,200000000})for(int s:{1,-1}){
            Result v=opt(s*a,65);
            if(v.d<free.d)free=v;
        }
        emit("free",free);
        auto off=free.off;
        off[4]=0;
        emit("shift",cap(off,false,24));
    }
};
int main(int argc,char**){
    Model m{};
    if(argc>1)m.low=9460000;
    m.read();
    if(argc>1)m.tilted();
    else m.run();
    return 0;
}
