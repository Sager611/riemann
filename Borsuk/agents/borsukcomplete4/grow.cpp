// Extend a compatible core by greedily saturating successive rays. Replay rounded samples independently.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <random>
#include <vector>
using P=std::array<double,4>;
static double dot(const P& x,const P& y){
    double s=0; for(int i=0;i<4;i++)s+=x[i]*y[i];return s;
}
static constexpr double D=1.7320508075688772935;
static P scale(P x,double k){for(double& a:x)a*=k;return x;}
static P axis(P x){return scale(x,1/std::sqrt(dot(x,x)));}
static P rev(const P& n){
    // Revolve the Reuleaux triangle, returning the radial point on its boundary.
    double d=std::min(n[0],-.5*n[0]-.5*D*std::sqrt(std::max(0.,1-n[0]*n[0])));
    return scale(n,d+std::sqrt(d*d+2));
}
int main(int argc,char** v){
    if(argc!=6)return 1;
    int N=std::atoi(v[3]),seed=std::atoi(v[4]),kind=std::atoi(v[5]);
    std::ifstream in(v[1]);std::ofstream out(v[2]);if(!in||!out)return 2;
    std::mt19937 gen(seed);
    auto normal=[&](){
        // Deterministic across standard libraries.
        double u=(gen()+.5)/4294967296.,z=(gen()+.5)/4294967296.;
        return std::sqrt(-2*std::log(u))*std::cos(6.283185307179586*z);
    };
    std::vector<P> x;
    std::vector<double> sq;
    auto push=[&](P p){
        x.push_back(p);sq.push_back(dot(p,p));
        for(auto d:p)out<<std::setprecision(17)<<d<<" ";
        out<<"\n";
    };
    P p{};
    while(in>>p[0]>>p[1]>>p[2]>>p[3])push(p);
    if(x.size()<3||int(x.size())>N)return 3;
    int k=int(x.size());
    for(int i=k;i<N;i++){
        P n{};
        for(auto& d:n)d=normal();
        if((i-k)%23==7)n[0]=n[1]=0;
        if((i-k)%23==12)n[2]=n[3]=0;
        n=axis(n);
        if(kind==1){push(rev(n));continue;}
        double best=1;
        for(int j=0;j<i;j++){
            double d=dot(x[j],n);
            if(best*best-2*d*best+sq[j]>3)best=d+std::sqrt(d*d+3-sq[j]);
        }
        push(scale(n,best));
    }
    return out.good()?0:4;
}
