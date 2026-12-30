// Extend a compatible core by greedily saturating successive rays. Replay rounded samples independently.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <random>
#include <vector>
using P=std::array<double,4>;
static double dot(const P& x,const P& y){
    double s=0; for(int i=0;i<4;i++)s+=x[i]*y[i];return s;
}
static P scale(P x,double k){for(double& a:x)a*=k;return x;}
static P axis(P x){return scale(x,1/std::sqrt(dot(x,x)));}
int main(int argc,char** v){
    if(argc!=7)return 1;
    double R=std::sqrt(3*std::atof(v[6]));
    if(!(R>.9&&R<1.10))return 1;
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
    if(x.size()<4||int(x.size())>N||N>32000)return 3;
    int k=int(x.size());
    for(int i=k;i<N;i++){
        P n{};
        for(auto& d:n)d=normal();
        if(kind==1&&(i-k)%9<2){
            if(i%2)n[0]=n[1]=0;
            else n[2]=n[3]=0;
        }
        if(kind>=2&&i-k<64){
            // Cluster the early directions around antipodes of the contacts;
            // this biases the exposure of future caps in the completion.
            int a=(i-k)%k;
            for(int j=0;j<4;j++)n[j]=.12*n[j]-x[a][j];
        }
        n=axis(n);
        if(kind==3&&(i-k)%2==1)n=scale(axis(x.back()),-1);
        double best=R;
        for(int j=0;j<i;j++){
            double d=dot(x[j],n);
            if(best*best-2*d*best+sq[j]>3)best=d+std::sqrt(d*d+3-sq[j]);
        }
        push(scale(n,best));
    }
    return out.good()?0:4;
}
