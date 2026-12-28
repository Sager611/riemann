// Six-colour stress test. Adapted from ../borsukchord4/dense.cpp and
// ../borsukpart5/local.cpp. Integer samples; no continuum inference.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using P = array<double,5>;
using Pt = array<int64_t,5>;
using Labels = vector<int>;
using Word = uint64_t;
constexpr int scale=10000000;
struct Body {
    int m,d;
    double r;
    vector<P> sites;
};
static double dot(P a,P b){
    double t=0;
    for(int i=0;i<5;i++) t+=a[i]*b[i];
    return t;
}
static P unit(P a) {
    double t=sqrt(dot(a,a));
    for(auto &x:a)x/=t;
    return a;
}
static vector<Pt> sample(const Body& body,int n,int seed) {
    mt19937_64 g(seed);
    normal_distribution<double> gauss;
    vector<Pt> result;
    double r=body.r,R=sqrt(r);
    auto push=[&](P x){
        Pt point;
        for(int i=0;i<5;i++)point[i]=llround(x[i]*(1-2e-6)*scale);
        result.push_back(point);
    };
    for(auto v:body.sites)push(v);
    for(int k=int(result.size());k<n;){
        P x{};
        for(int i=0;i<body.d;i++)x[i]=gauss(g);
        bool seam=!body.sites.empty()&&k%3==0;
        if(seam){
            P p=body.sites[g()%body.sites.size()];
            double h=(r+dot(p,p)-1)/(2*R*sqrt(dot(p,p)));
            if(abs(h)>=1) continue;
            P b=unit(p);
            double a=dot(x,b);
            for(int j=0;j<5;j++) x[j]-=a*b[j];
            x=unit(x);
            for(int j=0;j<5;j++) x[j]=x[j]*sqrt(1-h*h)+h*b[j];
        } else x=unit(x);
        double radius=R;
        for(auto p:body.sites){
            double t=dot(p,x);
            radius=min(radius,t+sqrt(t*t+1-dot(p,p)));
        }
        if(seam&&radius<R-1e-8)continue;
        for(auto &z:x)z*=radius;
        push(x);
        k++;
    }
    return result;
}
static int64_t dist2(const Pt& x,const Pt& y) {
    int64_t s=0;
    for(int i=0;i<5;i++){
        int64_t w=x[i]-y[i];
        s+=w*w;
    }
    return s;
}
static int warm(const Pt& v,int dim) {
    if(dim==2){
        double t=atan2(double(v[0]),double(v[1]))+acos(-1.);
        return min(5,int(3*t/acos(-1.)));
    }
    if(dim==3){
        int j=0;
        for(int i=1;i<3;i++)if(abs(v[i])>abs(v[j]))j=i;
        return 2*j+int(v[j]<0);
    }
    array<double,6> x{};
    for(int i=1;i<6;i++){
        double t=v[i-1]/sqrt(i*(i+1.));
        for(int j=0;j<i;j++)x[j]+=t;
        x[i]-=i*t;
    }
    return int(max_element(x.begin(),x.end())-x.begin());
}
static int score(const vector<Pt>& p,const Labels& c) {
    int64_t z=0;
    for(int i=0;i<int(c.size());i++)
        for(int j=0;j<i;j++)if(c[i]==c[j])z=max(z,dist2(p[i],p[j]));
    return int(ceil(sqrt(double(z))/10000));
}
static bool tabu(const vector<Pt>& p, Labels& labels,int threshold,int limit,mt19937_64& g) {
    int n=int(p.size()),blocks=(n+63)/64;
    vector<Word> graph(size_t(n)*blocks);
    vector<array<int,6>> cnt(n),ban(n);
    Labels c=labels;
    int bad=0;
    int64_t t=threshold*10000LL;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(dist2(p[i],p[j])>t*t){
        graph[i*blocks+j/64]|=Word(1)<<(j%64);
        graph[j*blocks+i/64]|=Word(1)<<(i%64);
        cnt[i][c[j]]++; cnt[j][c[i]]++;
        bad+=int(c[i]==c[j]);
    }
    vector<int> active,pos(n,-1);
    auto update=[&](int i){
        if(cnt[i][c[i]]){
            if(pos[i]<0){pos[i]=int(active.size());active.push_back(i);}
        } else if(pos[i]>=0){
            pos[active.back()]=pos[i];
            active[pos[i]]=active.back();
            pos[i]=-1;active.pop_back();
        }
    };
    for(int i=0;i<n;i++)update(i);
    int best=bad;
    for(int it=0;it<limit&&bad;it++){
        int a=-1,b=0,delta=n+1,ties=0,k=int(active.size());
        for(int h=0;h<min(180,k);h++){
            int i=active[k<=180?h:int(g()%k)];
            for(int j=0;j<6;j++)if(c[i]!=j){
                int gain=cnt[i][j]-cnt[i][c[i]];
                if(ban[i][j]>it && bad+gain>=best)continue;
                if(gain<delta){a=i;b=j;delta=gain;ties=1;}
                else if(gain==delta && g()%++ties==0){a=i;b=j;}
            }
        }
        if(a<0)continue;
        int old=c[a];
        c[a]=b;bad+=delta;
        best=min(best,bad);
        ban[a][old]=it+3+int(g()%9)+k/4;
        update(a);
        for(int j=0;j<blocks;j++){
            for(Word bits=graph[a*blocks+j];bits;bits&=bits-1){
                int i=64*j+__builtin_ctzll(bits);
                cnt[i][old]--;cnt[i][b]++;update(i);
            }
        }
    }
    if(bad)return false;
    labels=std::move(c);
    return true;
}
static void solve(int id,const Body& body,int n,int seed,int limit,int grid,bool save) {
    auto p=sample(body,n,seed);
    Labels c(n);
    for(int i=0;i<n;i++) c[i]=warm(p[i],body.d);
    int start=score(p,c);
    int hi=(start+grid-1)/grid,lo=700/grid;
    mt19937_64 rng(seed);
    while(hi-lo>1){
        int mid=(hi+lo)/2;
        if(tabu(p,c,mid*grid,limit,rng))hi=mid;
        else lo=mid;
    }
    int t=score(p,c);
    if(t>hi*grid)throw runtime_error("invalid upper");
    cout<<id<<' '<<n<<' '<<seed<<' '<<start<<' '<<t<<'\n'<<flush;
    if(save){
        ofstream out("row-"+to_string(id)+"-"+to_string(n)+"-"+to_string(seed)+".pts");
        if(!out)throw runtime_error("output");
        for(int i=0;i<n;i++){
            for(auto x:p[i])out<<x<<' ';
            out<<c[i]<<'\n';
        }
    }
}
int main(int argc,char** argv){
    if(argc!=7)return 1;
    ifstream input(argv[1]);
    if(!input)return 2;
    int n=stoi(argv[2]),seed=stoi(argv[3]),limit=stoi(argv[4]),grid=stoi(argv[5]);
    if(n<100||n>40000||limit<0||grid<1)return 3;
    int id,sites;
    Body b{};
    while(input>>id>>b.m>>b.d>>b.r>>sites){
        b.sites.resize(sites);
        for(P& p:b.sites)for(auto& x:p)if(!(input>>x))return 4;
        solve(id,b,n,seed,limit,grid,stoi(argv[6])!=0);
    }
    return 0;
}
