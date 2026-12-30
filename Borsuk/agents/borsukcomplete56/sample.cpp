// Ray saturation and multilevel tabu adapted from borsukcomplete45/grow.cpp and level.cpp.
// Distances, conflict graph, returned upper diameters, and subset lower bounds use integer arithmetic.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>
using namespace std;
constexpr int D=N_DIM, K=D+1;
using Z=int64_t;
using Bits=uint64_t;
constexpr Z M=10000000;
constexpr Z sq(Z a){return a*a;}
using P=array<double,D>;
using V=array<int32_t,D>;
using Counts=array<int,K>;
using Label=vector<int>;
using Frame=array<P,K>;
void check(bool a){if(!a)throw runtime_error("failed invariant");}
double dot(const P& a,const P& b){double s=0;for(int j=0;j<D;j++)s+=a[j]*b[j];return s;}
Z dist(const V& a,const V& b){Z s=0;for(int j=0;j<D;j++)s+=sq(Z(a[j])-b[j]);return s;}
template<class T> void read(ifstream& in,T& a){
    in.read(reinterpret_cast<char*>(&a),sizeof(T));check(bool(in));
}
struct Sample{
    vector<V> x;
    vector<Frame> fans;
    mt19937 gen;
    int fixed;
    Sample(int n,int core,int mode,int seed,Z cap,int frames):x(n),fans(frames+1),gen(seed),fixed(core){
        ifstream in("input",ios::binary);
        vector<P> p(n);
        for(int i=0;i<core;i++)read(in,p[i]);
        for(Frame& a:fans)read(in,a);
        vector<double> s(n);
        double radius=sqrt(double(cap))/M;
        for(int i=0;i<n;i++){
            P& y=p[i];
            if(i>=core){
                for(double& z:y){
                    double u=(gen()+.5)/4294967296.,v=(gen()+.5)/4294967296.;
                    z=sqrt(-2*log(u))*cos(6.283185307179586*v);
                }
                if(mode==1&&(i-core)%4==0)for(int j=0;j<2;j++)y[(i+j)%D]=0;
                if(mode>=2&&i-core<64)for(int j=0;j<D;j++)y[j]=.12*y[j]-p[(i-core)%core][j];
                if(mode==3&&(i-core)%2)for(int j=0;j<D;j++)y[j]=-p[i-1][j];
                double l=sqrt(dot(y,y));check(l>0);
                for(double& z:y)z/=l;
                double b=radius;
                for(int j=0;j<i;j++){
                    double a=dot(y,p[j]);
                    if(b*b-2*a*b+s[j]>1)b=a+sqrt(a*a+1-s[j]);
                }
                for(double& z:y)z*=b;
            }
            s[i]=dot(y,y);
            check(s[i]>0&&s[i]<=double(cap)/sq(M)+1e-10);
            for(int j=0;j<D;j++)x[i][j]=int32_t(llround((M-20)*y[j]));
            check(dist(x[i],V{})<=cap);
        }
        ofstream out("cloud",ios::binary);
        out.write(reinterpret_cast<const char*>(x.data()),n*sizeof(V));check(bool(out));
    }
    Label colour(int n,const Frame& f)const{
        Label c(n);
        for(int i=0;i<n;i++){
            double best=-1e30;
            for(int k=0;k<K;k++){
                double a=0;
                for(int j=0;j<D;j++)a+=x[i][j]*f[k][j];
                if(a>best){best=a;c[i]=k;}
            }
        }
        return c;
    }
    Z diam(const Label& c)const{
        Z v=0;
        array<vector<int>,K> g;
        for(int i=0;i<int(c.size());i++){
            int a=c[i];check(a>=0&&a<K);
            for(int j:g[a])v=max(v,dist(x[i],x[j]));
            g[a].push_back(i);
        }
        return v;
    }
    Label transfer(const Label& c,int n)const{
        Label y=c;
        vector<double> inv(n);
        for(int i=0;i<n;i++)inv[i]=1/sqrt(double(dist(x[i],V{})));
        for(int i=int(c.size());i<n;i++){
            double best=-2;int col=-1;
            for(int j=0;j<int(c.size());j++){
                Z a=0;for(int k=0;k<D;k++)a+=Z(x[i][k])*x[j][k];
                double d=a*inv[i]*inv[j];if(d>best){best=d;col=c[j];}
            }
            y.push_back(col);
        }
        return y;
    }
    // Count conflicts in the full graph; active vertices are updated incrementally.
    bool repair(Label& c,Z cap,int budget){
        int n=int(c.size()),len=(n+63)/64;
        vector<Bits> g(size_t(n)*len);
        vector<Counts> cnt(n),ban(n);
        Label active,pos(n,-1);
        auto visit=[&](int i){
            if(cnt[i][c[i]]){
                if(pos[i]<0){pos[i]=int(active.size());active.push_back(i);}
            }else if(pos[i]>=0){
                int j=active.back();pos[j]=pos[i];active[pos[i]]=j;pos[i]=-1;active.pop_back();
            }
        };
        int score=0;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(dist(x[i],x[j])>cap){
            g[i*len+j/64]|=Bits(1)<<(j%64);g[j*len+i/64]|=Bits(1)<<(i%64);
            cnt[i][c[j]]++;cnt[j][c[i]]++;score+=c[i]==c[j];
        }
        for(int i=0;i<n;i++)visit(i);
        int low=score,last=0;
        for(int it=0;score&&it<budget&&it-last<budget/2;it++){
            int a=-1,d=n+1,b=-1,ties=0,s=int(active.size());check(s>0);
            for(int j=0;j<min(s,180);j++){
                int i=active[s<=180?j:int(gen()%s)],cur=c[i];
                for(int l=0;l<K;l++)if(l!=cur){
                    int diff=cnt[i][l]-cnt[i][cur];
                    if(ban[i][l]>it&&score+diff>=low)continue;
                    if(diff<d){d=diff;b=l;a=i;ties=1;}
                    else if(diff==d&&gen()%++ties==0){a=i;b=l;}
                }
            }
            if(a<0)continue;
            int prev=c[a];ban[a][prev]=it+7+int(gen()%14)+s/10;c[a]=b;
            score+=d;visit(a);
            for(int j=0;j<len;j++)for(Bits w=g[a*len+j];w;w&=w-1){
                int i=64*j+countr_zero(w);
                int p=--cnt[i][prev],q=++cnt[i][b];
                if((p==0&&c[i]==prev)||(q==1&&c[i]==b))visit(i);
            }
            if(score<low){low=score;last=it;}
        }
        return !score;
    }
    pair<Z,Label> clique(int n){
        Z best=-1;
        Label win;
        for(int it=0;it<96;it++){
            Label a{it<min(n,16)?it:int(gen()%n)};
            vector<Z> d(n,2*sq(M));
            for(int j=0;j<K;j++){
                for(int i=0;i<n;i++)d[i]=min(d[i],dist(x[i],x[a.back()]));
                a.push_back(int(max_element(d.begin(),d.end())-d.begin()));
            }
            for(int b=0;b<=K;b++){
                int take=a[b];
                Z threshold=2*sq(M);
                for(int k=0;k<=K;k++)if(k!=b)threshold=min(threshold,dist(x[take],x[a[k]]));
                for(int i=0;i<n;i++){
                    Z z=2*sq(M);
                    for(int k=0;k<=K&&z>threshold;k++)if(k!=b)z=min(z,dist(x[i],x[a[k]]));
                    if(z>threshold){threshold=z;take=i;}
                }
                a[b]=take;
            }
            Z z=2*sq(M);
            for(int i=0;i<=K;i++)for(int j=0;j<i;j++)z=min(z,dist(x[a[i]],x[a[j]]));
            if(z>best){best=z;win=a;}
        }
        return {best,win};
    }
    void level(int n,Z cap,Label& old,int budget){
        vector<pair<int,int>> far;
        vector<Z> longest(n);
        Z diameter=0;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            Z z=dist(x[i],x[j]);check(z<=sq(M));
            if(z>=sq(M-50000))far.emplace_back(i,j);
            longest[i]=max(longest[i],z);longest[j]=max(longest[j],z);
            diameter=max(diameter,z);
        }
        for(int i=fixed;i<n;i++)check(longest[i]>=sq(M-50)||cap-dist(x[i],V{})<100*M);
        auto [lower,idx]=clique(n);
        Label win=colour(n,fans[0]);Z fixedD=diam(win),upper=fixedD;
        int g1=0,g2=0,g3=0;
        vector<pair<int,int>> pairs;
        vector<int> kind;
        for(auto [i,j]:far){
            Z z=dist(x[i],x[j]);
            kind.push_back((z>=sq(M-100))+(z>=sq(M-1000)));
            pairs.emplace_back(i,j);
        }
        for(int j=1;j<int(fans.size());j++){
            Label c=colour(n,fans[j]);
            int bad=-1;
            for(int i=0;i<int(pairs.size())&&bad<2;i++){
                auto [a,b]=pairs[i];if(c[a]==c[b])bad=max(bad,kind[i]);
            }
            g1+=bad<2;g2+=bad<1;g3+=bad<0;
            if(j<=6){
                Z z=diam(c);
                if(z<upper){upper=z;win=c;}
            }
        }
        Label start=old.empty()?win:transfer(old,n);
        Z lo=lower;
        for(int round=0;round<8&&sqrt(double(upper))-sqrt(double(lo))>35000;round++){
            Z t=sq(Z((sqrt(double(lo))+sqrt(double(upper)))/2));
            Label c=start;
            bool ok=repair(c,t,budget);
            if(!ok&&n<=2048&&round<4&&start!=win){c=win;ok=repair(c,t,budget);}
            if(ok){
                Z z=diam(c);check(z<=t&&z>=lower);upper=z;win=c;start=c;
            }else lo=t;
        }
        old=win;
        check(diam(win)==upper&&lower<=upper);
        cout<<n<<" "<<diameter<<" "<<lower<<" "<<upper<<" "<<fixedD<<" "<<g1<<" "<<g2<<" "<<g3<<" ";
        for(int i:idx)cout<<i<<",";
        cout<<" ";for(int c:win)cout<<c;
        cout<<"\n"<<flush;
    }
};
int main(int argc,char** v){
    if(argc!=9)return 1;
    int n=atoi(v[1]),k=atoi(v[2]),mode=atoi(v[3]),seed=atoi(v[4]),trials=atoi(v[6]),steps=atoi(v[7]);
    Z cap=atoll(v[5]);
    check(k>0&&n>=k&&n<=32768&&cap<=sq(M)&&trials>=1);
    Sample s(n,k,mode,seed,cap,trials);
    Label old;
    for(int h=atoi(v[8]);h<=n;h*=4)s.level(h,cap,old,steps);
    return 0;
}
