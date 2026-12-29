// Numerical multiresolution tabu search, no prescribed partition.
// Input: n, seed, iteration multiplier, n rows of 4 integer coordinates at scale 1e7.
// Output: n, smallest successful grid threshold in 1/1000, labels, for each level.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace std;
using P=array<float,4>;
using Labels=vector<int>;
using Rows=vector<P>;
struct Game {
    mt19937 gen;
    int n;
    float scale;
    array<vector<float>,5> cols;
    array<Labels,5> cnt;
    Game(const Rows &x, int size, int seed,float amount):gen(seed),n(size),scale(amount){
        for(auto &c:cnt)c.resize(n);
        for(auto &c:cols)c.resize(n);
        for(int i=0;i<n;++i)for(int j=0;j<4;++j){
            cols[j][i]=x[i][j];
            cols[4][i]+=x[i][j]*x[i][j];
        }
    }
    void apply(int i,float t,int* __restrict dst,int step){
        const float u=2*cols[0][i],v=2*cols[1][i],w=2*cols[2][i],y=2*cols[3][i],q=cols[4][i]-t;
        const float* __restrict a=cols[0].data();
        const float* __restrict b=cols[1].data();
        const float* __restrict c=cols[2].data();
        const float* __restrict d=cols[3].data();
        const float* __restrict e=cols[4].data();
        for(int j=0;j<n;++j)dst[j]+=((e[j]+q)-(a[j]*u+b[j]*v+c[j]*w+d[j]*y)>0)*step;
    }
    bool attempt(Labels &c,int t,int niters){
        for(auto &r:cnt)fill(r.begin(),r.end(),0);
        float th=t*.001f;th=th*th-.000004f;
        for(int i=0;i<n;++i)apply(i,th,cnt[c[i]].data(),1);
        int score=0;
        for(int i=0;i<n;++i)score+=cnt[c[i]][i];
        score/=2;
        int best=score,last=0;
        Labels saved=c;
        vector<array<int,5>> ban(n);
        for(int it=1;score>0&&it<=niters&&it-last<max(100,niters/3);++it){
            int pos=-1,who=-1,change=n+5,ties=0,bad=0;
            for(int i=0;i<n;++i){
                int old=cnt[c[i]][i];if(!old)continue;
                ++bad;
                for(int k=0;k<5;++k)if(k!=c[i]){
                    int dd=cnt[k][i]-old;
                    if(dd>change||(it<ban[i][k]&&score+dd>=best))continue;
                    if(dd<change)ties=0;
                    if(gen()%++ties==0){change=dd;pos=i;who=k;}
                }
            }
            if(pos<0)continue;
            int prev=c[pos];
            apply(pos,th,cnt[prev].data(),-1);
            apply(pos,th,cnt[who].data(),1);
            c[pos]=who;
            ban[pos][prev]=it+2+gen()%9+bad/2;
            score+=change;
            if(score<best){best=score;saved=c;last=it;}
        }
        c=saved;
        return best==0;
    }
    int solve(Labels &c,int prev){
        const int steps=n<2200?5:n<10000?4:2;
        int penalty=n<2200?7000:n<10000?5000:4500;
        if(prev<0){
            c.resize(n);
            for(auto &v:c)v=gen()%5;
        }
        int lo=prev<0?840:prev-15,hi=prev<0?1150:prev+(n<10000?35:18);
        Labels best;
        bool first=true;
        while(hi-lo>steps){
            int t=first?(prev<0?1000:hi):((lo+hi)/(steps*2))*steps;
            if(first&&prev>=0)hi=t;
            first=false;
            t=max(t,lo+steps);
            if(attempt(c,t,int(scale*penalty))){
                hi=t;
                best=c;
            }else if(best.empty()&&t==hi){
                lo=t;hi=t+20;first=true;
                if(hi>1280)exit(21);
            }else lo=t;
        }
        if(best.empty()){
            while(!attempt(c,hi,int(scale*penalty*1.7))){
                hi+=steps;
                if(hi>1280)exit(22);
            }
            best=c;
        }
        c=best;
        return hi;
    }
};
int main(){
    int n,seed;float scale;
    while(cin>>n>>seed>>scale){
        if(n<100||n>150000||scale<=0)return 9;
        Rows x(n);
        for(P &p:x)for(float &v:p){long long z;if(!(cin>>z))return 1;v=float(z)*1e-7f;}
        Labels c;
        int t=-1;
        for(int m:{1200,5000,16000,40000,120000,n}){
            if(m>n||m<=int(c.size()))continue;
            int k=c.size();
            if(k){
                c.resize(m);
                for(int i=k;i<m;++i){
                    float best=9;
                    for(int j=0;j<k;++j){
                        float a=x[j][0]-x[i][0],b=x[j][1]-x[i][1],d=x[j][2]-x[i][2],e=x[j][3]-x[i][3];
                        float z=a*a+b*b+d*d+e*e;
                        if(z<best){best=z;c[i]=c[j];}
                    }
                }
            }
            Game g(x,m,seed,scale);
            t=g.solve(c,t);
            cout<<m<<' '<<t<<' ';
            for(int a:c)cout<<a;
            cout<<'\n'<<flush;
        }
    }
}
