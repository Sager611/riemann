// Adapted from ../borsukcell5/local.cpp: six-colouring; no coordinates used after graph construction.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <random>
#include <vector>
using namespace std;
using P = array<long long,5>;
using C = vector<int>;
using G = vector<C>;
static mt19937 gen(23771);
static C tabu(const G &g,C c,int limit) {
    const int n=g.size();
    vector<array<int,6>> cnt(n),ban(n);
    auto add=[&](int i,int k,int d){ for (int j:g[i]) cnt[j][k]+=d; };
    for(int i=0;i<n;++i) add(i,c[i],1);
    C active,pos(n,-1);
    auto visit=[&](int i) {
        if(cnt[i][c[i]]>0) {
            if(pos[i]<0) { pos[i]=active.size(); active.push_back(i); }
        } else if(pos[i]>=0) {
            pos[active.back()]=pos[i]; active[pos[i]]=active.back();
            active.pop_back(); pos[i]=-1;
        }
    };
    int total=0;
    for(int i=0;i<n;++i){visit(i);total+=cnt[i][c[i]];}
    total/=2;
    int best=total,stall=0;
    for(int it=0;it<limit && total>0;++it) {
        int bi=-1,bj=-1,delta=n+1,ties=0;
        bool kick=(stall>220 && gen()%3==0);
        for(int i:active) {
            int old=cnt[i][c[i]];
            for(int j=0;j<6;++j) if(c[i]!=j) {
                int gain=cnt[i][j]-old;
                if(ban[i][j]>it && total+gain>=best)continue;
                if(gain<delta || (gain==delta && gen()%++ties==0)){
                    if(gain<delta)ties=1;
                    delta=gain;bi=i;bj=j;
                }
            }
        }
        if(kick||bi<0) {
            bi=active[gen()%active.size()];
            bj=(c[bi]+1+gen()%5)%6;
            delta=cnt[bi][bj]-cnt[bi][c[bi]];
            if(kick)stall=0;
        }
        int prev=c[bi];
        ban[bi][prev]=it+2+gen()%9+active.size()/2;
        add(bi,prev,-1);add(bi,bj,1);c[bi]=bj;
        visit(bi);
        for(int j:g[bi])visit(j);
        total+=delta;
        ++stall;
        if(total<best){best=total;stall=0;}
    }
    return total?C{}:c;
}
int main() {
    int n,limit,grid;
    if(!(cin>>n>>limit>>grid) || n<1||n>6000||limit<1||grid<=0)return 1;
    vector<P> p(n);
    for(auto &x:p)for(auto &u:x) cin>>u;
    C col(n);
    for(int &k:col) k=gen()%6;
    string init;
    if(cin>>init){
        if(static_cast<int>(init.size())!=n)return 3;
        for(int i=0;i<n;++i){col[i]=init[i]-'0';if(col[i]<0||col[i]>=6)return 4;}
    }
    int hi=1350/grid,lo=700/grid;
    auto try_at=[&](int t) {
        G g(n);
        long long th=10000LL*t*grid;
        for(int i=0;i<n;++i)for(int j=0;j<i;++j){
            long long s=0;
            for(int a=0;a<5;++a){long long d=p[i][a]-p[j][a];s+=d*d;}
            if(s>th*th){g[i].push_back(j);g[j].push_back(i);}
        }
        C ans=tabu(g,col,limit);
        if(ans.empty())return false;
        col=ans;
        return true;
    };
    if(!try_at(hi))return 2;
    while(hi-lo>1) {
        int t=(hi+lo)/2;
        if(try_at(t))hi=t;
        else lo=t;
    }
    cout<<hi*grid<<" ";
    for(int k:col)cout<<k;
    cout<<'\n';
}
