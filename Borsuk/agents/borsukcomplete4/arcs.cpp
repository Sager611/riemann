// Exact feasibility for adjacent arcs with cuts on a circular angle grid.
// For fixed bearing at the seam extend each arc maximally, then test contact edges.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using I=int64_t;
using P=array<I,4>;
constexpr int N=16384,M=720;
constexpr I S=100000000;
struct Pair{I d;int i,j;};
struct Site{P x;int a,nn;I b;};
static vector<Pair> farPairs;
static array<Site,N> p;
static I distance2(int i,int j){
    I d=20*S;
    for(int k=0;k<4;k++){I v=p[i].x[k]-p[j].x[k];d+=v*v;}
    return d;
}
static void read(const string& s){
    ifstream in("work/"+s+".grid");
    for(int i=0;i<N;i++){
        auto& [x,a,k,b]=p[i];
        for(auto& q:x)if(!(in>>q))abort();
        double v=atan2(x[3],x[2])*M/(2*acos(-1.));
        a=(int(floor(v))+M)%M;
        b=x[2]*x[2]+x[3]*x[3];
        k=0;
        for(int j=1;j<3&&i>=3;j++)if(distance2(i,j)<distance2(i,k))k=j;
        if(i<3)k=i;
        for(int j=0;j<i;j++){
            I d=distance2(i,j);
            if(d>3*I(93990000)*93990000)farPairs.push_back({d,i,j});
        }
    }
}
static bool test(const string& s,int gate,int t){
    I g=I(gate)*100000,h=3*I(t)*t*100000000;
    array<int,M> len;
    len.fill(M/2);
    // Forbid any arc containing both endpoints of a long pair.
    for(auto [d,i,j]:farPairs)if(d>h&&min(p[i].b,p[j].b)>=g*g){
        int u=p[i].a,w=p[j].a;
        len[u]=min(len[u],(w-u+M)%M);
        len[w]=min(len[w],(u-w+M)%M);
    }
    for(int i=2*M-1;i>=0;i--)len[i%M]=min(len[i%M],len[(i+1)%M]+1);
    // All sites at bearing a need not be reserved, but if the other endpoint
    // of a contact edge is ineligible then a is mandatory.
    array<bool,M> mandatory{};
    for(auto [d,i,j]:farPairs)if(d>h&&p[i].nn==p[j].nn){
        if(max(p[i].b,p[j].b)<g*g)return false;
        if(p[i].b<g*g)mandatory[p[j].a]=true;
        if(p[j].b<g*g)mandatory[p[i].a]=true;
    }
    for(int left=0;left<M;left++){
        int r=len[left];
        int end=r+len[(left+r)%M];
        bool ok=true;
        for(int i=0;i<M;i++)if(mandatory[i]&&(i-left+M)%M>=end){ok=false;break;}
        if(!ok)continue;
        auto label=[&](int i){
            int a=(p[i].a-left+M)%M;
            return p[i].b<g*g||a>=end?p[i].nn:(a<r?3:4);
        };
        for(auto [d,i,j]:farPairs)if(d>h&&label(i)==label(j)){ok=false;break;}
        if(!ok)continue;
        I worst=0;
        ofstream lab("work/"+s+".tight");
        for(int i=0;i<N;i++){
            int c=label(i);lab<<c;
            for(int j=0;j<i;j++)if(label(j)==c)worst=max(worst,distance2(i,j));
        }
        if(worst>h)abort();
        cout<<s<<" "<<t<<" "<<gate<<" "<<left<<" "<<r<<" "<<end-r<<" "<<worst<<" "<<sqrt(worst/3.)/S<<endl;
        return true;
    }
    return false;
}
int main(int argc,char** v){
    if(argc!=2)return 1;
    cout.precision(12);
    read(v[1]);
    for(int t:{9399,9485})for(int d=0;d<=36;d++)for(int sign:{1,-1}){
        if(!d&&sign<0)continue;
        if(test(v[1],535+5*sign*d,t))return 0;
    }
    cout<<v[1]<<" MISS"<<endl;
    return 0;
}
