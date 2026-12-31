// Mesh attacks on the three fixed rule families; every reported pass is
// checked on all points, regardless of ties or construction source.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
using P=array<double,4>;
using Vec=array<double,5>;
using Mat=array<Vec,5>;
constexpr double pi=3.14159265358979323846;
struct Edge{int i,j;double d;};
struct Site{P x;int theta,k;double h,r;};
vector<Site> p;
vector<Edge> edges;
vector<double> ds;
using Labels=vector<int>;
int N;
double sq(const P& x,const P& y){
    double t=0;
    for(int j=0;j<4;j++)t+=(x[j]-y[j])*(x[j]-y[j]);
    return t;
}
void load(const string& name){
    ifstream in("work/"+name+".pts");
    P x;
    while(in>>x[0]>>x[1]>>x[2]>>x[3]){
        double t=atan2(x[3],x[2])*180/pi;
        p.push_back({x,(int(floor(t+1.e-10))+360)%360,0,0.,hypot(x[2],x[3])});
    }
    N=int(p.size());if(N<4)abort();
    ds.resize(N*N);
    for(int i=0;i<N;i++){
        for(int j=0;j<i;j++){
            double d=sq(p[i].x,p[j].x);
            ds[i*N+j]=ds[j*N+i]=d;
            if(d>.88*.88)edges.push_back({i,j,d});
        }
        double h=2;
        for(int j=0;j<3;j++){
            double a=sq(p[i].x,p[j].x);
            if(a<h-1.e-12){h=a;p[i].k=j;}
        }
        p[i].h=sqrt(h);
    }
    sort(edges.begin(),edges.end(),[](auto a,auto b){return a.d>b.d;});
}
double full(const Labels& lab){
    double d=0;
    for(int i=0;i<N;i++)for(int j=0;j<i;j++)if(lab[i]==lab[j])d=max(d,ds[N*i+j]);
    return sqrt(d);
}
bool valid(const Labels& lab,double h){
    for(auto e:edges){
        if(e.d<=h)break;
        if(lab[e.i]==lab[e.j])return false;
    }
    return true;
}
bool half(double t,Labels& lab){
    double h=t*t;
    for(double cap:{.03,.05,.07,.10,.15,.21,.26,.004,.0002}){
        vector<int> owner(N,-1);
        vector<array<bool,3>> bad(N);
        for(int i=0;i<N;i++)if(p[i].h<=cap)owner[i]=p[i].k;
        vector<vector<int>> adj(N);
        for(auto e:edges){
            if(e.d<=h)break;
            if(owner[e.i]>=0)bad[e.j][owner[e.i]]=true;
            if(owner[e.j]>=0)bad[e.i][owner[e.j]]=true;
            adj[e.i].push_back(e.j);adj[e.j].push_back(e.i);
        }
        for(int k=0;k<3;k++)for(int i=0;i<3;i++)if(k!=i){
            int j=3-i-k;
            for(int s=0;s<360;s+=3){
                for(int q=0;q<N;q++){
                    if(owner[q]>=0){lab[q]=owner[q];continue;}
                    int a=p[q].r>0?(p[q].theta-s+360)%360:0;
                    if(a<90)lab[q]=bad[q][i]?(bad[q][j]?4:j):i;
                    else if(a<180)lab[q]=bad[q][k]?j:k;
                    else lab[q]=a<270?3:4;
                }
                for(int q=0;q<N;q++)if(lab[q]==j&&owner[q]<0&&(p[q].theta-s+360)%360<90){
                    for(int z:adj[q])if(lab[z]==j&&owner[z]<0&&(p[z].theta-s+360)%360>=90){lab[q]=4;break;}
                }
                if(valid(lab,h))return true;
                for(int shift:{-15,15,-30,30}){
                    for(int q=0;q<N;q++)if(owner[q]<0&&p[q].r>0){
                        int a=(p[q].theta-s+360)%360;
                        if(a>=180)lab[q]=a<270+shift?3:4;
                    }
                    if(valid(lab,h))return true;
                }
            }
        }
    }
    return false;
}
bool arcs(double t,Labels& lab){
    double h=t*t;
    for(double g:{.28,.24,.31,.20,.35,.15,.38,.1,.42,.05,.01,.001}){
        array<int,360> len;len.fill(179);
        array<int,360> suffix;suffix.fill(360);
        bool fail=false;
        for(auto [i,j,d]:edges){
            if(d<=h)break;
            int a=p[i].theta,b=p[j].theta;
            bool x=p[i].r>=g,y=p[j].r>=g;
            if(x&&y){
                len[a]=min(len[a],(b-a+360)%360);
                len[b]=min(len[b],(a-b+360)%360);
                if(p[i].k==p[j].k){
                    suffix[(a+1)%360]=min(suffix[(a+1)%360],(a-b+360)%360);
                    suffix[(b+1)%360]=min(suffix[(b+1)%360],(b-a+360)%360);
                }
            }else if(p[i].k==p[j].k){
                if(!x&&!y){fail=true;break;}
                suffix[((x?a:b)+1)%360]=0;
            }
        }
        if(fail)continue;
        for(int q=0;q<720;q++){
            int a=(719-q)%360;
            len[a]=min(len[a],1+len[(a+1)%360]);
            suffix[q%360]=min(suffix[q%360],1+suffix[(q+359)%360]);
        }
        for(int s=0;s<360;s++){
            int r=len[s],e=r+len[(s+r)%360];
            if(e+suffix[s]<360)continue;
            for(int q=0;q<N;q++){
                int a=(p[q].theta-s+360)%360;
                lab[q]=p[q].r<g||a>=e?p[q].k:a<r?3:4;
            }
            if(!valid(lab,h))abort();
            return true;
        }
    }
    return false;
}
array<P,5> normals;
double residual;
bool fixed(double t,double angle,int g,int f,Labels& lab){
    double c=cos(angle),s=sin(angle);
    vector<Mat> z(N);
    vector<Vec> score(N);
    for(int a=0;a<N;a++){
        auto [x,y,u,v]=p[a].x;
        for(int i=0;i<5;i++){
            auto [A,B,C,D]=normals[i];
            score[a][i]=x*A+g*y*B+u*(C*c-D*s)+v*f*(C*s+D*c);
        }
        for(int i=0;i<5;i++)for(int j=0;j<5;j++)z[a][i][j]=score[a][j]-score[a][i];
    }
    Vec h{};
    for(int iter=0;iter<48;iter++){
        Vec F;F.fill(5);
        for(auto [a,b,d]:edges){
            if(d<=t*t)break;
            for(int i=0;i<5;i++){
                double m=-5;
                for(int j=0;j<5;j++)if(i!=j)m=max(m,h[j]+max(z[a][i][j],z[b][i][j]));
                F[i]=min(F[i],m);
            }
        }
        double high=-10,low=10;
        for(int i=0;i<5;i++){high=max(high,F[i]-h[i]);low=min(low,F[i]-h[i]);}
        residual=.5*(high+low);
        if(low>1.e-12){
            for(int a=0;a<N;a++){
                lab[a]=0;
                for(int j=1;j<5;j++)if(score[a][j]+h[j]>score[a][lab[a]]+h[lab[a]])lab[a]=j;
            }
            if(!valid(lab,t*t))abort();
            return true;
        }
        if(high< -1.e-12||high-low<1.e-12)return false;
        double base=(h[4]+F[4])/2;
        for(int i=0;i<5;i++)h[i]=(h[i]+F[i])/2-base;
    }
    return false;
}
bool affine(double t,Labels& lab){
    for(int j=0;j<8;j++)for(int g:{1,-1})for(int f:{1,-1})
        if(fixed(t,pi*j/4,g,f,lab))return true;
    return false;
}
int main(int argc,char** v){
    ifstream input("work/normals");for(P& n:normals)for(double& x:n)if(!(input>>x))return 1;
    cout<<setprecision(10);
    for(int a=1;a<argc;a++){
        p.clear();edges.clear();ds.clear();load(v[a]);
        cout<<v[a]<<" "<<N;
        for(auto test:{half,arcs,affine}){
            Labels lab(N);
            double best=1.1;
            for(double t:{.9999,.998,.995,.99,.985,.98,.975,.97,.96,.95,.94,.93,.92,.91,.9}){
                if(t>best)continue;
                if(!test(t,lab))break;
                best=min(best,full(lab));
            }
            cout<<" "<<best<<flush;
        }
        Labels lab(N);fixed(.9999,0,1,1,lab);
        cout<<" "<<residual<<endl;
    }
}
