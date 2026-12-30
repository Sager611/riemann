// Finite meshes of three structured rule families, evaluated on exactly the same snapped sample.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
using P=array<double,4>;
constexpr double pi=3.14159265358979323846;
constexpr int N=16384;
double d2(const P& x,const P& y){
    double t=0;
    for(int a=0;a<4;a++){double h=x[a]-y[a];t+=h*h;}
    return t;
}
struct Point{
    P x;
    double phi,r,b,near;
    int nn,patch;
    double u,z;
};
vector<Point> pts;
struct Edge{double d;int i,j;};
vector<Edge> edges;
double wrap(double a){return a<0?a+360:(a>=360?a-360:a);}
void read(const string& f){
    ifstream input(f);
    for(int i=0;i<N;i++){
        P x;
        for(auto& c:x){if(!(input>>c))abort();c/=1.e8;}
        double b=hypot(x[2],x[3]),r=hypot(x[0],x[1]);
        double theta=atan2(x[1],x[0]),phi=wrap(atan2(x[3],x[2])*180/pi);
        int patch=0,nn=0;
        double near=10,u=0,z=0;
        for(int a=0;a<3;a++){
            double w=2*pi*a/3;
            P y={cos(w),sin(w),0,0};
            if(double dist=d2(x,y);dist<near){near=dist;nn=a;}
        }
        bool done=false;
        for(int l=0;l<3&&!done;l++)for(int k=0;k<3;k++)if(l!=k){
            double w=l*2*pi/3+pi;
            double sign=remainder(k*2*pi/3-w,2*pi)>0?1:-1;
            double t=remainder(theta-w,2*pi)*sign;
            if((t>=-1.e-7&&t<=pi/3+1.e-7)||r<1.e-8){
                double a=max(0.,(-x[0]*sin(w)+x[1]*cos(w))*sign);
                z=atan2(b,a);
                double eta=atan2(hypot(b,a),x[0]*cos(w)+x[1]*sin(w));
                double end=pi/2-atan(cos(z)/sqrt(3.));
                u=eta<=pi/3+1.e-8?min(.999999999,eta/(pi/3)):
                    1+min(.999999999,log1p(expm1(2.)*(eta-pi/3)/(end-pi/3))/2);
                done=true;break;
            }
            patch++;
        }
        if(!done)abort();
        pts.push_back({x,phi,r,b,sqrt(near),nn,patch,u,z});
        for(int j=0;j<i;j++){
            double d=d2(x,pts[j].x);
            if(d>3*.986*.986)edges.push_back({d,i,j});
        }
    }
    sort(edges.begin(),edges.end(),[](auto a,auto b){return a.d>b.d;});
}
using Labels=vector<int>;
double full(const Labels& a){
    double d=0;
    array<vector<int>,5> part;
    for(int i=0;i<N;i++)part.at(a[i]).push_back(i);
    for(auto& p:part)for(size_t i=0;i<p.size();i++)for(size_t j=0;j<i;j++)
        d=max(d,d2(pts[p[i]].x,pts[p[j]].x));
    return d;
}
struct Best{
    string desc;
    Labels sol;
    double top=4;
    long long tries=0;
    vector<Edge> extra;
    array<Edge,512> watch{};
    unsigned ptr=0;
    template<class Label>
    void consider(Label label,const string& name){
        tries++;
        for(unsigned k=1;k<=512;k++){
            const Edge& e=watch[(ptr-k)&511];
            if(e.d>=top&&label(e.i)==label(e.j))return;
        }
        for(auto e:extra)if(e.d>=top&&label(e.i)==label(e.j))return;
        double d=0;
        for(auto e:edges){
            if(e.d<top&&top<=3*.986*.986)break;
            if(label(e.i)==label(e.j)){
                if(e.d>=top){watch[ptr++&511]=e;return;}
                d=e.d;break;
            }
        }
        Labels a(N);
        for(int j=0;j<N;j++)a[j]=label(j);
        if(!d){
            // Exact maximum if the sorted screen is exhausted.
            Edge mx{0,0,0};
            array<vector<int>,5> part;
            for(int i=0;i<N;i++)part.at(a[i]).push_back(i);
            for(auto& p:part)for(size_t i=0;i<p.size();i++)for(size_t j=0;j<i;j++){
                double w=d2(pts[p[i]].x,pts[p[j]].x);
                if(w>mx.d)mx={w,p[i],p[j]};
                if(w>=top){watch[ptr++&511]=mx;return;}
            }
            d=mx.d;extra.push_back(mx);
        }
        if(d<top){top=d;sol=std::move(a);desc=name;}
    }
    void report(const string& name,const string& family){
        if(top!=full(sol))abort();
        ofstream f("work/"+name+"."+family);
        for(int c:sol)f<<c;
        f<<"\n";
        cout<<name<<" "<<family<<" "<<sqrt(top/3)<<" "<<tries<<" "<<desc<<endl;
    }
};
void fans(const string& name){
    ifstream f("../borsukband4/fans.txt");
    int n;f>>n;
    if(n!=47)abort();
    Best best;
    for(int l=0;l<n;l++){
        string id;int n0,n1,nz;double lam,step,d;
        f>>id>>n0>>n1>>nz>>lam>>step;
        if(lam!=2||step!=1)abort();
        for(int i=0;i<6;i++)f>>d;
        vector<string> rows(6*(n0+n1));
        for(auto& r:rows)if(!(f>>r))abort();
        vector<array<int,2>> limit(N);
        for(int i=0;i<N;i++){
            auto& p=pts[i];int j=min(nz-1,int(p.z*2*nz/pi));
            int k=p.u<1?int(p.u*n0):n0+int((p.u-1)*n1);
            auto& row=rows.at((n0+n1)*p.patch+k);
            limit[i]={row.at(2*j)-35,row.at(2*j+1)-35};
        }
        for(int s=0;s<360;s+=1){
            auto label=[&](int i){
                double t=wrap(pts[i].phi-s),h=min(t,360-t);
                if(h<=limit[i][0])return 0;
                if(180-h<=limit[i][0])return 1;
                return abs(h-90)<=limit[i][1]?(t<180?2:3):4;
            };
            best.consider(label,id+":"+to_string(s));
        }
    }
    best.report(name,"fan");
}
void arcs(const string& name){
    Best best;
    for(int gate=0;gate<2;gate++)for(int g:{5,10,20,30,40,50,60,70,80,90,100,110}){
        vector<bool> allow(N);
        for(int i=0;i<N;i++)allow[i]=(gate?pts[i].near:pts[i].b)>=g*.01;
        for(int l=50;l<=140;l+=10)for(int r=50;r<=140;r+=10)for(int gap=0;gap+l+r<=360;gap+=30)
        for(int s=0;s<360;s+=5){
            auto label=[&](int i){
                if(!allow[i])return pts[i].nn;
                double t=wrap(pts[i].phi-s);
                if(t<l)return 3;
                if(t>=l+gap&&t<l+gap+r)return 4;
                return pts[i].nn;
            };
            best.consider(label,to_string(gate)+":"+to_string(g)+":"+to_string(l)+":"+to_string(r)+":"+to_string(gap)+":"+to_string(s));
        }
    }
    best.report(name,"arcs");
}

#include <bitset>
using Bits=bitset<360>;
using Caps=vector<array<double,3>>;
void half(const string& name){
    Best best;
    for(double cap:{0.00001,.03,.08,.15,.25,.4,.55}){
        vector<int> owner(N,-1);
        Caps mx(N);
        for(int i=0;i<N;i++)if(pts[i].near<=cap){
            int a=pts[i].nn;owner[i]=a;
            for(int j=0;j<N;j++)mx[j][a]=max(mx[j][a],d2(pts[i].x,pts[j].x));
        }
        vector<Bits> a2(N);
        for(int i=0;i<N;i++)if(owner[i]<0&&pts[i].b>0){
            int p=int(pts[i].phi);
            for(int j=90;j<180;j++)a2[i].set((p-j+360)%360);
        }
        for(double t:{.987,.995,.999,.9999,.999999}){
            double h=3*t*t;
            for(int k=0;k<3;k++){
                vector<Bits> reserve(N);
                for(auto e:edges){
                    if(e.d<=h)break;
                    if(mx[e.i][k]>h)reserve[e.j]|=a2[e.i];
                    if(mx[e.j][k]>h)reserve[e.i]|=a2[e.j];
                }
                for(int i=0;i<3;i++)if(i!=k){
                    int j=3-i-k;
                    for(int s=0;s<360;s++)for(int shift:{0,-30,-20,-10,-5,5,10,20,30}){
                        auto label=[&](int p){
                            if(owner[p]>=0)return owner[p];
                            double a=pts[p].b>0?wrap(pts[p].phi-s):0;
                            if(a>=180)return a>=270+shift?4:3;
                            if(a>=90)return mx[p][k]>h?j:k;
                            if(mx[p][i]<=h)return i;
                            return mx[p][j]>h||reserve[p][s]?4:j;
                        };
                        best.consider(label,to_string(i)+":"+to_string(k)+":"+to_string(s)+":"+to_string(shift)+":"+to_string(cap)+":"+to_string(t));
                    }
                }
            }
        }
    }
    best.report(name,"half");
}
int main(int argc,char** v){
    if(argc!=2)return 1;
    string name=v[1];
    cout.precision(12);
    read("work/"+name+".grid");
    cerr<<name<<" edges "<<edges.size()<<endl;
    half(name);
    fans(name);
    arcs(name);
}

