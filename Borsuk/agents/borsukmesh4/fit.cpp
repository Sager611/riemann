// Untrusted warm starts on the full spherical 600-cell subdivision.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <ctime>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using namespace std;
using V4=array<double,4>;
using V5=array<double,5>;
using I4=array<int,4>;
using V6=array<double,6>;
static double dot(const V4& a,const V4& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3];
}
static V4 operator+(V4 a,const V4& b){for(int i=0;i<4;i++)a[i]+=b[i];return a;}
static V4 operator-(V4 a,const V4& b){for(int i=0;i<4;i++)a[i]-=b[i];return a;}
static V4 operator*(V4 a,double s){for(double& x:a)x*=s;return a;}
static double sq(const V4& a){return dot(a,a);}
static void nrm(V4& a){a=a*(1/sqrt(sq(a)));}
#include "base.inc"
struct Piece {
    int type=0,n=0;
    array<int,8> ids{};
    V4 normal{};
};
struct Mesh {
    V6 deficits{},low{},high{};
    array<V4,4> p{};
    array<V4,3> inv{};
    vector<V4> points{},dirs{},x{};
    vector<I4> parents{};
    vector<vector<int>> parentPoints{};
    vector<Piece> pieces{};
    vector<int> types{},colours{},masks{};
    vector<vector<int>> neighbours{};
    array<vector<int>,5> bycol{};
    map<vector<int>,int> nodes{};
    string labels;
    int nbase=0;
    V5 aff(const V4& a) const {
        V5 v{};
        for(int i=0;i<3;i++)for(int j=0;j<4;j++)v[j]+=a[i]*inv[i][j];
        v[4]=a[3];
        return v;
    }
    V4 dual(const V5& a) const {
        V4 v{};
        for(int i=0;i<3;i++)for(int j=0;j<4;j++)v[i]+=a[j]*inv[i][j];
        v[3]=a[4];
        return v;
    }
    // Extremal squared metric under a box of squared-edge deficits.
    double adjust(const V4& a,V4& grad,bool maximum) const {
        auto z=aff(a);
        V5 g{};
        int k=0;
        double v=0;
        for(int i=0;i<3;i++)for(int j=i+1;j<4;j++){
            const double b=z[i]*z[j];
            const double e=((b>0)==maximum?high[k]:low[k])-deficits[k];
            ++k;
            g[i]+=e*z[j]; g[j]+=e*z[i];
            v+=e*b;
        }
        grad=dual(g);
        return v;
    }
    double radius(const V4& u,int& type)const{
        double r=1e10;
        if(u[3]<0){r=-.5/u[3];type=4;}
        for(int i=0;i<4;i++) {
            double q=dot(u,p[i]),z=q+sqrt(q*q+1-sq(p[i]));
            if(z<r){r=z;type=i;}
        }
        return r;
    }
    // Fit a junction on all incident spherical surfaces at once.
    V4 locate(vector<int> ids)const{
        V4 x0{};
        for(int a:ids)x0=x0+dirs[a];
        nrm(x0);
        int tp=0;
        x0=x0*radius(x0,tp);
        for(int j=0;j<10;j++)for(int a:ids){
            int s=types[a];
            if(s==4)x0[3]=-.5;
            else{
                V4 e=x0-p[s];
                nrm(e); x0=p[s]+e;
            }
        }
        return x0;
    }
    int id(vector<int> v){
        sort(v.begin(),v.end());
        auto it=nodes.find(v);
        if(it!=nodes.end())return it->second;
        int a=int(x.size());
        x.push_back(locate(v));
        masks.push_back(0);
        return nodes.emplace(v,a).first->second;
    }
    int colour(V4 u,double bandwidth)const{
        nrm(u);
        int tp=0;
        V4 y=u*radius(u,tp);
        array<double,5> weights{};
        for(size_t i=0;i<points.size();i++){
            double a=sq(y-points[i])/(bandwidth*bandwidth);
            if(a<8)weights[labels[i]-'0']+=exp(-a);
        }
        return int(max_element(weights.begin(),weights.end())-weights.begin());
    }
    void read(istream& in){
        for(auto& d:deficits)in>>d;
        for(auto& a:p)for(int j=0;j<3;j++)in>>a[j];
        for(auto& a:inv)for(double& z:a)in>>z;
        int n=0;in>>n;if(n!=16000)abort();
        points.resize(n);
        for(auto& a:points)for(double& z:a)in>>z;
        in>>labels;
        if(!in||n!=16000||labels.size()!=size_t(n)||labels.find_first_not_of("01234")!=string::npos)abort();
    }
    void build(int order,double sigma,int spin) {
        if(order<1||order>5)abort();
        base600(order,dirs,parents);
        if(spin)for(auto& u:dirs)for(int j=0;j<4;j++)for(int k=j+1;k<4;k++){
            double phi=spin*.18991*(j*5+k);
            double a=cos(phi),b=sin(phi),x0=u[j],x1=u[k];
            u[j]=a*x0-b*x1;
            u[k]=b*x0+a*x1;
        }
        nbase=int(dirs.size());
        for(int i=0;i<nbase;i++) {
            int type=0;
            const double r=radius(dirs[i],type);
            types.push_back(type);
            x.push_back(dirs[i]*r);
            nodes[{i}]=i;
            masks.push_back(0);
        }
        for(const auto& par:parents) {
            V4 mid{};
            for(int i:par)mid=mid+dirs[i];
            int c=colour(mid,sigma);
            colours.push_back(c);
            parentPoints.emplace_back();
            int tag=0;
            for(int i:par)tag|=1<<types[i];
            for(int j=0;j<5;j++)if(tag>>j&1) {
                Piece piece{};
                piece.type=j;
                for(int h=1;h<16;h++){
                    vector<int> ids;
                    int mk=0;
                    for(int i=0;i<4;i++)if(h>>i&1){
                        ids.push_back(par[i]); mk|=1<<types[par[i]];
                    }
                    if(!(mk>>j&1)||popcount(unsigned(mk))!=int(ids.size()))continue;
                    int a=id(ids);
                    masks[a]|=1<<c;
                    parentPoints.back().push_back(a);
                    if(piece.n>=8)abort();
                    piece.ids[piece.n++]=a;
                }
                pieces.push_back(piece);
            }
        }
        for(auto& q:parentPoints){sort(q.begin(),q.end());q.erase(unique(q.begin(),q.end()),q.end());}
        neighbours.resize(x.size());
        for(const auto& q:pieces)for(int i=0;i<q.n;i++)for(int j=0;j<q.n;j++)if(j!=i)
            neighbours[q.ids[i]].push_back(q.ids[j]);
        for(int a=0;a<int(x.size());a++){
            auto& nb=neighbours[a];sort(nb.begin(),nb.end());nb.erase(unique(nb.begin(),nb.end()),nb.end());
            for(int c=0;c<5;c++)if(masks[a]>>c&1)bycol[c].push_back(a);
        }
    }
    void warm(const string& path){
        ifstream file(path);
        int b=0,n=0,m=0,r=0;
        file>>b>>n>>m>>r;
        if(b!=nbase||m!=int(parents.size())||r!=int(pieces.size())||n!=int(x.size()))abort();
        for(int i=0;i<nbase;i++){
            int t0=0;
            for(int j=0;j<5;j++)file>>t0;
            if(t0!=types[i])abort();
        }
        for(auto& q:x){
            V4 temp{};
            for(double& v:temp){file>>v;v/=1e7;}
            q={0,0,0,temp[3]};
            for(int j=0;j<3;j++)q=q+(p[j]-p[3])*temp[j];
        }
        for(size_t a=0;a<parents.size();a++){
            int j0=0;
            for(int j=0;j<4;j++)file>>j0;
            file>>colours[a];if(colours[a]<0||colours[a]>=5)abort();
        }
        for(auto& q:pieces){
            V4 temp{};
            for(double& v:temp){file>>v;v/=1e7;}
            q.normal={0,0,0,temp[3]};
            for(int j=0;j<3;j++)q.normal=q.normal+(p[j]-p[3])*temp[j];
        }
        if(!file)abort();
        rebuild();
    }
    void box(double w){
        for(int j=0;j<6;j++){
            low[j]=max(0.,deficits[j]-w);
            high[j]=min(1.,deficits[j]+w);
        }
    }
    void supports(){
        for(auto& q:pieces)if(q.type!=4){
            V4 y{};
            for(int i=0;i<q.n;i++)y=y+x[q.ids[i]];
            y=y*(1./q.n);
            for(int l=0;l<9;l++){
                V4 z=x[q.ids[0]];
                for(int i=1;i<q.n;i++)if(dot(x[q.ids[i]]-z,y-p[q.type])<0)z=x[q.ids[i]];
                double d=sq(z-y);
                if(d>1e-14)y=y+(z-y)*clamp(dot(p[q.type]-y,z-y)/d,0.,1.);
            }
            q.normal=y-p[q.type];
        }
    }
    double support_violation(const Piece& q,const V4& v,V4& g)const{
        if(q.type==4){g={0,0,0,-1};return v[3]+.5;}
        V4 u=v-p[q.type],e=q.normal;
        auto y=aff(u*2-e),z=aff(e);
        V5 aux{};
        double bias=0.;
        int k=0;
        for(int i=0;i<3;i++)for(int j=i+1;j<4;j++){
            double cost=y[i]*z[j]+y[j]*z[i];
            double d=(cost>0?low[k]:high[k])-deficits[k];
            ++k;
            bias+=cost*d;
            aux[i]+=z[j]*d;
            aux[j]+=z[i]*d;
        }
        g=e+dual(aux)*.5;
        return (.5-.5*dot(e,u*2-e)-.25*bias);
    }
    double outside(double shift,double step){
        double worst=-1;
        for(auto& q:pieces)for(int i=0;i<q.n;i++){
            int a=q.ids[i];
            V4 g{};
            double miss=support_violation(q,x[a],g);
            worst=max(worst,miss);
            if(miss>shift&&step>0)x[a]=x[a]+g*(step*(miss-shift)/max(1e-12,sq(g)));
        }
        return worst;
    }
    using Duo=array<int,2>;
    vector<Duo> cand{};
    void active(double r){
        cand.clear();
        for(auto& ids:bycol)for(size_t i=0;i<ids.size();i++){
            int a=ids[i];const V4& v=x[a];
            for(size_t j=0;j<i;j++){
                int b=ids[j];
                if(sq(v-x[b])>r*r)cand.push_back({a,b});
            }
        }
    }
    double inside(double target,double step){
        double worst=0.;
        for(auto [a,b]:cand){
            V4 delta=x[a]-x[b],grad{};
            double q=sq(delta)+adjust(delta,grad,true);
            worst=max(q,worst);
            if(q>target*target&&step>0){
                V4 f=delta+grad*.5;
                V4 u=f*(step*(q-target*target)/(4*sq(f)));
                x[a]=x[a]-u;x[b]=x[b]+u;
            }
        }
        return sqrt(worst);
    }
    void rebuild(){
        for(auto& ids:bycol)ids.clear();
        fill(masks.begin(),masks.end(),0);
        for(int i=0;i<int(parents.size());i++)for(int a:parentPoints[i])masks[a]|=1<<colours[i];
        for(int a=0;a<int(x.size());a++)for(int c=0;c<5;c++)if(masks[a]>>c&1)bycol[c].push_back(a);
    }
    void save(const string& path) const{
        ofstream out(path);
        out<<nbase<<" "<<x.size()<<" "<<parents.size()<<" "<<pieces.size()<<"\n";
        // Reference coordinates in (u0,u1,u2,h), fourth coefficient by sum.
        for(int i=0;i<nbase;i++){
            auto z=aff(dirs[i]);
            for(int j:{0,1,2,4})out<<llround(z[j]*10000)<<" ";
            out<<types[i]<<"\n";
        }
        auto write=[&](V4 pt){
            auto z=aff(pt);
            for(int j:{0,1,2,4})out<<llround(z[j]*10000000)<<" ";
            out<<"\n";
        };
        for(auto& v:x)write(v);
        for(size_t j=0;j<parents.size();j++){
            for(auto a:parents[j])out<<a<<" ";
            out<<colours[j]<<"\n";
        }
        for(const auto& part:pieces)write(part.normal);
        if(!out)abort();
    }
    double scan(){
        active(.89);
        return inside(0.,0.);
    }
    vector<int> winner{};
    vector<V4> deriv{};
    vector<double> gain{};
    // Project vertices radially onto all incident exterior half-spaces.
    void project(vector<V4>& dir,bool cold){
        int n=int(x.size());
        winner.assign(n,-1);
        deriv.assign(n,V4{});
        gain.assign(n,0.);
        for(int j=0;j<int(pieces.size());j++){
            auto& q=pieces[j];
            for(int i=0;i<q.n;i++){
                int a=q.ids[i];
                V4 g{};
                double r=1.;
                for(int l=0;l<(cold?1:3);l++){
                    double miss=support_violation(q,dir[a]*r,g);
                    double scalar=dot(g,dir[a]);
                    r+=(miss+.000002)/max(.01,scalar);
                    if(high==low||abs(miss+.000002)<1.e-10)break;
                }
                if(r>gain[a]){
                    gain[a]=r;
                    winner[a]=j;
                    deriv[a]=g;
                }
            }
        }
        for(int i=0;i<n;i++)x[i]=dir[i]*gain[i];
    }
    double train(int steps,double lr,double smoothness){
        int n=int(x.size());
        vector<V4> dir=x,saved=x,mom(n),grad(n);
        vector<Piece> bestpieces=pieces;
        vector<double> var(n,0.),d;
        for(auto& u:dir)nrm(u);
        double best=1e10;
        if(lr>=.0005)supports();
        for(int iter=0;iter<=steps;iter++){
            auto frac=double(iter)/steps;
            double temp=lr<.0005 ? 2000*pow(55.,min(1.,frac/.93)):160*pow(320.,min(1.,frac/.93));
            double rate=lr*pow(.0015,max(0.,(frac-.25)/.75));
            if(iter%5==0&&lr>=.0005)supports();
            project(dir,lr>=.0005);
            if(iter%25==0)active(iter<50?.94:.965);
            if(cand.empty())active(.88);
            d.resize(cand.size());
            double maxd=0.;
            for(int j=0;j<int(cand.size());j++){
                auto [a,b]=cand[j];
                V4 delta=x[a]-x[b],g{};
                double q=sq(delta);
                if(q>.905)q+=adjust(delta,g,true);
                d[j]=q;
                maxd=max(maxd,q);
            }
            if(iter%25==0&&maxd<best*best){
                best=sqrt(maxd);
                saved=x;
                bestpieces=pieces;
            }
            if(iter%200==0)cout<<"it "<<iter<<" current "<<sqrt(maxd)<<" best "<<best<<" active "<<cand.size()<<endl;
            if(iter==steps)break;
            double total=0.;
            fill(grad.begin(),grad.end(),V4{});
            for(int j=0;j<int(cand.size());j++)if((maxd-d[j])*temp<17.){
                double weight=exp((d[j]-maxd)*temp);
                auto [a,b]=cand[j];
                V4 delta=x[a]-x[b],g{};
                adjust(delta,g,true);
                auto f=(delta*2+g)*weight;
                total+=weight;
                grad[a]=grad[a]+f;
                grad[b]=grad[b]-f;
            }
            for(int i=0;i<n;i++){
                auto u=dir[i];
                V4 g=grad[i]-deriv[i]*(dot(u,grad[i])/max(.01,dot(deriv[i],u)));
                g=g*(gain[i]/total);
                mom[i]=mom[i]*.85+g*.15;
                var[i]=var[i]*.94+sq(g)*.06;
                V4 delta=mom[i]*(-rate/(sqrt(var[i])+1e-8));
                dir[i]=dir[i]+delta;
                nrm(dir[i]);
            }
            if(frac<.9){
                double factor=smoothness*pow(.001,frac/.9);
                for(int i=0;i<n;i++){
                    V4 v{};
                    for(int j:neighbours[i])v=v+dir[j];
                    v=v*(1./neighbours[i].size());
                    auto delta=v-dir[i];
                    dir[i]=dir[i]+delta*factor;
                    nrm(dir[i]);
                }
            }
        }
        x.swap(saved);
        pieces.swap(bestpieces);
        return best;
    }

};
int main(int argc,char**argv){
    if(argc!=9&&argc!=10)return 1;
    auto t=clock();
    Mesh m{};
    ifstream in(argv[1]);
    m.read(in);
    m.box(stod(argv[3]));
    m.build(stoi(argv[2]),stod(argv[4]),0);
    if(argc==10)m.warm(argv[9]);
    cout<<"mesh "<<m.nbase<<" "<<m.x.size()<<" "<<m.pieces.size()<<endl;
    double v=m.train(stoi(argv[5]),stod(argv[7]),stod(argv[6]));
    cout<<"end "<<v<<" "<<m.scan()<<" "<<m.outside(0.,0.)<<" "<<double(clock()-t)/CLOCKS_PER_SEC<<"s"<<endl;
    m.save(argv[8]);
}
