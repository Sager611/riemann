#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using Q=std::array<double,5>;
using V=std::array<double,4>;
constexpr double pi=3.14159265358979323846, eps=2e-12, inf=1e100;
struct Arc { double end,r,a,s; };
struct Pair { double u,v; };
struct Node { double l,r; Pair p,q; };
struct Shape {
    std::string name;
    double k,m=0,R=0;
    std::vector<Arc> arc;
    std::vector<std::pair<double,double>> spec;
    std::array<std::vector<Node>,2> nodes;
    Shape(std::string n,double cubic,std::vector<std::pair<double,double>> sp):
        name(std::move(n)),k(cubic),spec(std::move(sp)) {
        double a=.5,s=0,c=1,t=0;
        for(auto [end,r]:spec){
            const double b=std::sqrt(std::max(0.,1-end*end));
            arc.push_back({std::asin(end),r,a-r*c,s-r*t});
            a+=r*(b-c); s+=r*(end-t); c=b; t=end;
            if(r<2*std::abs(k)-eps || r>1-2*std::abs(k)+eps) throw std::runtime_error("curvature "+name);
        }
        if(std::abs(s-.5)>eps || std::abs(t-1)>eps) throw std::runtime_error("balance "+name);
        std::vector<std::pair<double,double>> grid;
        const auto add=[&](double z){const double c0=std::cos(z);grid.emplace_back(c0,h(z,c0)-.5);};
        if(k!=0){
            for(int i=0;i<=512;i++) add((pi/2)*i/512);
            for(auto ar:arc) add(ar.end);
        }
        double lo=-.5,hi=.5;
        for(int i=0;i<42;i++){
            m=(lo+hi)/2;
            double pos=0,neg=0;
            const auto update=[&](double v){pos=std::max(pos,v);neg=std::max(neg,-v);};
            for(auto [c0,d]:grid) update(d-m*c0);
            if(k==0){
                double l=0;
                for(auto ar:arc){
                    const double a0=ar.a-m;
                    const auto val=[&](double z){return ar.r-.5+a0*std::cos(z)+ar.s*std::sin(z);};
                    update(val(l));update(val(ar.end));
                    double z=std::atan2(ar.s,a0);
                    if(z<0) z+=pi;
                    if(z>l&&z<ar.end) update(val(z));
                    l=ar.end;
                }
            }
            R=.5+std::max(pos,neg);
            if(pos>neg) lo=m; else hi=m;
        }
        if(name=="RT"){m=.5-1/std::sqrt(3.);R=1/std::sqrt(3.);}
        if(name=="cubic"){m=-k/4;R=.5+k/4;}
        // For cubic blends the continuous support optimum can exceed a 512-grid maximum
        // by < 2*(pi/1024)^2/8, using |H''| <= 2 on the centering search interval.
        for(int sign: {1,-1}){
            auto& out=nodes[sign<0];
            double l=0;
            for(auto ar:arc){
                if(ar.end>l) out.push_back({l,ar.end,pair(l,sign),pair(ar.end,sign)});
                l=ar.end;
            }
        }
    }
    const Arc& at(double z)const{
        auto i=std::lower_bound(arc.begin(),arc.end(),z,[](const Arc& a,double b){return a.end<b;});
        return i==arc.end()?arc.back():*i;
    }
    double h(double z,double c)const{
        const auto ar=at(z);
        return ar.r+(ar.a-m)*c+ar.s*std::sin(z)+k*(c*c-1)*c;
    }
    double support(double c)const{const double v=h(std::acos(std::min(1.,std::abs(c))),std::abs(c));return c>=0?v:1-v;}
    static double ratio(double a,double t){return t<=1e-14?(a>=0?inf:-inf):a/t;}
    Pair pair(double z,int sign)const{
        const auto ar=at(z);
        const double c=std::cos(z),s=std::sin(z),cc=c*c;
        const double a=ar.a-m+ar.r*c+k*(cc*(3-2*cc)-1);
        const double p=ar.s+ar.r*s-2*k*c*cc*s;
        const double u=ratio(sign*a,p),v=ratio(sign*(a-c),s-p);
        return sign>0?Pair{u,v}:Pair{v,u};
    }
    void print(std::ostream& out)const{
        out<<name<<' '<<k;
        for(auto [t,r]:spec) out<<' '<<t<<':'<<r;
        out<<'\n';
    }
};

struct Section {
    V a{},delta{},cap{};
    std::array<V,4> G{};
    std::array<std::array<double,4>,4> id{};
    std::array<std::array<int,3>,4> others{};
    explicit Section(const Q& q){
        for(int j=0;j<4;j++){
            a[j]=q[j];delta[j]=q[4]-q[j];cap[j]=std::sqrt(std::max(0.,2-delta[j]*delta[j]));
            for(int k=0,t=0;k<4;k++) if(k!=j) others[j][t++]=k;
        }
        for(int j=0;j<4;j++)for(int k=0;k<4;k++)G[j][k]=1+(j==k)-delta[j]*delta[k];
        for(int j=0;j<4;j++)for(int k=j+1;k<4;k++)
            id[j][k]=1/(G[j][j]*G[k][k]-G[j][k]*G[j][k]);
    }
    bool hit(Pair p)const{
        if(p.u+p.v<0) return false;
        V lo{},hi{};
        double left=0,right=0;
        for(int j=0;j<4;j++){
            lo[j]=std::max(-cap[j],-p.u*delta[j]);
            hi[j]=std::min(cap[j],p.v*delta[j]);
            if(lo[j]>hi[j]+eps) return false;
            const double l=a[j]*lo[j],h=a[j]*hi[j];left+=std::min(l,h);right+=std::max(l,h);
        }
        if(left>eps||right<-eps) return false;
        bool low=p.u>=0&&p.v>=0,high=false;
        for(int f=0;f<4;f++){
            if(std::abs(a[f])<1e-15) continue;
            const auto idx=others[f];
            const int j=idx[0],k=idx[1],l=idx[2];
            for(int b=0;b<8;b++){
                const double x=b&1?hi[j]:lo[j],y=b&2?hi[k]:lo[k],z=b&4?hi[l]:lo[l];
                const double w=-(a[j]*x+a[k]*y+a[l]*z)/a[f];
                if(w<lo[f]-eps||w>hi[f]+eps) continue;
                const double s=x+y+z+w,F=x*x+y*y+z*z+w*w-.2*s*s;
                high|=F>=1-eps;low|=F<=1+eps;
                if(high&&low) return true;
            }
        }
        if(!high) return false;
        if(low) return true;
        for(int j=0;j<4;j++)for(double b:{lo[j],hi[j]}){
            const double x=b/G[j][j];
            if(b*x>1+eps) continue;
            bool ok=true;
            for(int l=0;l<4;l++) if(l!=j){const double v=x*G[l][j];ok&=v>=lo[l]-eps&&v<=hi[l]+eps;}
            if(ok) return true;
        }
        for(int j=0;j<4;j++)for(int k=j+1;k<4;k++){
            const double v=id[j][k];
            if(!(v>0&&v<1e16)) continue;
            for(double b:{lo[j],hi[j]})for(double c:{lo[k],hi[k]}){
                const double x=(b*G[k][k]-c*G[j][k])*v,y=(c*G[j][j]-b*G[j][k])*v;
                if(b*x+c*y>1+eps) continue;
                bool ok=true;
                for(int l=0;l<4;l++) if(l!=j&&l!=k){
                    const double w=x*G[l][j]+y*G[l][k];ok&=w>=lo[l]-eps&&w<=hi[l]+eps;
                }
                if(ok) return true;
            }
        }
        return false;
    }
    int refine(const Shape& b,const Node& n,int sign,double tol)const{
        if(!hit({n.p.u,n.q.v})) return 0;
        const double c=(n.l+n.r)/2;const auto p=b.pair(c,sign);
        if(hit(p)) return 2;
        if(n.r-n.l<=tol) return 1;
        const int x=refine(b,{n.l,c,n.p,p},sign,tol);
        return x==2?2:std::max(x,refine(b,{c,n.r,p,n.q},sign,tol));
    }
    int flag(const Shape& b,int sign,double tol)const{
        const auto& nodes=b.nodes[sign<0];
        for(const auto& n:nodes) if(hit(n.p)||hit(n.q)) return 2;
        int v=0;
        for(const auto& n:nodes){
            v=std::max(v,refine(b,n,sign,tol));
            if(v==2) break;
        }
        return v;
    }
};
using Spec=std::vector<std::pair<double,double>>;
Spec mix(Spec a,Spec b,double t){
    Spec c;size_t i=0,j=0;
    while(i<a.size()&&j<b.size()){
        const double end=std::min(a[i].first,b[j].first);
        const double r=t*a[i].second+(1-t)*b[j].second;
        if(!c.empty()&&std::abs(c.back().second-r)<1e-14)c.back().first=end;
        else c.emplace_back(end,r);
        if(a[i].first==end)i++;
        if(b[j].first==end)j++;
    }
    return c;
}
void make(){
    const Spec rt={{.5,0},{1,1}},sp={{1,.5}};
    std::cout<<std::setprecision(17);
    const auto emit=[](const Shape& b){if(b.R*b.R>=.314-1e-7)b.print(std::cout);};
    emit(Shape("RT",0,rt));emit(Shape("cubic",.25,sp));
    for(int j=1;j<25;j++){
        const double t=j/25.;
        emit(Shape("RT_cubic_"+std::to_string(j),(1-t)*.25,mix(rt,sp,t)));
        emit(Shape("RT_ball_"+std::to_string(j),0,mix(rt,sp,t)));
        const double l=t*.5;
        emit(Shape("single_"+std::to_string(j),0,{{l,0},{l+.5,1},{1,0}}));
    }
    std::mt19937_64 g(83091845);
    std::uniform_real_distribution<double> U(0,1);
    for(int j=0;j<240;j++){
        const int n=2+j%3;
        std::vector<double> z(n),w(n);
        double a=0,b=0;
        for(int i=0;i<n;i++){
            const double l=U(g),r=U(g);
            z[i]=j%2?std::pow(l,4):l;w[i]=j%2?std::pow(r,4):r;
            a+=z[i];b+=w[i];
        }
        Spec p;double s=0;
        for(int i=0;i<n;i++){
            s+=.5*z[i]/a;p.emplace_back(s,0);
            s+=.5*w[i]/b;p.emplace_back(s,1);
        }
        p.back().first=1;
        const std::string tag=std::to_string(j);
        Shape x("bang_"+tag,0,p);
        emit(x);
        if(x.R*x.R>=.314&&j%3==0){
            for(double target:{.31402,.317,.321}){
                if(x.R*x.R<=target)continue;
                double lo=0,hi=1;
                for(int k=0;k<22;k++){
                    const double t=(lo+hi)/2;
                    if(std::pow(Shape("fit",0,mix(p,sp,t)).R,2)<target)lo=t;else hi=t;
                }
                emit(Shape("bang_ball_"+tag+"_"+std::to_string(target),0,mix(p,sp,hi)));
            }
        }
        if(j%5==0)emit(Shape("bang_RT_"+tag,0,mix(p,rt,.1+.7*U(g))));
        if(j%5==1){
            const double t=.1+.8*U(g);
            emit(Shape("bang_cubic_"+tag,(1-t)*.25,mix(p,sp,t)));
        }
    }
    for(double d:{.00025,.001,.004,.012,.03,.065}){
        for(int a=0;a<=5;a++)for(int b=0;b<=5;b++){
            const double l=(.5-d)*a/5, r=.5+(.5-d)*b/5;
            // Fill [l,l+d] and [.5,1] except [r,r+d].
            Spec s={{l,0},{l+d,1},{.5,0},{r,1},{r+d,0},{1,1}};
            const auto code=std::to_string(d)+"_"+std::to_string(a)+"_"+std::to_string(b);
            for(double t:{.33,1.}){
                const auto tag=code+(t==1.?"_full":"_mix");
                emit(Shape("swap_"+tag,0,mix(s,rt,t)));
            }
        }
    }
    for(double target:{.31402,.315,.317,.321,.325}){
        const double t=(std::sqrt(target)-.5)/(1/std::sqrt(3.)-.5);
        emit(Shape("RT_ball_fit_"+std::to_string(target),0,mix(rt,sp,t)));
    }
}
std::vector<Shape> read(const std::string& path){
    std::ifstream in(path);
    if(!in)throw std::runtime_error("profile input");
    std::vector<Shape> b;
    for(std::string line;std::getline(in,line);){
        const auto j=line.find(' ');if(j==std::string::npos)continue;
        size_t k=0;const double cubic=std::stod(line.substr(j),&k);
        Spec s;
        for(size_t p=j+k;p<line.size();){
            size_t a=0,c=0;const double t=std::stod(line.substr(p),&a);
            if(line.at(p+a)!=':')throw std::runtime_error("profile coordinate");
            const double r=std::stod(line.substr(p+a+1),&c);
            s.emplace_back(t,r);p+=a+c+1;
        }
        b.emplace_back(line.substr(0,j),cubic,s);
    }
    return b;
}
struct Avg {
    double w=0,b=0,hi=0,s=0,ww=0,bb=0,bw=0,ss=0;
    void add(double y,double x,double u){
        const double z=x-y;
        w+=y;b+=x;hi+=u;s+=z;ww+=y*y;bb+=x*x;bw+=x*y;ss+=z*z;
    }
    void print(int n)const{
        const double r=b/w,ratio_se=std::sqrt(std::max(0.,bb-2*r*bw+r*r*ww)*n/(n-1))/w;
        const double signed_se=std::sqrt(std::max(0.,ss-s*s/n)/(n-1)/n);
        std::cout<<'\t'<<r<<'\t'<<hi/w<<'\t'<<w/n<<'\t'<<b/n<<'\t'<<hi/n<<'\t'<<s/n
            <<'\t'<<(hi-w)/n<<'\t'<<ratio_se<<'\t'<<signed_se;
    }
};
double weight(const Shape& b,const Q& q,int sign){
    double sum=0,mn=1;
    for(double j:q){const double h=b.support(sign*std::sqrt(1.25)*j);sum+=h;mn=std::min(mn,h);}
    return std::exp(std::clamp(20*sum+40*mn-69,std::log(.05),std::log(20.)));
}
bool rt_north(const Q& q){
    for(int mask=1;mask<16;mask++){
        double sum=0,z=0;
        int n=0;
        for(int j=0;j<4;j++) if(mask>>j&1){sum+=q[j];z+=q[j]*q[j];n++;}
        bool pos=true;
        for(int j=0;j<4;j++) if(mask>>j&1) pos&=q[j]+sum/(5-n)>=-eps;
        if(pos&&z+sum*sum/(5-n)>=.25-eps) return true;
    }
    return false;
}
struct Cross {
    double bb=0,bw=0,wb=0,ww=0;
    void add(double w,double x,double wr,double xr){bb+=x*xr;bw+=x*wr;wb+=w*xr;ww+=w*wr;}
    double se(const Avg& a,const Avg& r,int n)const{
        const double p=a.b/a.w,q=r.b/r.w;
        const double u=(a.bb-2*p*a.bw+p*p*a.ww)/(a.w*a.w);
        const double v=(r.bb-2*q*r.bw+q*q*r.ww)/(r.w*r.w);
        const double c=(bb-q*bw-p*wb+p*q*ww)/(a.w*r.w);
        return std::sqrt(std::max(0.,(u+v-2*c)*n/(n-1)));
    }
};
void run(const std::vector<Shape>& b,int n,std::uint64_t seed,double tol,bool paired){
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> normal;
    std::vector<Avg> out(b.size());
    std::vector<Cross> cross(b.size());
    if(b.empty()||b.front().name!="RT") throw std::runtime_error("first profile must be RT");
    for(int k=0;k<n;k++){
        Q q{},p{};double s=0,v=0;
        for(double& j:q){j=normal(rng);s+=j*.2;}
        for(double& j:q){j-=s;v+=j*j;}
        for(double& j:q)j/=std::sqrt(v);
        std::sort(q.begin(),q.end());
        for(int j=0;j<5;j++)p[j]=-q[4-j];
        const Section north(q),south(p);
        double refw=0,refx=0;
        for(size_t i=0;i<b.size();i++){
            const auto& x=b[i];
            double w=weight(x,q,1);
            const int u=north.flag(x,1,tol),v0=south.flag(x,-1,tol);
            if(x.name=="RT"&&(u!=2*rt_north(q)||v0!=2*south.hit({1/std::sqrt(3.),1/std::sqrt(3.)})))
                throw std::runtime_error("RT endpoint mismatch");
            double lo=w*((u==2)+(v0==2)),hi=w*((u!=0)+(v0!=0));
            if(paired){
                const double wr=weight(x,q,-1);
                const int r=south.flag(x,1,tol),s0=north.flag(x,-1,tol);
                w=.5*(w+wr);lo=.5*(lo+wr*((r==2)+(s0==2)));hi=.5*(hi+wr*((r!=0)+(s0!=0)));
            }
            if(i==0){refw=w;refx=lo;}
            out[i].add(w,lo,hi);
            cross[i].add(w,lo,refw,refx);
        }
    }
    std::cout<<"profile\tR2\tcenter\tratio_lo\tratio_hi\tEw\tEBw_lo\tEBw_hi\tsigned_lo\tsigned_hi\tSE_ratio\tSE_signed\tdeltaRT\tSE_deltaRT\n";
    for(size_t i=0;i<b.size();i++){
        std::cout<<std::setprecision(9)<<b[i].name<<'\t'<<b[i].R*b[i].R<<'\t'<<b[i].m;
        out[i].print(n);std::cout<<'\t'<<out[i].b/out[i].w-out[0].b/out[0].w<<'\t'<<cross[i].se(out[i],out[0],n)<<'\n';
    }
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="make"){make();return 0;}
    if(argc!=5&&argc!=6){std::cerr<<"usage: search make | search profiles N seed angle_tol [paired]\n";return 2;}
    const int n=std::stoi(argv[2]);const auto seed=std::stoull(argv[3]);const double tol=std::stod(argv[4]);
    if(n<2||tol<=0)return 2;
    run(read(argv[1]),n,seed,tol,argc==6);
}
