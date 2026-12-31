// Stream a joint support / diameter sample. All outputs are numerical.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>
#include <bit>
using Point=std::array<double,4>;
using Frame=std::array<Point,5>;
using Scores=std::array<double,5>;
using Slot=std::array<double,28>;
static double dot(const Point& x,const Point& y){
    double t=0;
    for(int k=0;k<4;k++) t+=x[k]*y[k];
    return t;
}
static double d2(const Point& x,const Point& y){
    double t=0;
    for(int k=0;k<4;k++){double a=x[k]-y[k];t+=a*a;}
    return t;
}
static double norm(const Point& x){return dot(x,x);}
static double sum(const Scores& s){double v=0;for(double a:s)v+=a;return v;}
static double low(const Scores& s){return *std::min_element(s.begin(),s.end());}
static int label(const Scores& s){return int(std::max_element(s.begin(),s.end())-s.begin());}
static double ms(const Scores& s){return *std::max_element(s.begin(),s.end());}
struct Pair{
    std::uint16_t i,j,lev;
};
static_assert(sizeof(Frame)==20*sizeof(double)&&sizeof(Slot)==28*sizeof(double));
extern "C" int sample(int n,const Point* x,int m,const Frame* grid,Slot* y,double thr,double contacttol,int named,int invalid){
    if(n<=0||n>65535||m<=0||named>n)return -1;
    std::vector<double> sq(n);
    double r=0;
    std::vector<Pair> edges;
    for(int i=0;i<n;i++){
        r=std::max(r,sq[i]=norm(x[i]));
        if(invalid){
            if(i%2==1) edges.push_back({std::uint16_t(i-1),std::uint16_t(i),3});
            continue;
        }
        for(int j=0;j<i;j++){
            double z=d2(x[i],x[j]);
            if(z>1.00000002)return -2;
            if(z>=.995*.995) {
                if(edges.size()>=6000000)return -3;
                edges.push_back({std::uint16_t(i),std::uint16_t(j),std::uint16_t((z>=.999*.999)+(z>=.9999*.9999)+(z>=thr*thr))});
            }
        }
    }
    const double R=std::sqrt(r);
    std::vector<unsigned char> colour(n);
    for(int f=0;f<m;f++){
        auto& a=grid[f];
        Scores h{},g{},mids{},r1{},r2{},r3{},site{},gap{},caps{},far{},heat{};
        double mindot=1,avgdot=0;
        int nsites=0;
        std::array<double,10> bis{};
        for(int i=0;i<n;i++){
            Scores d{};
            for(int j=0;j<5;j++){
                double v=d[j]=dot(a[j],x[i]);
                h[j]=std::max(h[j],v);
                g[j]=std::max(g[j],-v);
            }
            int j=label(d);
            colour[i]=static_cast<unsigned char>(j);
            double best=d[j];
            if(named>0? i<named:sq[i]>=r-contacttol){
                mindot=std::min(mindot,best);
                avgdot+=best;nsites++;
                for(int k=0;k<5;k++)site[k]=std::max(site[k],d[k]);
            }
            if(sq[i]<.135)continue;
            r1[j]=std::max(r1[j],sq[i]-.30*best+.0225);
            r2[j]=std::max(r2[j],sq[i]-.5*best+.0625);
            r3[j]=std::max(r3[j],sq[i]-.7*best+.1225);
            far[j]=std::max(far[j],sq[i]);
            double second=-1;
            for(int k=0;k<5;k++)if(k!=j)second=std::max(second,d[k]);
            heat[j]=std::max(heat[j],sq[i]-.50*(best-second));
            int k=0;
            for(int p=0;p<4;p++)for(int q=p+1;q<5;q++) {
                bis[k]=std::max(bis[k],-d[p]-d[q]); k++;
            }
        }
        double occ=0,cost=0,budget=0,support=0,spread=0,maxloss=0;
        double minlo=2,minhi=2;
        for(int j=0;j<5;j++){
            double u=std::min(R,1-g[j]);
            double l=std::max(1-R,h[j]);
            mids[j]=(u+l)*.5;
            gap[j]=u-l;
            minlo=std::min(minlo,l);
            minhi=std::min(minhi,u);
            double v=std::min(r1[j],std::min(r2[j],r3[j]));
            caps[j]=v;
            occ+=v>=.24994;
            cost+=std::max(0.,v-.25);
            budget+=std::max(0.,v-.23);
            if(h[j]>0)maxloss=std::max(maxloss,v/(h[j]+.01));
            double e=(h[j]-g[j])/2;
            spread+=e*e;
        }
        for(double b:bis)support+=b/std::sqrt(1.5);
        std::array<unsigned,4> bad{};
        for(Pair t:edges){
            unsigned u=colour[t.i];
            if(u==colour[t.j])bad[t.lev]|=1u<<u;
        }
        for(int k=2;k>=0;k--)bad[k]|=bad[k+1];
        auto& p=y[f];
        for(int k=0;k<=3;k++)p[3-k]=std::popcount(bad[k]);
        p[4]=sum(h)-2.5;
        p[5]=(sum(h)-sum(g))*.5;
        p[6]=sum(mids)-2.5;
        p[7]=sum(gap);
        p[8]=low(mids);
        p[9]=sum(site);
        p[10]=mindot;
        p[11]=avgdot/nsites;
        p[12]=sum(r1);
        p[13]=sum(r2);
        p[14]=sum(r3);
        p[15]=ms(caps);
        p[16]=occ;
        p[17]=cost;
        p[18]=budget;
        p[19]=support;
        p[20]=sum(far);
        p[21]=sum(heat);
        p[22]=spread;
        p[23]=maxloss;
        p[24]=minlo;
        p[25]=minhi;
        p[26]=low(h);
        p[27]=ms(mids);
    }
    return int(edges.size());
}
