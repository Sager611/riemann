// Certificate 1. Reads the data of one contact box and checks the finite conditions of PROOF.md, section 5, in double arithmetic with safety margins (combinatorics and degree in integers).
// build: clang++ -O3 -std=c++17 -ffp-contract=off -o check1 check1.cpp     usage: check1 box.bin T     exit code 0 = accepted
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <vector>
#include <array>
#include <map>
#include <algorithm>
using namespace std; typedef __int128 I; static const double Q=16777216.0, M1=1e-6;
#define FAIL(...) do{printf("REJECTED: ");printf(__VA_ARGS__);printf("\n");return 1;}while(0)
struct P3{int c,t,n,p[12];};
static I det(const I v[4][4]){ I d=0; for(int k=0;k<4;k++){ I m[3][3]; for(int i=1;i<4;i++){int q=0;for(int j=0;j<4;j++)if(j!=k)m[i-1][q++]=v[i][j];} I e=m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]); d+=(k&1?-1:1)*v[0][k]*e; } return d; }

// Directed enclosures of the decimal parameters. No transcendental library
// call participates in an acceptance test. Compile without fast-math.
#include <cfenv>
#include <limits>
#include <string>
#ifdef __FAST_MATH__
#error IEEE arithmetic required
#endif
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
using D=int64_t;
constexpr D DEN=1000000000;
static D decimal(const char *s){
    D x=0, scale=DEN;
    bool seen=false, dot=false;
    for(;*s;s++){
        if(*s=='.' && !dot){dot=true;continue;}
        if(*s<'0'||*s>'9'||x>1000000000000LL)return -1;
        if(dot){if(scale==1)return -1;scale/=10;}
        seen=true; x=x*10+(*s-'0');
    }
    return seen && x<=360*DEN/scale ? x*scale : -1;
}
struct Range { double a,b; };
static double down(double x){return nextafter(x,-INFINITY);}
static double up(double x){return nextafter(x,INFINITY);}
static Range point(double x){return {x,x};}
static Range operator+(Range x,Range y){return {down(x.a+y.a),up(x.b+y.b)};}
static Range operator-(Range x){return {-x.b,-x.a};}
static Range operator*(Range x,Range y){
    double p[]={x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b};
    return {down(*min_element(p,p+4)),up(*max_element(p,p+4))};
}
static Range operator/(Range x,double y){return {down(x.a/y),up(x.b/y)};}
static Range root(D n){
    D lo=0,hi=1LL<<48;
    while(hi-lo>1){
        D k=(lo+hi)/2;
        if(I(k)*k*DEN<=(I(n)<<94))lo=k;else hi=k;
    }
    return {lo*0x1p-47,hi*0x1p-47};
}
static array<Range,2> trig(D deg){
    D k=(deg+45*DEN)/(90*DEN);
    Range pi=Range{3141592653589793.,3141592653589794.}/1e15;
    Range x=point(double(deg-k*90*DEN))*pi/double(180*DEN);
    Range c=point(1),s=x,dc=c,ds=s,xx=-(x*x);
    for(int j=2;j<=20;j+=2){
        dc=dc*xx/(j*(j-1)); ds=ds*xx/(j*(j+1));
        c=c+dc; s=s+ds;
    }
    // |x| <= pi/4: both remainders <= 1/22! < 2^-69.
    Range err={-0x1p-69,0x1p-69};c=c+err;s=s+err;
    for(;k>0;k--){Range t=c;c=-s;s=t;}
    return {c,s};
}
constexpr double ERR=0x1p-38;
static double representative(Range x,bool perturb=false){
    double v=(x.a+x.b)*0.5+(perturb?0x1p-22:0);
    if(!(x.a<=x.b && up(v-ERR)<=x.a && down(v+ERR)>=x.b && fabs(v)<2)){
        puts("REJECTED: contact enclosure");exit(1);
    }
    return v;
}
int main(int ac,char**av){
  if(ac!=3||fegetround()!=FE_TONEAREST)FAIL("arguments or rounding");
  D target=decimal(av[2]);
  if(target<=0||target>999700000)FAIL("target");
  FILE*f=fopen(av[1],"rb"); if(!f)FAIL("no file"); int hd[6]; if(fread(hd,4,6,f)!=6||hd[0]!=0x42345431||hd[4]!=16||hd[5]!=3)FAIL("header"); if(hd[1]<4||hd[1]>200000||hd[2]<0||hd[2]>200000||hd[3]<1||hd[3]>200000)FAIL("counts"); int NB=hd[1],NC=hd[2],NT=hd[3],N=NB+NC,L=16; char tx[8][24]; if(fread(tx,1,192,f)!=192)FAIL("box"); D b[8]; for(int i=0;i<8;i++){
      if(!memchr(tx[i],0,24)||(b[i]=decimal(tx[i]))<0)FAIL("decimal");
  }
  vector<unsigned char> ty(NB),h0(N); vector<array<int,4>> cut(NC); vector<array<int,5>> tet(NT); vector<array<int,4>> y((size_t)L*N); if(fread(ty.data(),1,NB,f)!=(size_t)NB||fread(h0.data(),1,N,f)!=(size_t)N||fread(cut.data(),16,NC,f)!=(size_t)NC||fread(tet.data(),20,NT,f)!=(size_t)NT||fread(y.data(),16,(size_t)L*N,f)!=(size_t)L*N)FAIL("short file");
  // box and contacts at the corners
  for(int j=0;j<8;j+=2)if(b[j]>=b[j+1]||b[j+1]-b[j]>(j?6100000000LL:10000000))FAIL("width");
  if(b[0]<300000000||b[1]>334000000||b[3]>24200000000LL)FAIL("box size");
  double Rl[16],p[16][3][3],rmin=9;
  const double S3=representative(root(3*DEN));
  for(int l=0;l<L;l++){
    Range r=root(3*b[l&1]);
    Rl[l]=representative(r); rmin=min(rmin,Rl[l]);
    auto be=trig(b[2+(l>>1&1)]);
    D ph[]={0,b[4+(l>>2&1)],b[6+(l>>3&1)]};
    for(int i=0;i<3;i++){
      auto sc=trig(ph[i]);
      p[l][i][0]=representative(r*be[0]*sc[0],getenv("B4_BAD_CONTACT")&&l==0&&i==0);
      p[l][i][1]=representative(r*be[0]*sc[1]);
      p[l][i][2]=representative(-r*be[1]);
    }
  }
  // combinatorics
  for(const auto &u:y){
    D norm2=0;
    for(int a:u){
      if(a< -20971520||a>20971520)FAIL("coordinate");
      norm2+=D(a)*a;
    }
    if(I(norm2)*DEN*DEN>I(3)*target*target*(I(1)<<48))FAIL("point norm");
  }
  for(auto t:ty)if(t>3)FAIL("type"); map<vector<int>,int> id; for(int c=0;c<NC;c++){ vector<int> v; for(int k:cut[c])if(k>=0){if(k>=NB)FAIL("cut");v.push_back(k);} if(v.size()<2||!is_sorted(v.begin(),v.end()))FAIL("cut order"); int m=0;for(int a:v){if(m>>ty[a]&1)FAIL("cut types");m|=1<<ty[a];} if(!id.emplace(v,NB+c).second)FAIL("cut twice"); }
  vector<P3> pc; vector<int> col(N,0); map<array<int,3>,array<int,2>> fc; for(auto&t:tet){ for(int i=0;i<4;i++){if(t[i]<0||t[i]>=NB)FAIL("tet");for(int j=0;j<i;j++)if(t[i]==t[j])FAIL("tet repeats");} if(t[4]<0||t[4]>3)FAIL("colour"); int un=0;for(int i=0;i<4;i++)un|=1<<ty[t[i]];
    for(int w=0;w<4;w++)if(un>>w&1){ P3 q{};q.c=t[4];q.t=w;q.n=0; for(int i=0;i<4;i++)if(ty[t[i]]==w)q.p[q.n++]=t[i]; for(int m=1;m<16;m++)if(m&(m-1)){ vector<int> v;int s=0;bool ok=true;for(int i=0;i<4;i++)if(m>>i&1){if(s>>ty[t[i]]&1)ok=false;s|=1<<ty[t[i]];v.push_back(t[i]);} if(!ok||!(s>>w&1))continue; sort(v.begin(),v.end()); auto it=id.find(v); if(it==id.end())FAIL("missing cut point"); q.p[q.n++]=it->second; } for(int i=0;i<q.n;i++)col[q.p[i]]|=1<<q.c; pc.push_back(q); }
    for(int k=0;k<4;k++){ int g[3],q=0;for(int j=0;j<4;j++)if(j!=k)g[q++]=t[j]; int s=k&1?-1:1;for(int i=0;i<3;i++)for(int j=0;j<i;j++)if(g[j]>g[i])s=-s; array<int,3> h={g[0],g[1],g[2]};sort(h.begin(),h.end()); auto&z=fc[h]; z[0]++;z[1]+=s; } }
  long bdry=0; for(auto&z:fc){ if(z.second[0]==2){if(z.second[1])FAIL("orientation");} else if(z.second[0]==1){ bdry++; const auto&h=z.first; for(int a:h)if(!h0[a])FAIL("boundary corner off the mirror"); for(int m=1;m<8;m++)if(m&(m-1)){vector<int> v;for(int i=0;i<3;i++)if(m>>i&1)v.push_back(h[i]); auto it=id.find(v); if(it!=id.end()&&!h0[it->second])FAIL("boundary cut point off the mirror");} } else FAIL("face in three tets"); }
  for(int l=0;l<L;l++)for(int a=0;a<N;a++){ int h=y[(size_t)l*N+a][3]; if(h<0||(h0[a]&&h!=0))FAIL("height"); }
  // half-space conditions
  size_t np=pc.size(); vector<array<int,4>> e((size_t)L*np); if(fread(e.data(),16,(size_t)L*np,f)!=(size_t)L*np||fgetc(f)!=EOF)FAIL("normals"); fclose(f); double mg=9,nmax=-9; for(size_t q=0;q<np;q++){ const P3&c=pc[q]; double E[16][4],eb[4]={0,0,0,0}; for(int l=0;l<L;l++){double s=0;for(int j=0;j<4;j++){int a=e[l*np+q][j];if(a< -16777216||a>16777216)FAIL("normal coordinate");E[l][j]=e[l*np+q][j]/Q;s+=E[l][j]*E[l][j];eb[j]+=E[l][j]/L;} if(s>1)FAIL("normal too long");} double D2=0;for(int l=0;l<L;l++){double s=0;for(int j=0;j<4;j++)s+=(E[l][j]-eb[j])*(E[l][j]-eb[j]);D2=max(D2,s);} double ss=c.t?S3:rmin;
    if(c.t)for(int l=0;l<L;l++)for(int m=0;m<L;m++){double s=0;for(int j=0;j<3;j++)s+=E[l][j]*p[m][c.t-1][j]; nmax=max(nmax,s); if(s>-0.700000001)FAIL("normal not opposite to the contact");}
    double z[12][16][4]{}; for(int i=0;i<c.n;i++)for(int l=0;l<L;l++){const auto&v=y[(size_t)l*N+c.p[i]];for(int j=0;j<4;j++)z[i][l][j]=v[j]/Q-(c.t&&j<3?p[l][c.t-1][j]:0);}
    for(int l=0;l<L;l++)for(int m=l;m<L;m++){ double d=0;for(int j=0;j<4;j++)d+=(E[l][j]-E[m][j])*(E[l][j]-E[m][j]); double need=(c.t?S3:0.5*(Rl[l]+Rl[m]))-0.5*ss*d+0.5*ss*D2; for(int i=0;i<c.n;i++){ double s=0;for(int j=0;j<4;j++)s+=E[l][j]*z[i][m][j]+E[m][j]*z[i][l][j]; mg=min(mg,0.5*s-need); } } } if(!(mg>=M1+1e-9))FAIL("half-space margin %.3g",mg);
  // distances: colours 0,1,2 against the mirror image, colour 3 directly
  double big=0; for(int l=0;l<L;l++){ const auto*Y=&y[(size_t)l*N]; for(int k=0;k<4;k++){ vector<double> x[4]; for(int a=0;a<N;a++)if(col[a]>>k&1)for(int j=0;j<4;j++)x[j].push_back(Y[a][j]); size_t n=x[0].size(); double sg=k<3?-1:1; for(size_t i=0;i<n;i++){ double a0=x[0][i],a1=x[1][i],a2=x[2][i],a3=sg*x[3][i],m=a0*a0+a1*a1+a2*a2+a3*a3; for(size_t j=0;j<=i;j++){double d=(a0-x[0][j])*(a0-x[0][j])+(a1-x[1][j])*(a1-x[1][j])+(a2-x[2][j])*(a2-x[2][j])+(a3-x[3][j])*(a3-x[3][j]); m=d>m?d:m;} if(m>big)big=m; } } } if(I(big)*DEN*DEN>I(3)*target*target*(I(1)<<48))FAIL("distance %.6f",sqrt(big/3)/Q);
  // degree at corner 0: signed number of simplices of the barycentric subdivision whose cone contains a fixed direction
  static const int rays[4][4]={{1237,-4519,2113,7901},{-3011,1709,5003,4007},{2503,3109,-4001,5501},{-1511,-2707,-3301,6007}}; int deg=0; bool good=false; for(int r=0;r<4&&!good;r++){ good=true;deg=0; const int*ray=rays[r];
    for(auto&t:tet){ // centres of the faces of the tet as sums of data points
      D c[16][4]{}; for(int m=1;m<16;m++){ int s=0;for(int i=0;i<4;i++)if(m>>i&1)s|=1<<ty[t[i]]; for(int j=0;j<4;j++)c[m][j]=0; if(!(s&(s-1))){for(int i=0;i<4;i++)if(m>>i&1)for(int j=0;j<4;j++)c[m][j]+=y[t[i]][j];} else for(int w=1;w<16;w++)if((w&m)==w&&(w&(w-1))){ int u=0;bool ok=true;vector<int> v;for(int i=0;i<4;i++)if(w>>i&1){if(u>>ty[t[i]]&1)ok=false;u|=1<<ty[t[i]];v.push_back(t[i]);} if(!ok||u!=s)continue; sort(v.begin(),v.end()); const auto&z=y[id[v]]; for(int j=0;j<4;j++)c[m][j]+=z[j]; }  }
      // Strict separating linear forms vanishing on the test ray.
      bool separated=false;
      for(int j=0;j<3;j++){
        bool pos=true,neg=true;
        for(int m=1;m<16;m++){
          D side=c[m][j]*ray[3]-c[m][3]*ray[j];
          pos&=side>0; neg&=side<0;
        }
        separated|=pos||neg;
      }
      if(separated)continue;
      int pr[4]={0,1,2,3}; do{ int s=1;for(int i=0;i<4;i++)for(int j=0;j<i;j++)if(pr[j]>pr[i])s=-s; int m=0; I v[4][4]; for(int i=0;i<4;i++){m|=1<<pr[i];for(int j=0;j<4;j++)v[i][j]=c[m][j];} I d=det(v); int neg=0,pos=0,zer=0; for(int i=0;i<4;i++){ I w[4][4];memcpy(w,v,sizeof w);for(int j=0;j<4;j++)w[i][j]=ray[j]; I g=det(w); if(g>0)pos++;else if(g<0)neg++;else zer++; } if(d==0){ if(!(pos&&neg))good=false; continue; } if((d>0&&neg)||(d<0&&pos))continue; if(zer){good=false;continue;} deg+=d>0?s:-s; }while(next_permutation(pr,pr+4)); if(!good)break; } }
  if(!good)FAIL("no generic direction"); if(deg!=1&&deg!=-1)FAIL("degree %d",deg);
  printf("ACCEPTED r %s %s beta %s %s phi2 %s %s phi3 %s %s  T %.6f margin %.2e normals %.3f points %d pieces %zu mirror faces %ld degree %d\n",tx[0],tx[1],tx[2],tx[3],tx[4],tx[5],tx[6],tx[7],sqrt(big/3)/Q,mg,nmax,N,np,bdry,deg); return 0; }
