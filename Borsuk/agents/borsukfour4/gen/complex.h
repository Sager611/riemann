// Coloured complexes on the half sphere h >= 0 (PROOF.md, section 3) and their numerical optimisation. Colours 0, 1, 2 are symmetric under h -> -h, colour 3 is not.
// Nothing here is trusted: check1.cpp and check2.rs verify the output.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <array>
#include <map>
#include <set>
#include <random>
#include <algorithm>
#include <cstring>
#include <string>
#include <chrono>
using namespace std; typedef array<double,4> V4; typedef array<int,4> I4; typedef array<double,3> V3;
static double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
static double evd(const char*s,double d){return getenv(s)?atof(getenv(s)):d;}
static inline double dot(const V4&a,const V4&b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3];}
static inline void nrm(V4&a){double s=1/sqrt(dot(a,a));for(auto&x:a)x*=s;}
static const double S3=1.7320508075688772;
static int NC=3; // contact balls
static double TRI=0.03; // largest step of a three-type point towards the triple curve per projection (0: only the plane R_i = R_j)
struct Con{ double rho,R,m,em; V3 v[4]; double ov[4][4]; // contacts (directions), cap radius em, overlap 2 em - theta_ij
  void init(double r,const double*z){ rho=r;R=sqrt(r);m=3/(2*r)-1;em=acos(m); for(int i=0;i<4;i++){double q=0;for(int j=0;j<3;j++){v[i][j]=z[3*i+j];q+=v[i][j]*v[i][j];} q=1/sqrt(q); for(double&t:v[i])t*=q;} for(int i=0;i<4;i++)for(int j=0;j<4;j++)ov[i][j]=2*em-acos(max(-1.,min(1.,v[i][0]*v[j][0]+v[i][1]*v[j][1]+v[i][2]*v[j][2]))); }
  double nu(const V4&n,int i)const{return n[0]*v[i][0]+n[1]*v[i][1]+n[2]*v[i][2];}
  double Rt(const V4&n,int t)const{ if(!t)return R; double u=nu(n,t-1); return R*u+sqrt(rho*u*u+3-rho); }
  double rbar(const V4&n,int*w=nullptr)const{ double rb=R; if(w)*w=0; for(int i=1;i<=NC;i++){ if(nu(n,i-1)>-m)continue; double r=Rt(n,i); if(r<rb){rb=r;if(w)*w=i;}} return rb; }
  void onto(V4&x,int i,int j)const{ double e[3],d=0,ee=0; for(int l=0;l<3;l++){e[l]=v[i-1][l]-v[j-1][l];d+=e[l]*x[l];ee+=e[l]*e[l];} if(ee<1e-12)return; for(int l=0;l<3;l++)x[l]-=d/ee*e[l]; nrm(x); }
  void capb(V4&x,int i,double mx=9)const{ double u=nu(x,i-1); V4 q=x; for(int j=0;j<3;j++)q[j]-=u*v[i-1][j]; double z=sqrt(dot(q,q)); if(z<1e-9)return; double a0=acos(max(-1.,min(1.,-u))),a1=a0+max(-mx,min(mx,em-a0)); for(int j=0;j<4;j++)x[j]=sin(a1)/z*q[j]-(j<3?cos(a1)*v[i-1][j]:0); }
  // keep a point with type set k near its kink
  void proj(V4&x,int k)const{ int w; rbar(x,&w); if(!(k&(k-1))){ int t=__builtin_ctz(k); if(w==t)return; double r1=Rt(x,t),r2=Rt(x,w); if(r1-r2<1e-9)return; k|=1<<w; }
    int c=__builtin_popcount(k&~1); if(c==1){ int i=__builtin_ctz(k&~1); if(w!=0&&w!=i)onto(x,i,w); else { capb(x,i); rbar(x,&w); if(w!=0&&w!=i&&Rt(x,w)<R-1e-9)onto(x,i,w); } return; }
    int i=__builtin_ctz(k&~1),j=__builtin_ctz(k&~1&~(1<<i)); onto(x,i,j); if((k&1)&&TRI>0&&ov[i-1][j-1]>0)for(int r=0;r<3;r++){capb(x,i,TRI);onto(x,i,j);} }
};
struct Piece{int c,t,n; int p[12];};
struct Cx{ // the complex: NB corners, cut points (faces with pairwise different types), tets with colours
  int NB=0; vector<I4> T; vector<int> tc,ty; vector<vector<int>> cut; vector<char> h0; vector<Piece> Q; vector<int> S,TS; vector<char> act; vector<vector<int>> nb; vector<int> all[4]; int N()const{return NB+(int)cut.size();}
  void derive(){ int n=N(); S.assign(n,0);TS.assign(n,0); map<vector<int>,int> id; for(int a=0;a<NB;a++)TS[a]=1<<ty[a]; for(size_t i=0;i<cut.size();i++){id[cut[i]]=NB+i;for(int a:cut[i])TS[NB+i]|=1<<ty[a];} Q.clear();
    for(size_t t=0;t<T.size();t++){ int un=0; for(int a:T[t])un|=1<<ty[a]; for(int w=0;w<5;w++)if(un>>w&1){ Piece q{};q.c=tc[t];q.t=w;q.n=0; for(int a:T[t])if(ty[a]==w)q.p[q.n++]=a; if(un&(un-1))for(int m=1;m<16;m++)if(m&(m-1)){ vector<int> v;int ts=0;bool ok=true; for(int i=0;i<4;i++)if(m>>i&1){int a=T[t][i]; if(ts>>ty[a]&1)ok=false; ts|=1<<ty[a]; v.push_back(a);} if(!ok||!(ts>>w&1))continue; sort(v.begin(),v.end()); q.p[q.n++]=id.at(v);} for(int i=0;i<q.n;i++)S[q.p[i]]|=1<<q.c; Q.push_back(q);} }
    act.assign(n,0); for(auto&v:all)v.clear(); for(int a=0;a<n;a++){act[a]=(S[a]&(S[a]-1))||(TS[a]&(TS[a]-1))||h0[a]; if(act[a])for(int k=0;k<4;k++)if(S[a]>>k&1)all[k].push_back(a);}
    nb.assign(n,{}); for(auto&q:Q)for(int i=0;i<q.n;i++)for(int j=0;j<q.n;j++)if(i!=j){int a=q.p[i],b=q.p[j]; bool ka=TS[a]&(TS[a]-1); if((S[b]&S[a])==S[a]&&(!ka||(TS[b]&TS[a])==TS[a])&&(h0[b]>=h0[a]||!h0[a]||1))nb[a].push_back(b);} for(auto&v:nb){sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());} }
  void makecuts(const vector<V4>&X){ set<vector<int>> s; cut.clear(); for(auto&t:T){ int un=0; for(int a:t)un|=1<<ty[a]; if(!(un&(un-1)))continue; for(int m=1;m<16;m++)if(m&(m-1)){ vector<int> v;int ts=0;bool ok=true; for(int i=0;i<4;i++)if(m>>i&1){int a=t[i]; if(ts>>ty[a]&1)ok=false; ts|=1<<ty[a]; v.push_back(a);} if(!ok)continue; sort(v.begin(),v.end()); if(s.insert(v).second)cut.push_back(v);} } h0.resize(NB); for(auto&v:cut){bool z=true;for(int a:v)z=z&&h0[a];h0.push_back(z);} }
};
/* base complex */
static void base600(int n,vector<V4>&X,vector<I4>&Tt){ X.clear();Tt.clear(); vector<V4> v; double g=(1+sqrt(5.))/2; for(int i=0;i<4;i++)for(int s=-1;s<=1;s+=2){V4 a{0,0,0,0};a[i]=s;v.push_back(a);} for(int m=0;m<16;m++){V4 a;for(int j=0;j<4;j++)a[j]=(m>>j&1)?.5:-.5;v.push_back(a);} int pm[24][4],np=0; { int p[4]={0,1,2,3}; do{ int inv=0;for(int i=0;i<4;i++)for(int j=0;j<i;j++)inv+=p[j]>p[i]; if(inv%2==0){memcpy(pm[np++],p,16);} }while(next_permutation(p,p+4)); }
  double b[4]={g/2,.5,1/(2*g),0}; for(int q=0;q<np;q++)for(int s=0;s<8;s++){V4 a;for(int j=0;j<4;j++){double z=b[j]; if(j<3&&(s>>j&1))z=-z; a[pm[q][j]]=z;} v.push_back(a);} // 8+16+96
  int N=v.size(); vector<vector<char>> ad(N,vector<char>(N,0)); for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(i!=j&&dot(v[i],v[j])>0.8)ad[i][j]=1; vector<I4> T0; for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if(ad[i][j])for(int k=j+1;k<N;k++)if(ad[i][k]&&ad[j][k])for(int l=k+1;l<N;l++)if(ad[i][l]&&ad[j][l]&&ad[k][l])T0.push_back({i,j,k,l});
  map<array<int,8>,int> id; auto vid=[&](const I4&t,int x1,int x2,int x3){ int bc[4]={n-x1,x1-x2,x2-x3,x3}; array<int,8> k; k.fill(-1); int q=0; V4 y{0,0,0,0}; for(int i=0;i<4;i++)if(bc[i]){k[q++]=t[i];k[q++]=bc[i];for(int j=0;j<4;j++)y[j]+=bc[i]*v[t[i]][j];} auto it=id.find(k); if(it!=id.end())return it->second; nrm(y); X.push_back(y); return id[k]=(int)X.size()-1; };
  int pr[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}; for(auto&t:T0) for(int a=0;a<n;a++)for(int b2=0;b2<n;b2++)for(int c=0;c<n;c++)for(auto&p:pr){ int q[4][3]={{a,b2,c}}; bool ok=true; for(int s=0;s<3;s++){ memcpy(q[s+1],q[s],12); q[s+1][p[s]]++; } for(auto&z:q) if(!(n>=z[0]&&z[0]>=z[1]&&z[1]>=z[2]&&z[2]>=0))ok=false; if(ok){ I4 u; for(int s=0;s<4;s++)u[s]=vid(t,q[s][0],q[s][1],q[s][2]); Tt.push_back(u);} }
}

struct Base{ vector<V4> X; vector<I4> T; vector<char> h0; };
static const Base& halfBase(int n){ static map<int,Base> M; auto it=M.find(n); if(it!=M.end())return it->second; Base&B=M[n]; vector<V4> X; vector<I4> T; base600(n,X,T); double c=cos(0.31),s=sin(0.31); for(auto&x:X){double a=c*x[0]-s*x[3],b=s*x[0]+c*x[3];x[0]=a;x[3]=b;a=c*x[1]-s*x[2];b=s*x[1]+c*x[2];x[1]=a;x[2]=b;}
  for(auto&t:T){double h=0;for(int a:t)h+=X[a][3]; if(h>0)B.T.push_back(t);} vector<int> id(X.size(),-1); for(auto&t:B.T)for(int&a:t){if(id[a]<0){id[a]=B.X.size();B.X.push_back(X[a]);}a=id[a];} map<array<int,3>,int> F; for(auto&t:B.T)for(int k=0;k<4;k++){array<int,3> f;int q=0;for(int j=0;j<4;j++)if(j!=k)f[q++]=t[j];sort(f.begin(),f.end());F[f]++;} B.h0.assign(B.X.size(),0); for(auto&f:F)if(f.second==1)for(int a:f.first)B.h0[a]=1; return B; }

// compact binary form: "CXB1", n, rho, 12 contact numbers, colours and types (one byte per tet / corner), positions as 16 bit integers
static bool loadBin(FILE*f,Cx&C,vector<V4>&X,Con&K){ int n,N; double r,z[12]; if(fread(&n,4,1,f)!=1||fread(&N,4,1,f)!=1||fread(&r,8,1,f)!=1||fread(z,8,12,f)!=12)return false; const Base&B=halfBase(n); C.NB=B.X.size(); C.T=B.T; C.h0=B.h0; vector<unsigned char> c(C.T.size()),t(C.NB); if(fread(c.data(),1,c.size(),f)!=c.size()||fread(t.data(),1,t.size(),f)!=t.size())return false; C.tc.assign(c.begin(),c.end()); C.ty.assign(t.begin(),t.end()); C.makecuts(X); if(C.N()!=N)return false; vector<short> s(4*N); if(fread(s.data(),2,4*N,f)!=(size_t)4*N)return false; X.resize(N); for(int a=0;a<N;a++){for(int j=0;j<4;j++)X[a][j]=s[4*a+j]/32000.0; if(C.h0[a])X[a][3]=0; nrm(X[a]);} K.init(r,z); C.derive(); return true; }
static bool saveBin(const char*fn,const Cx&C,const vector<V4>&X,const Con&K){ int n=0; for(int k:{4,5,6,7,8,10,12})if(!n){ size_t t=0; if(k*k*k*300>(int)C.T.size()*0.9&&k*k*k*300<(int)C.T.size()*1.1){const Base&B=halfBase(k); if(B.T==C.T)n=k;} (void)t; } if(!n)return false; FILE*f=fopen(fn,"wb"); int N=C.N(); fwrite("CXB1",1,4,f); fwrite(&n,4,1,f);fwrite(&N,4,1,f);fwrite(&K.rho,8,1,f); for(auto&v:K.v)fwrite(v.data(),8,3,f); vector<unsigned char> c(C.tc.begin(),C.tc.end()),t(C.ty.begin(),C.ty.end()); fwrite(c.data(),1,c.size(),f);fwrite(t.data(),1,t.size(),f); vector<short> s(4*N); for(int a=0;a<N;a++)for(int j=0;j<4;j++)s[4*a+j]=(short)lround(X[a][j]*32000.0); fwrite(s.data(),2,4*N,f); fclose(f); return true; }
static bool loadCx(const char*fn,Cx&C,vector<V4>&X,Con&K){ FILE*f=fopen(fn,"rb"); if(!f)return false; char m[4]; bool ok=fread(m,1,4,f)==4&&!memcmp(m,"CXB1",4)&&loadBin(f,C,X,K); fclose(f); return ok; }
// carry directions from contact set A to contact set B: blended cap rotations
static void carry(vector<V4>&X,const Con&A,const Con&B,const Cx&C){ for(size_t a=0;a<X.size();a++){ V4 x=X[a],y; double W=1/(0.5*0.5); for(int j=0;j<4;j++)y[j]=W*x[j]; for(int i=0;i<NC;i++){ double c=-A.nu(x,i),an=acos(max(-1.,min(1.,c))),na=an<=A.em?an*B.em/A.em:an+(B.em-A.em)*max(0.,1-(an-A.em)/0.6); V4 q; double sn=0; for(int j=0;j<4;j++){q[j]=x[j]+(j<3?c*A.v[i][j]:0);sn+=q[j]*q[j];} sn=sqrt(sn); V4 u; for(int j=0;j<4;j++)u[j]=(sn>1e-12?q[j]/sn*sin(na):0)-(j<3?cos(na)*A.v[i][j]:0);
      const V3&p=A.v[i],&r=B.v[i]; double cr[3]={p[1]*r[2]-p[2]*r[1],p[2]*r[0]-p[0]*r[2],p[0]*r[1]-p[1]*r[0]},cc=p[0]*r[0]+p[1]*r[1]+p[2]*r[2],t1[3]={cr[1]*u[2]-cr[2]*u[1],cr[2]*u[0]-cr[0]*u[2],cr[0]*u[1]-cr[1]*u[0]},t2[3]={cr[1]*t1[2]-cr[2]*t1[1],cr[2]*t1[0]-cr[0]*t1[2],cr[0]*t1[1]-cr[1]*t1[0]}; for(int j=0;j<3;j++)u[j]+=t1[j]+t2[j]/(1+cc); double d=max(0.,an-A.em),w=1/((d+0.03)*(d+0.03)); for(int j=0;j<4;j++)y[j]+=w*u[j]; }
    nrm(y); if(C.h0[a]){y[3]=0;nrm(y);} X[a]=y; B.proj(X[a],C.TS[a]); } }
// supporting half-spaces: unit vector e per piece; type 0: e.y >= R, type i: e.(y-p_i) >= sqrt3 (1+SC)
static double SC=0.0; static const vector<double>*EXT=nullptr; // extra right-hand side per piece
struct Eval{ const Cx&C; const Con*K; int n; vector<double> rb,ka; Eval(const Cx&c):C(c),n(c.N()),rb(c.N()),ka(c.N(),1.0){}
  static V4 unit(const Con&K,const V4&x,int t){ if(!t)return x; double r=K.Rt(x,t); V4 u; for(int j=0;j<4;j++)u[j]=(r*x[j]-(j<3?K.R*K.v[t-1][j]:0))/S3; return u; }
  void kappa(const Con&Kc,const vector<V4>&X,const vector<V4>&e){ K=&Kc; for(int a=0;a<n;a++){rb[a]=K->rbar(X[a]);ka[a]=1.0;} double off[5]; for(size_t q=0;q<C.Q.size();q++){ const Piece&p=C.Q[q]; const V4&g=e[q]; double h=p.t==0?K->R:S3*(1+SC)+K->R*(g[0]*K->v[p.t-1][0]+g[1]*K->v[p.t-1][1]+g[2]*K->v[p.t-1][2]); if(EXT)h+=(*EXT)[q]; for(int i=0;i<p.n;i++){int a=p.p[i];double d=dot(g,X[a]); double z=d>0.05?h/(d*rb[a]):20; if(z>ka[a])ka[a]=z;} } (void)off; }
};
// weighted minimal enclosing ball direction of unit vectors
static V4 meb(const V4*u,const double*w,int n,int its){ V4 c{0,0,0,0},bc; for(int i=0;i<n;i++)for(int j=0;j<4;j++)c[j]+=u[i][j]/n; bc=c; double bf=1e9; for(int r=1;r<=its;r++){ int wi=0;double fm=-1e9; for(int i=0;i<n;i++){double d=0;for(int j=0;j<4;j++)d+=(u[i][j]-c[j])*(u[i][j]-c[j]); d-=w[i]; if(d>fm){fm=d;wi=i;}} if(fm<bf){bf=fm;bc=c;} for(int j=0;j<4;j++)c[j]+=(u[wi][j]-c[j])/(r+2.0); } nrm(bc); return bc; }
struct Pts{ vector<float> x[4]; int n; void get(const vector<int>&ls,const vector<V4>&X,const vector<double>&rb,const vector<double>&ka){ n=ls.size(); for(auto&v:x)v.resize(n); for(int i=0;i<n;i++){int a=ls[i];double r=rb[a]*ka[a];for(int j=0;j<4;j++)x[j][i]=r*X[a][j];} } };
// squared distances of point i to points 0..j1-1 ; symmetric colours use h+h'
static inline float rowd(const Pts&p,int i,int j1,float s,float*e){ float a=p.x[0][i],b=p.x[1][i],c=p.x[2][i],d=s*p.x[3][i],m=0; const float*x0=p.x[0].data(),*x1=p.x[1].data(),*x2=p.x[2].data(),*x3=p.x[3].data(); for(int j=0;j<j1;j++){float z=(a-x0[j])*(a-x0[j])+(b-x1[j])*(b-x1[j])+(c-x2[j])*(c-x2[j])+(d-x3[j])*(d-x3[j]); e[j]=z; m=m>z?m:z;} return m; }
static double Tof(const Cx&C,const vector<V4>&X,const Eval&E,double*per=nullptr,vector<double>*mx=nullptr){ double D=0; vector<float> e; if(mx)mx->assign(C.N(),0); for(int k=0;k<4;k++){ Pts p; p.get(C.all[k],X,E.rb,E.ka); e.resize(p.n+1); double dk=0; for(int i=0;i<p.n;i++){ float m=rowd(p,i,mx?p.n:i+1,k<3?-1.f:1.f,e.data()); if(mx)(*mx)[C.all[k][i]]=max((*mx)[C.all[k][i]],(double)m); dk=max(dk,(double)m);} if(per)per[k]=sqrt(dk/3); D=max(D,dk);} return sqrt(D/3); }
static void smooth(const Cx&C,const Con&K,vector<V4>&X,double ft,double fn,bool pr=true){ int N=C.N(); vector<V4> X2=X; for(int a=0;a<N;a++){ if(C.nb[a].size()<2)continue; V4 c{0,0,0,0}; for(int b:C.nb[a])for(int j=0;j<4;j++)c[j]+=X[b][j]; double q=1.0/C.nb[a].size(); V4 d; for(int j=0;j<4;j++)d[j]=c[j]*q-X[a][j]; bool sb=C.S[a]&(C.S[a]-1); if(!sb){for(int j=0;j<4;j++)X2[a][j]+=0.5*d[j];}
    else { double M[4][4]={{0}}; for(int b:C.nb[a]){V4 e;for(int j=0;j<4;j++)e[j]=X[b][j]-X[a][j]; double t=dot(e,X[a]); for(int j=0;j<4;j++)e[j]-=t*X[a][j]; for(int i=0;i<4;i++)for(int j=0;j<4;j++)M[i][j]+=e[i]*e[j];} int dim=max(0,3-(__builtin_popcount(C.S[a])-1)-(__builtin_popcount(C.TS[a])-1)); double t=dot(d,X[a]); for(int j=0;j<4;j++)d[j]-=t*X[a][j]; V4 dt{0,0,0,0}; for(int r=0;r<dim&&r<2;r++){ V4 v=r?V4{.3,-.5,.7,.2}:V4{.5,.4,-.3,.6}; double la=0; for(int it=0;it<12;it++){ V4 w; for(int i=0;i<4;i++){w[i]=0;for(int j=0;j<4;j++)w[i]+=M[i][j]*v[j];} la=sqrt(dot(w,w)); if(la<1e-14)break; for(int i=0;i<4;i++)v[i]=w[i]/la; } double z=dot(d,v); for(int i=0;i<4;i++){dt[i]+=z*v[i]; for(int j=0;j<4;j++)M[i][j]-=la*v[i]*v[j];} }
      for(int j=0;j<4;j++)X2[a][j]+=ft*dt[j]+fn*(d[j]-dt[j]); }
    if(C.h0[a])X2[a][3]=0; else if(X2[a][3]<0)X2[a][3]=0; nrm(X2[a]); } X.swap(X2); if(pr)for(int a=0;a<N;a++)if(C.act[a]||1)K.proj(X[a],C.TS[a]); for(int a=0;a<N;a++)if(C.h0[a]&&X[a][3]!=0){X[a][3]=0;nrm(X[a]);} }
struct Opt{ int iters; double gam,gam1,lr,mt,mu; int sup; double goal; }; // sup: iterations between new half-spaces (0 = fixed)
static void slackw(const vector<double>&mx,const Cx&C,vector<double>&sl,double T,double damp){ for(int a=0;a<C.N();a++){double t=C.act[a]?T-sqrt(mx[a]/3)-0.0005:0.015; sl[a]=(1-damp)*sl[a]+damp*min(0.015,max(0.,t));} }
static void halfspaces(const Cx&C,const Con&K,const vector<V4>&X,const vector<double>&sl,vector<V4>&e){ e.resize(C.Q.size()); for(size_t q=0;q<C.Q.size();q++){ const Piece&p=C.Q[q]; V4 u[12];double w[12]; for(int i=0;i<p.n;i++){u[i]=Eval::unit(K,X[p.p[i]],p.t);w[i]=2*sl[p.p[i]];} e[q]=meb(u,w,p.n,40);} }
// descent on (1/g) log sum exp(g d^2) over same-colour pairs; returns best T
static double optimise(const Cx&C,const Con&K,vector<V4>&X,vector<V4>&e,vector<double>&sl,const Opt&o,bool verb){ int N=C.N(); Eval E(C); vector<V4> m1(N,V4{0,0,0,0}),G(N),Y(N); vector<double> m2(N,0),mx; double best=9; vector<V4> bX=X,be=e; vector<double> bs=sl; vector<array<int,2>> cand[4]; vector<float> er; double t0=now();
  for(int it=1;it<=o.iters;it++){ double fr=(double)it/o.iters,ga=o.gam*pow(o.gam1/o.gam,min(1.0,fr/0.8)),z=fr<0.5?1:pow(0.03,(fr-0.5)/0.5),l=o.lr*z;
    if(it%10==1){ if(o.sup&&it%o.sup==1){ if(it>1||e.empty()){ if(!e.empty()){E.kappa(K,X,e); double T=Tof(C,X,E,nullptr,&mx); slackw(mx,C,sl,T,0.5);} halfspaces(C,K,X,sl,e);} } E.kappa(K,X,e); double T=Tof(C,X,E); if(T<best){best=T;bX=X;be=e;bs=sl;} if(verb&&it%100==1)printf("  it %d T=%.4f best %.4f %.1fs\n",it,T,best,now()-t0); if(best<o.goal)break; double dref=3*T*T; float th=dref-min(0.35,0.04+12/ga); for(int k=0;k<4;k++){ cand[k].clear(); Pts p; p.get(C.all[k],X,E.rb,E.ka); er.resize(p.n+1); for(int i=0;i<p.n;i++){ float m=rowd(p,i,i+1,k<3?-1.f:1.f,er.data()); if(m>th)for(int j=0;j<=i;j++)if(er[j]>th)cand[k].push_back({C.all[k][i],C.all[k][j]}); } } }
    for(int a=0;a<N;a++)if(C.act[a]){E.rb[a]=K.rbar(X[a]);for(int j=0;j<4;j++)Y[a][j]=E.rb[a]*E.ka[a]*X[a][j];} double dm=0; vector<vector<float>> dv(4); for(int k=0;k<4;k++){ dv[k].resize(cand[k].size()); double s=k<3?-1:1; for(size_t c=0;c<cand[k].size();c++){ const V4&p=Y[cand[k][c][0]],&q=Y[cand[k][c][1]]; double d=(p[0]-q[0])*(p[0]-q[0])+(p[1]-q[1])*(p[1]-q[1])+(p[2]-q[2])*(p[2]-q[2])+(p[3]-s*q[3])*(p[3]-s*q[3]); dv[k][c]=d; dm=max(dm,d);} }
    for(auto&g:G)g={0,0,0,0}; double Z=0; for(int k=0;k<4;k++){ double s=k<3?-1:1; for(size_t c=0;c<cand[k].size();c++){ double y=ga*(dv[k][c]-dm); if(y<-12)continue; double w=exp(y); Z+=w; int a=cand[k][c][0],b=cand[k][c][1]; const V4&p=Y[a],&q=Y[b]; for(int j=0;j<3;j++){double d=w*(p[j]-q[j]);G[a][j]+=d;G[b][j]-=d;} double d=w*(p[3]-s*q[3]); G[a][3]+=d; G[b][3]-=s*d; } }
    for(int a=0;a<N;a++){ if(!C.act[a])continue; V4 y=X[a],g; int w; double r=K.rbar(y,&w),Gn=dot(G[a],y),gn=0; V4 dr{0,0,0,0}; if(w>0){ double u=K.nu(y,w-1),c=K.R+K.rho*u/sqrt(K.rho*u*u+3-K.rho); for(int j=0;j<3;j++)dr[j]=c*K.v[w-1][j]; } for(int j=0;j<4;j++)g[j]=(r*G[a][j]+Gn*dr[j])/Z; double t=dot(g,y); for(int j=0;j<4;j++)g[j]-=t*y[j]; if(C.h0[a])g[3]=0; gn=dot(g,g); for(int j=0;j<4;j++)m1[a][j]=0.9*m1[a][j]+0.1*g[j]; m2[a]=0.98*m2[a]+0.02*gn; double s=l/(sqrt(m2[a])+1e-7); for(int j=0;j<4;j++)y[j]-=s*m1[a][j]; if(C.h0[a]||y[3]<0)y[3]=0; nrm(y); K.proj(y,C.TS[a]); X[a]=y; }
    smooth(C,K,X,o.mt*z,o.mu*z); }
  { if(o.sup)halfspaces(C,K,X,sl,e); E.kappa(K,X,e); double T=Tof(C,X,E); if(T<best){best=T;bX=X;be=e;bs=sl;} } X=bX;e=be;sl=bs; return best; }
