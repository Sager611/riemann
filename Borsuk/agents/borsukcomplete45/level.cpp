// Finite experiment: multilevel transfer, exact count by bounding boxes, local induced tabu.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
using namespace std;
using P=array<double,4>;
using C=array<int,5>;
using U=uint64_t;
constexpr double pi=3.14159265358979323846;
double sq(double x){return x*x;}
double dist(const P&a,const P&b){
  return sq(a[0]-b[0])+sq(a[1]-b[1])+sq(a[2]-b[2])+sq(a[3]-b[3]);
}
P unit(P a){double l=sqrt(dist(a,P{}));for(double& x:a)x/=l;return a;}
struct Node{P L,H; C c; int lo,hi,left,right;};
struct Tree{
  const vector<P>& x;
  const vector<int>& col;
  vector<int> p;
  vector<Node> nodes;
  Tree(const vector<P>& a,const vector<int>& b,int n):x(a),col(b),p(n){
    iota(p.begin(),p.end(),0);build(0,n);
  }
  int build(int l,int h){
    int id=int(nodes.size());
    nodes.push_back({});
    Node q={x[p[l]],x[p[l]],{},l,h,-1,-1};
    for(int i=l;i<h;i++){
      q.c[col[p[i]]]++;
      for(int k=0;k<4;k++){
        q.L[k]=min(q.L[k],x[p[i]][k]);q.H[k]=max(q.H[k],x[p[i]][k]);
      }
    }
    if(h-l>24){
      int axis=0;
      for(int k=1;k<4;k++)if(q.H[k]-q.L[k]>q.H[axis]-q.L[axis])axis=k;
      int mid=(l+h)/2;
      nth_element(p.begin()+l,p.begin()+mid,p.begin()+h,[&](int i,int j){return x[i][axis]<x[j][axis];});
      q.left=build(l,mid);q.right=build(mid,h);
    }
    nodes[id]=q;return id;
  }
  double mn(const P& y,int id) const{
    const Node& n=nodes[id];double m=0;
    for(int j=0;j<4;j++)m+=sq(max(0.,max(y[j]-n.H[j],n.L[j]-y[j])));
    return m;
  }
  void nearest(const P& y,int id,double &d,int &k)const{
    const Node& n=nodes[id];
    if(n.left<0){
      for(int i=n.lo;i<n.hi;i++){
        double t=dist(x[p[i]],y);if(t<d){d=t;k=col[p[i]];}
      }
      return;
    }
    int a=n.left,b=n.right;double da=mn(y,a),db=mn(y,b);
    if(db<da){swap(a,b);swap(da,db);}
    if(da<d)nearest(y,a,d,k);
    if(db<d)nearest(y,b,d,k);
  }
  void count(const P& y,int id,double t,C& c)const{
    const Node &n=nodes[id];
    double a=0;
    for(int j=0;j<4;j++)a+=max(sq(y[j]-n.L[j]),sq(y[j]-n.H[j]));
    if(a<t)return;
    if(n.left<0){
      for(int i=n.lo;i<n.hi;i++)if(dist(x[p[i]],y)>=t)c[col[p[i]]]++;
    }else if(mn(y,id)>=t){
      for(int k=0;k<5;k++)c[k]+=n.c[k];
    }else{
      count(y,n.left,t,c);count(y,n.right,t,c);
    }
  }
};
int main(int argc,char **v){
  // sample n seed T iters input output init rho phase subset
  if(argc!=12)return 1;
  int N=atoi(v[2]),iters=atoi(v[5]),maxset=atoi(v[11]);
  double T=atof(v[4]),t=3*T*T-1e-11;
  if(N<=0||N>200000||maxset>33000||maxset<1)return 2;
  mt19937 gen(atoi(v[3]));
  vector<P>X(N),Y(N);
  ifstream pts(v[1]);
  for(int i=0;i<N;i++){for(double&d:X[i])if(!(pts>>d))return 3;Y[i]=unit(X[i]);}
  vector<int> col(N);
  double phase=atof(v[10]);
  double rot=getenv("ROT")?atof(getenv("ROT"))*pi/180:0;
  if(rot!=0)for(P& p:Y){
    double a=p[0],b=p[1];p[0]=cos(rot)*a-sin(rot)*b;p[1]=sin(rot)*a+cos(rot)*b;
  }
 for(int i=0;i<N;i++){
    auto [x,y,a,b]=X[i];
    if(rot!=0){double h=x*cos(rot)-y*sin(rot);y=x*sin(rot)+y*cos(rot);x=h;}
    double z=phase*pi/180,u=a*cos(z)+b*sin(z),w=b*cos(z)-a*sin(z);
    double l=(1-x+sqrt(3.)*y)/3,r=(1-x-sqrt(3.)*y)/3;
    double f[5]={l-u,l+u,r+w,1.4*(1+2*x)/3,r-w};
    col[i]=int(max_element(f,f+5)-f);
  }
  int old=0;
  if(string(v[6])!="-"){
    ifstream f(v[6]);string labels;
    if(!(f>>labels)||labels.size()>size_t(N))return 4;
    old=int(labels.size());
    for(int i=0;i<old;i++){col[i]=labels[i]-'0';if(col[i]<0||col[i]>4)return 4;}
    if(getenv("TRANSFER")){
      ifstream f0(getenv("TRANSFER"));vector<P> prev(old);
      for(P& p:prev){for(double& d:p)if(!(f0>>d))return 10;p=unit(p);}
      const vector<int> copy=col;
      Tree prior(prev,copy,old);
      for(int i=0;i<N;i++){double d=10;prior.nearest(Y[i],0,d,col[i]);}
    }else if(old<N){
      Tree tree(Y,col,old);
      for(int i=old;i<N;i++){
        double d=10;int c=0;
        tree.nearest(Y[i],0,d,c);col[i]=c;
      }
    }
  }
  Tree tree(X,col,N);
  vector<C> all(N);
  vector<int> list;
  vector<pair<int,int>> ranked;
  int64_t total=0;
  for(int i=0;i<N;i++){
    tree.count(X[i],0,t,all[i]);
    total+=all[i][col[i]];
    int a=N;
    for(int j=0;j<5;j++)if(j!=col[i])a=min(a,all[i][j]);
    if(all[i][col[i]])list.push_back(i);else ranked.push_back({a,i});
  }
  if(total%2)return 5;
  if(total/2>1000000000||int(list.size())>maxset)return 6;
  int low=int(total/2),initial=low;
  if(low&&iters){
    sort(ranked.begin(),ranked.end());
    for(auto e:ranked)if(int(list.size())<maxset&&e.first<=max(24,N/300))list.push_back(e.second);
    int m=int(list.size()),len=(m+63)/64;
    vector<U> G(m*len);
    vector<C> cnt(m),ban(m);
    vector<int> pos(m,-1),active,win=col;
    for(int i=0;i<m;i++){
      cnt[i]=all[list[i]];
      const P& x=X[list[i]];
      for(int j=0;j<i;j++)if(dist(x,X[list[j]])>=t){
        G[i*len+j/64]|=U(1)<<(j%64);G[j*len+i/64]|=U(1)<<(i%64);
      }
    }
    auto visit=[&](int i){
      if(cnt[i][col[list[i]]]){
        if(pos[i]<0){pos[i]=int(active.size());active.push_back(i);}
      }else if(pos[i]>=0){
        int j=active.back();pos[j]=pos[i];active[pos[i]]=j;pos[i]=-1;active.pop_back();
      }
    };
    for(int i=0;i<m;i++)visit(i);
    int score=low;
    for(int it=0;it<iters&&low;it++){
      if(it>0&&it%(iters/3+1)==0){
        col=win;score=low;fill(ban.begin(),ban.end(),C{});
        Tree restart(X,col,N);
        for(int i=0;i<m;i++){
          cnt[i].fill(0);restart.count(X[list[i]],0,t,cnt[i]);visit(i);
        }
      }
      int a=-1,d=N+1,c=0,ties=0,s=int(active.size());
      if(!s)return 7;
      for(int j=0;j<min(s,350);j++){
        int i=active[s<=350?j:int(gen()%s)],cur=col[list[i]];
        for(int l=0;l<5;l++)if(l!=cur){
          int e=cnt[i][l]-cnt[i][cur];
          if(ban[i][l]>it&&score+e>=low)continue;
          if(e<d){d=e;c=l;a=i;ties=1;}
          else if(e==d&&gen()%++ties==0){a=i;c=l;}
        }
      }
      if(a<0)continue;
      int prev=col[list[a]];ban[a][prev]=it+8+int(gen()%15)+s/8;col[list[a]]=c;
      score+=d;visit(a);
      for(int j=0;j<len;j++)for(U bits=G[a*len+j];bits;bits&=bits-1){
        int b=64*j+__builtin_ctzll(bits);
        int p=--cnt[b][prev],q=++cnt[b][c];
        if((p==0&&col[list[b]]==prev)||(q==1&&col[list[b]]==c))visit(b);
      }
      if(score<low){low=score;win=col;}
    }
    col=win;
  }
  if(!low){
    Tree verify(X,col,N);
    for(int i=0;i<N;i++){C c{};verify.count(X[i],0,t,c);if(c[col[i]])return 8;}
  }
  ofstream out(v[7]);
  for(auto j:col)out<<j;
  out<<'\n';
  printf("%d %.6f init=%d active=%d gap=%d\n",N,T,initial,int(list.size()),low);
  return 0;
}
