// Minimum power radius by constraint exchange in dimension four.
// All calculations are numerical. Output residuals are checked separately.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>
using V=std::array<double,4>;
using W=std::array<double,5>;
static V sub(const V& a,const V& b) {
    V t{};
    for(int k=0;k<4;k++)t[k]=a[k]-b[k];
    return t;
}
static V add(const V& a,const V& b) {
    V t{};
    for(int k=0;k<4;k++)t[k]=a[k]+b[k];
    return t;
}
static V mul(const V& a,double b) {
    V t{};
    for(int k=0;k<4;k++)t[k]=a[k]*b;
    return t;
}
static double dot(const V& a,const V& b) {
    double d=0;
    for(int k=0;k<4;k++)d+=a[k]*b[k];
    return d;
}
static double n2(const V& a){return dot(a,a);}
struct Row{
    V p{};
    double z=0;
    double val(const V& x)const{return n2(sub(x,p))+z;}
};
using Set=std::array<Row,6>;
struct Ball{
    V x{};
    double r=-10;
    int count=0;
    Set rows{};
    W alpha{};
    bool build(const Set& a,int len,int mask){
        int n=std::popcount(unsigned(mask));
        if(n>5 || !n)return false;
        int k=0;
        for(int i=0;i<len;i++)if(mask&(1<<i))rows[k++]=a[i];
        count=n;
        x=rows[0].p;
        alpha={1,0,0,0,0};
        if(n>1){
            k=n-1;
            std::array<V,4> d{};
            std::array<W,4> m{};
            for(int i=0;i<k;i++)d[i]=sub(rows[i+1].p,x);
            for(int i=0;i<k;i++){
                for(int j=0;j<k;j++)m[i][j]=dot(d[i],d[j]);
                m[i][k]=.5*(m[i][i]+rows[i+1].z-rows[0].z);
            }
            for(int i=0;i<k;i++){
                int pos=i;
                for(int j=i+1;j<k;j++)if(std::abs(m[j][i])>std::abs(m[pos][i]))pos=j;
                std::swap(m[i],m[pos]);
                double base=m[i][i];if(std::abs(base)<1e-14)return false;
                for(int j=i+1;j<=k;j++)m[i][j]/=base;
                for(int j=0;j<k;j++)if(j!=i)for(int l=i+1;l<=k;l++)m[j][l]-=m[j][i]*m[i][l];
            }
            double rem=1;
            for(int i=0;i<k;i++){
                if(m[i][k]<-1e-9)return false;
                rem-=m[i][k];
                alpha[i+1]=m[i][k];
                x=add(x,mul(d[i],m[i][k]));
            }
            if(rem< -1e-9)return false;
            alpha[0]=rem;
        }
        r=rows[0].val(x);
        for(int i=0;i<len;i++)if(a[i].val(x)>r+2e-13)return false;
        return true;
    }
    bool insert(const Row& u){
        Set temp=rows;
        int len=count+1;
        temp[count]=u;
        int full=(1<<len)-1;
        for(int mask=full;mask>full/2;mask--)if(build(temp,len,mask))return true;
        return false;
    }
};
// Extra generator set for the five-tip construction: B(0,.45) clipped by the five tip balls.
// Each cut removes a disjoint spherical cap on |z|=.45.
static V opposite(const V* x,const V& y){
    double t=n2(y);
    V z=t>0?mul(y,-.45/std::sqrt(t)):V{};
    for(int i=0;i<5;i++){
        V p=x[i];
        if(n2(sub(z,p))<=1+2e-15)continue;
        V a=sub(p,y);
        if(n2(a)>1e-22){
            V b=add(p,mul(a,1/std::sqrt(n2(a))));
            if(n2(b)<=.45*.45)return b;
        }
        double s=std::sqrt(n2(p));
        V e=mul(p,1/s);
        double h=(.45*.45+s*s-1)/(2*s);
        V w=sub(y,mul(e,dot(e,y)));
        if(n2(w)<1e-20){
            V v={1,0,0,0};
            if(std::abs(e[0])>.8)v={0,1,0,0};
            w=sub(v,mul(e,dot(e,v)));
        }
        return sub(mul(e,h),mul(w,std::sqrt((.45*.45-h*h)/n2(w))));
    }
    return z;
}
static std::pair<Row,double> far(const V* x,int n,V d,V m,double R2,bool five){
    Row hit{};
    V h=dot(m,d)>0?mul(d,-1):d;
    hit={h,1-R2};
    double dist=hit.val(m);
    for(int i=0;i<n;i++){
        V t=sub(m,x[i]);
        double z=dot(t,d),v=n2(t)+n2(d)+2*std::abs(z);
        if(v>dist){
            dist=v;
            hit={z>0?sub(x[i],d):add(x[i],d),0};
        }
    }
    if(five)for(const auto& shift:{d,mul(d,-1)}){
        V z=add(m,shift),y=opposite(x,z);
        double t=n2(sub(z,y));
        if(t>dist){hit={sub(y,shift),0};dist=t;}
    }
    return {hit,dist};
}
// Exact-in-real-arithmetic farthest searches in a static prefix, plus a short tail.
struct Node{
    V lo{},hi{};
    double rr=0;
    int a=0,b=0,left=-1,right=-1;
};
struct Index{
    const V* x;
    std::vector<int> order;
    std::vector<Node> tree;
    explicit Index(const V* p):x(p){}
    int size()const{return static_cast<int>(order.size());}
    int build(int from,int to){
        Node s;
        s.a=from;s.b=to;
        s.lo=x[order[from]];s.hi=s.lo;
        for(int i=from;i<to;i++){
            const V& p=x[order[i]];
            s.rr=std::max(s.rr,n2(p));
            for(int j=0;j<4;j++){
                s.lo[j]=std::min(s.lo[j],p[j]);s.hi[j]=std::max(s.hi[j],p[j]);
            }
        }
        int id=static_cast<int>(tree.size());tree.push_back(s);
        if(to-from>12){
            int k=0;
            for(int j=1;j<4;j++)if(s.hi[j]-s.lo[j]>s.hi[k]-s.lo[k])k=j;
            int mid=(to+from)/2;
            std::nth_element(order.begin()+from,order.begin()+mid,order.begin()+to,
                             [this,k](int i,int j){return x[i][k]<x[j][k];});
            int l=build(from,mid),r=build(mid,to);
            tree[id].left=l;tree[id].right=r;
        }
        return id;
    }
    void reset(int n){
        order.resize(n);tree.clear();
        std::iota(order.begin(),order.end(),0);
        if(n)build(0,n);
    }
    static double bound(const Node& s,const V& y,double yy){
        double w=0,t=0;
        for(int j=0;j<4;j++){
            double a=std::max(std::abs(y[j]-s.lo[j]),std::abs(y[j]-s.hi[j]));
            w+=a*a;
            t+=std::min(y[j]*s.lo[j],y[j]*s.hi[j]);
        }
        return std::min(w,yy+s.rr-2*t)+2e-14;
    }
    void visit(int id,const V& y,double yy,double& best,int& hit,double ub)const{
        if(ub<best)return;
        const Node& s=tree[id];
        if(s.left<0){
            for(int i=s.a;i<s.b;i++){
                double w=n2(sub(x[order[i]],y));
                if(w>best){best=w;hit=order[i];}
            }
        }else{
            double a=bound(tree[s.left],y,yy),b=bound(tree[s.right],y,yy);
            if(a>b){visit(s.left,y,yy,best,hit,a);visit(s.right,y,yy,best,hit,b);}
            else{visit(s.right,y,yy,best,hit,b);visit(s.left,y,yy,best,hit,a);}
        }
    }
    std::pair<Row,double> search(int n,V d,V m,double R2)const{
        V h=dot(m,d)>0?mul(d,-1):d;
        Row row={h,1-R2};
        double best=row.val(m);
        for(const auto& off:{d,mul(d,-1)}){
            V y=add(m,off);
            int k=-1;
            double yy=n2(y);
            if(!tree.empty())visit(0,y,yy,best,k,bound(tree[0],y,yy));
            for(int i=size();i<n;i++){
                double a=n2(sub(x[i],y));
                if(a>best){best=a;k=i;}
            }
            if(k>=0)row={sub(x[k],off),0};
        }
        return {row,best};
    }
};
// Optional fixed angular steering of a feasible midpoint inside its lens.
static double room(V a,V dir,double r2){
    double t=dot(a,dir), c=r2-n2(a);
    if(c<=0&&t>=0)return 0;
    return std::max(0.,std::sqrt(std::max(0.,t*t+c))-t);
}
static int run(int n,V* x,int size,const V* normal,double R2,double* loss,
        const V* steer,double fraction,bool fast=false){
    Index idx(x);
    bool five=R2<0;
    if(five)R2=-R2;
    int failed=0;
    for(int j=0;j<size;j++){
        if(fast&&n>=1024&&(idx.size()==0||n-idx.size()>=512))idx.reset(n);
        V d=mul(normal[j],.5);
        Ball s;
        loss[j]=1e6;
        for(int i=0;i<150;i++){
            auto [u,z]=fast?idx.search(n,d,s.x,R2):far(x,n,d,s.x,R2,five);
            if(z<loss[j]){
                loss[j]=z;
                x[n]=add(s.x,d);x[n+1]=sub(s.x,d);
            }
            if(z<=1+3e-13||z<s.r+5e-13||!s.insert(u))break;
        }
        if(loss[j]>1+1e-10)return -1-j;
        failed+=loss[j]>1+1e-11;
        if(steer){
            V t=steer[j];
            double norm=n2(t);
            if(norm>1e-18){
                t=mul(t,1/std::sqrt(norm));
                double b=std::min(room(x[n],t,R2),room(x[n+1],t,R2));
                for(int k=0;k<n && b>1e-10;k++){
                    b=std::min(b,room(sub(x[n],x[k]),t,1));
                    b=std::min(b,room(sub(x[n+1],x[k]),t,1));
                }
                V z=mul(t,fraction*b);
                x[n]=add(x[n],z); x[n+1]=add(x[n+1],z);
            }
        }
        n+=2;
    }
    return failed;
}
extern "C" int complete(int n,V* x,int size,const V* normal,double R2,double* loss){
    return run(n,x,size,normal,R2,loss,nullptr,0);
}
extern "C" int steered(int n,V* x,int size,const V* normal,double R2,double* loss,
        const V* steer,double fraction){
    return run(n,x,size,normal,R2,loss,steer,fraction);
}
extern "C" int dense(int n,V* x,int size,const V* normal,double R2,double* loss){
    return run(n,x,size,normal,R2,loss,nullptr,0,true);
}
// For each unqueried direction, enclose every eligible midpoint in a ball.
// Any convex mixture of the quadratic inequalities supplies such a ball.
static int lens_run(int n,const V* x,int size,const V* normal,double R2,V* centre,double* er,int stride){
    Index idx(x);
    if(n>=1024)idx.reset(n);
    for(int j=0;j<size;j++){
        V d=mul(normal[j],.5);
        Ball s;
        for(int i=0;i<120;i++){
            auto [u,z]=n>=1024?idx.search(n,d,s.x,R2):far(x+j*stride,n,d,s.x,R2,false);
            if(z<s.r+5e-14)break;
            Ball next=s;
            if(!next.insert(u))break;
            s=next;
        }
        if(!s.count)return -1;
        V a{};
        double total=0;
        for(int i=0;i<s.count;i++)total+=std::max(0.,s.alpha[i]);
        for(int i=0;i<s.count;i++)a=add(a,mul(s.rows[i].p,std::max(0.,s.alpha[i])/total));
        double t=0;
        for(int i=0;i<s.count;i++)t+=std::max(0.,s.alpha[i])/total*s.rows[i].val(a);
        centre[j]=a;
        er[j]=std::sqrt(std::max(0.,1-t)+2e-12);
    }
    return 0;
}
extern "C" int lenses(int n,const V* x,int size,const V* normal,double R2,V* centre,double* er){
    return lens_run(n,x,size,normal,R2,centre,er,0);
}
extern "C" int sparse_lenses(int n,const V* x,int size,const V* normal,double R2,V* centre,double* er){
    if(n>=1024)return -1;
    return lens_run(n,x,size,normal,R2,centre,er,n);
}
