// Minimum power radius by constraint exchange in dimension four.
// All calculations are numerical. Output residuals are checked separately.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <utility>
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
    bool build(const Set& a,int len,int mask){
        int n=std::popcount(unsigned(mask));
        if(n>5 || !n)return false;
        int k=0;
        for(int i=0;i<len;i++)if(mask&(1<<i))rows[k++]=a[i];
        count=n;
        x=rows[0].p;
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
                x=add(x,mul(d[i],m[i][k]));
            }
            if(rem< -1e-9)return false;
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
extern "C" int complete(int n,V* x,int size,const V* normal,double R2,double* loss){
    bool five=R2<0;
    if(five)R2=-R2;
    int failed=0;
    for(int j=0;j<size;j++){
        V d=mul(normal[j],.5);
        Ball s;
        loss[j]=1e6;
        for(int i=0;i<150;i++){
            auto [u,z]=far(x,n,d,s.x,R2,five);
            if(z<loss[j]){
                loss[j]=z;
                x[n]=add(s.x,d);x[n+1]=sub(s.x,d);
            }
            if(z<=1+3e-13||z<s.r+5e-13||!s.insert(u))break;
        }
        if(loss[j]>1+1e-10)return -1-j;
        failed+=loss[j]>1+1e-11;
        n+=2;
    }
    return failed;
}
