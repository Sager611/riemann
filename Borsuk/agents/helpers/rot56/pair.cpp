// Generalized power-ball exchange, adapted from borsukweight4/pair.cpp.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <utility>
constexpr int D=N_DIM;
using V=std::array<double,D>;
static V sub(const V& a,const V& b){
    V t{}; for(int k=0;k<D;++k)t[k]=a[k]-b[k]; return t;
}
static V add(const V& a,const V& b){
    V t{}; for(int k=0;k<D;++k)t[k]=a[k]+b[k]; return t;
}
static V mul(const V& a,double b){
    V t{}; for(int k=0;k<D;++k)t[k]=a[k]*b; return t;
}
static double dot(const V& a,const V& b){
    double t=0; for(int k=0;k<D;++k)t+=a[k]*b[k]; return t;
}
struct Row{
    V p{};
    double z=0;
    double val(const V& x)const{V t=sub(x,p);return dot(t,t)+z;}
};
using Set=std::array<Row,D+2>;
struct Ball{
    V x{};
    double r=-10;
    int count=0;
    Set rows{};
    bool build(const Set& a,int len,unsigned mask){
        int n=std::popcount(mask);
        if(n>D+1||!n)return false;
        int k=0;
        for(int i=0;i<len;++i)if(mask&(1u<<i))rows[k++]=a[i];
        count=n;
        x=rows[0].p;
        if(n>1){
            k=n-1;
            std::array<V,D> d{};
            std::array<std::array<double,D+1>,D> m{};
            for(int i=0;i<k;++i)d[i]=sub(rows[i+1].p,x);
            for(int i=0;i<k;++i){
                for(int j=0;j<k;++j)m[i][j]=dot(d[i],d[j]);
                m[i][k]=.5*(m[i][i]+rows[i+1].z-rows[0].z);
            }
            for(int i=0;i<k;++i){
                int pos=i;
                for(int j=i+1;j<k;++j)if(std::abs(m[j][i])>std::abs(m[pos][i]))pos=j;
                std::swap(m[i],m[pos]);
                double base=m[i][i];
                if(std::abs(base)<1e-14)return false;
                for(int j=i+1;j<=k;++j)m[i][j]/=base;
                for(int j=0;j<k;++j)if(j!=i)for(int l=i+1;l<=k;++l)m[j][l]-=m[j][i]*m[i][l];
            }
            double rem=1;
            for(int i=0;i<k;++i){
                if(m[i][k]<-1e-9)return false;
                rem-=m[i][k];
                x=add(x,mul(d[i],m[i][k]));
            }
            if(rem< -1e-9)return false;
        }
        r=rows[0].val(x);
        for(int i=0;i<len;++i)if(a[i].val(x)>r+2e-13)return false;
        return true;
    }
    bool insert(const Row& u){
        Set temp=rows;
        int len=count+1;
        temp[count]=u;
        unsigned full=(1u<<len)-1;
        for(unsigned mask=full;mask>full/2;--mask)if(build(temp,len,mask))return true;
        return false;
    }
};
static std::pair<Row,double> far(const V* x,int n,const V& d,const V& m,double r){
    Row hit{dot(m,d)>0?mul(d,-1):d,1-r};
    double dist=hit.val(m), d2=dot(d,d);
    for(int i=0;i<n;++i){
        V t=sub(m,x[i]);
        double z=dot(t,d),v=dot(t,t)+d2+2*std::abs(z);
        if(v>dist){
            dist=v;
            hit={z>0?sub(x[i],d):add(x[i],d),0};
        }
    }
    return {hit,dist};
}
extern "C" int extend(int n,V* x,int size,const V* normal,double r,double* resid,int* successes){
    int seen=0;
    for(int j=0;j<size;++j){
        V d=mul(normal[j],.5);
        Ball s;
        double best=std::numeric_limits<double>::infinity();
        for(int i=0;i<150;++i){
            auto [u,z]=far(x,n,d,s.x,r);
            best=std::min(best,z);
            if(z<=1+3e-13){
                x[n++]=add(s.x,d);x[n++]=sub(s.x,d);
                ++seen;
                break;
            }
            if(z<s.r+5e-13||!s.insert(u))break;
        }
        resid[j]=best-1;
        successes[j]=seen;
    }
    return n;
}
