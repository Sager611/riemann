// Separated rational shapes. All squared distances in units 1/1000.
// Sort the four edges incident to a vertex of minimum row sum; restore
// full labels with multiplicity accounting for degree ties.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>

using Int=std::int64_t;
using Wide=__int128;
using Row=std::array<Int,4>;
using Matrix=std::array<Row,4>;
constexpr Int factorial[6]={1,1,2,6,24,120};
constexpr int step=41,largest=967;

Int minor3(const Row& u,const Row& v,const Row& w,int i,int j,int k){
    return u[i]*(v[j]*w[k]-w[j]*v[k])-u[j]*(v[i]*w[k]-w[i]*v[k])+u[k]*(v[i]*w[j]-w[i]*v[j]);
}

Row cofactor(const Row& v,const Row& w,const Row& u){
    return {minor3(v,w,u,1,2,3),-minor3(v,w,u,0,2,3),minor3(v,w,u,0,1,3),-minor3(v,w,u,0,1,2)};
}

Int dot(const Row& x,const Row& y){
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]+x[3]*y[3];
}

int weight_bin(const Row& b, int p,int q,int r,int s,int t,int u){
    const auto [a,c,d,e]=b;
    const Matrix m={Row{2*a,a+c-p,a+d-q,a+e-r},
                    Row{a+c-p,2*c,c+d-s,c+e-t},
                    Row{a+d-q,c+d-s,2*d,d+e-u},
                    Row{a+e-r,c+e-t,d+e-u,2*e}};
    const Row w=cofactor(m[0],m[1],m[2]);
    if(w[3]>=0 || m[0][0]*m[1][1]<=m[0][1]*m[0][1])return -1;
    const Int den=-dot(w,m[3]);
    if(den<=0)return -1;
    const Row nums={dot(cofactor(m[1],m[2],m[3]),b),
                    -dot(cofactor(m[0],m[2],m[3]),b),
                    dot(cofactor(m[0],m[1],m[3]),b),-dot(w,b)};
    Int low=den-nums[0]-nums[1]-nums[2]-nums[3];
    for(Int x:nums)low=std::min(low,x);
    if(low<=0)return -1;
    const Int ss=dot(nums,b);
    // r=ss/(2000*den)
    if(Wide(100000)*ss<=Wide(30922)*2000*den||Wide(10000)*ss>=Wide(3659)*2000*den)return -1;
    return int(100*low/den);
}

int main(int argc,char** argv){
    const int n=argc==2 ? std::stoi(argv[1]):8;
    if(n<2 || n>16)return 1;
    std::array<Int,21> good{};
    Int total=0;
    const int first=largest-(n-1)*step;
    for(int a=first;a<=largest;a+=step)
    for(int b=a;b<=largest;b+=step)
    for(int c=b;c<=largest;c+=step)
    for(int d=c;d<=largest;d+=step){
        const Row y={a,b,c,d};
        int mult=24;
        for(int i=0,j=0;i<4;i=j){
            for(j=i+1;j<4 && y[i]==y[j];++j){}
            mult/=int(factorial[j-i]);
        }
        const int center=a+b+c+d;
        for(int p=first;p<=largest;p+=step)
        for(int q=first;q<=largest;q+=step)
        for(int r=first;r<=largest;r+=step){
            const int d1=a+p+q+r;
            if(d1<center)continue;
            for(int s=first;s<=largest;s+=step)
            for(int t=first;t<=largest;t+=step){
                const int d2=b+p+s+t;
                if(d2<center)continue;
                for(int u=first;u<=largest;u+=step){
                    const int d3=c+q+s+u,d4=d+r+t+u;
                    if(d3<center || d4<center)continue;
                    const int ties=1+(d1==center)+(d2==center)+(d3==center)+(d4==center);
                    const int count=mult*(60/ties);
                    total+=count;
                    const int z=weight_bin(y,p,q,r,s,t,u);
                    if(z>=0)good[z]+=count;
                }
            }
        }
    }
    Int goal=12;
    for(int i=0;i<10;++i)goal*=n;
    if(goal!=total)return 2;
    Int sum=0;
    for(int j=20;j>=0;--j){
        sum+=good[j];
        if(sum%12)return 3;
        std::cout<<j<<" "<<sum/12<<" "<<(sum+1439)/1440<<"\n";
    }
}
