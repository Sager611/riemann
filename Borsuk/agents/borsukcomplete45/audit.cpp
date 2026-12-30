// Independent lattice checks of finite diameter and saturation, in diameter-one units.
#include <array>
#include <vector>
#include <iostream>
#include <cstdint>
#include <algorithm>
#include <string>
using I=std::int64_t;
using Point=std::array<I,4>;
constexpr I M=10000000;
static I distance(const Point& a,const Point& b){
    I q=0;
    for(int j=0;j<4;j++){I t=a[j]-b[j]; q+=t*t;}
    return q;
}
int main(){
    int n=0;
    I radius=0;
    if(!(std::cin>>n>>radius)||n<4||n>32000||radius<5000000||radius>6400000)return 1;
    std::vector<Point> pts(n);
    std::vector<I> far(n,0);
    for(auto& row:pts)for(I& x:row)if(!(std::cin>>x)||x< -M||x>M)return 2;
    I diam=0,least=M*M;
    int rim=0;
    for(int i=0;i<n;++i){
        for(int j=0;j<i;++j){
            I q=distance(pts[i],pts[j]);
            if(q>M*M)return 3;
            far[i]=std::max(far[i],q);
            far[j]=std::max(far[j],q);
        }
    }
    for(int i=0;i<n;++i){
        I norm=distance(pts[i],Point{});
        if(norm>radius*radius)return 4;
        if(norm>=(radius-50)*(radius-50)){++rim;}
        else if(far[i]<(M-50)*(M-50))return 5;
        diam=std::max(diam,far[i]);
        least=std::min(least,far[i]);
    }
    std::cout<<n<<" "<<rim<<" "<<diam<<" "<<least<<"\n";
}
