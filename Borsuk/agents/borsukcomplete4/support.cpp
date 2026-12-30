// Ordered polytope cover. Only the fit uses the multilevel labels.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using I=std::int64_t;
using P=std::array<I,4>;
constexpr I S=100000000, min2=3*(S/1000*938)*(S/1000*938)-20*S;
struct Pair{int a,b;I d;};
struct Plane{P n;I h;};
static I dot(const P& x,const P& y){
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]+x[3]*y[3];
}
static P sub(const P& x,const P& y){return {x[0]-y[0],x[1]-y[1],x[2]-y[2],x[3]-y[3]};}
using List=std::vector<int>;
using Planes=std::vector<Plane>;
using Points=std::vector<P>;
static Pair far(const Points& x,const List& ids){
    Pair worst{0,0,0};
    for(size_t a=0;a<ids.size();a++){
        int i=ids[a];
        for(size_t b=0;b<a;b++){
            int j=ids[b];auto v=sub(x[i],x[j]);I d=dot(v,v);
            if(d>worst.d)worst={i,j,d};
        }
    }
    return worst;
}
static bool in(const Points& x,int i,const Plane& w){return dot(w.n,x[i])<=w.h;}
static Plane cut(const Points& x,const List& core,P n){
    I h=-10*S*S;
    for(int i:core)h=std::max(h,dot(x[i],n));
    return {n,h+16*S};
}
static I fit(const Points& x,const List& train,List& rem,Planes& output){
    List support;
    std::set_intersection(train.begin(),train.end(),rem.begin(),rem.end(),std::back_inserter(support));
    List box=rem;
    for(int step=0;step<120;step++){
        auto [i,j,d]=far(x,box);
        if(d<=min2){
            List next;
            std::set_difference(rem.begin(),rem.end(),box.begin(),box.end(),std::back_inserter(next));
            rem.swap(next);
            return d;
        }
        auto l=cut(x,support,sub(x[i],x[j])),r=cut(x,support,sub(x[j],x[i]));
        auto w=dot(x[i],l.n)-l.h>dot(x[j],r.n)-r.h?l:r;
        if(in(x,i,w)&&in(x,j,w))throw std::runtime_error("insufficient margin");
        output.push_back(w);
        box.erase(std::remove_if(box.begin(),box.end(),[&](int a){return !in(x,a,w);}),box.end());
    }
    throw std::runtime_error("too many planes");
}
int main(int argc,char** v){
    if(argc!=4)return 1;
    std::ifstream input(v[1]),labels(v[2]);
    std::ofstream out(v[3]);std::string lab;
    if(!(labels>>lab)||lab.size()!=16384)return 2;
    Points x(lab.size());List rem;
    std::array<List,5> pieces;
    for(size_t i=0;i<x.size();i++){
        for(auto& q:x[i])if(!(input>>q)||q< -S||q>S)return 3;
        pieces.at(lab[i]-'0').push_back(int(i));rem.push_back(int(i));
    }
    std::sort(pieces.begin(),pieces.end(),[](auto& a,auto& b){return a.size()>b.size();});
    I worst=0;
    for(int c=0;c<4;c++){
        Planes planes;
        worst=std::max(worst,fit(x,pieces[c],rem,planes));
        out<<planes.size()<<"\n";
        for(auto& p:planes)out<<p.n[0]<<" "<<p.n[1]<<" "<<p.n[2]<<" "<<p.n[3]<<" "<<p.h<<"\n";
        std::cout<<planes.size()<<" ";
    }
    worst=std::max(worst,far(x,rem).d);
    if(worst>min2)return 4;
    std::cout<<worst<<" "<<sqrt((worst+20*S)/3.)/S<<"\n";
    return out.good()?0:5;
}
