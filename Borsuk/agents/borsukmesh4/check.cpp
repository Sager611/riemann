// Exact proof for one six-deficit box. No floating operations.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Z=int64_t;
using Wide=__int128;
using Pt=array<Z,5>;
using Id=array<int,4>;
constexpr Z R=10000000;
constexpr Z M=10000000;
constexpr Z T=9998000;
static void check(bool valid,const char* why){
    if(!valid)throw runtime_error(why);
}
struct Input{
    ifstream in;
    explicit Input(const char* path):in(path){}
    Z get(Z a,Z b){
        Z v=0;
        check(bool(in>>v)&&v>=a&&v<=b,"range");
        return v;
    }
    int small(int a,int b){return int(get(a,b));}
    Pt read(Z bound){
        Pt x{};
        for(int i:{0,1,2,4})x[i]=get(-bound,bound);
        x[3]=-x[0]-x[1]-x[2];
        check(-bound<=x[3]&&x[3]<=bound,"derived coordinate");
        return x;
    }
};
static Z dot(const Pt& x,const Pt& y){
    Z v=0;
    for(int i=0;i<5;i++)v+=x[i]*y[i];
    return v;
}
static Pt sub(Pt a,const Pt& b){
    for(int i=0;i<5;i++)a[i]-=b[i];
    return a;
}
static Wide determinant(const array<Pt,4>& rows){
    Id p={0,1,2,3};
    Wide det=0;
    do{
        Wide t=1;
        for(int i=0;i<4;i++){
            t*=rows[i][p[i]==3?4:p[i]];
            for(int j=0;j<i;j++)if(p[j]>p[i])t=-t;
        }
        det+=t;
    }while(next_permutation(p.begin(),p.end()));
    return det;
}

struct Box{
    array<Z,6> lo{},hi{};
    // 2*M*R^2 times the lower scalar-product bound.
    Wide lower(const Pt& x,const Pt& y)const{
        Wide v=Wide(M)*(dot(x,y)+x[4]*y[4]);
        int k=0;
        for(int i=0;i<3;i++)for(int j=i+1;j<4;j++){
            Z a=x[i]*y[j]+x[j]*y[i];
            v+=Wide(a)*(a>0?lo[k]:hi[k]);
            ++k;
        }
        return v;
    }
    bool within(const Pt& x,const Pt& y)const{
        auto d=sub(x,y);
        Z q=dot(d,d)+d[4]*d[4];
        if(q<=T*T)return true; // aggregate deficit <1 gives an operator bound.
        Pt neg{};
        for(int i=0;i<5;i++)neg[i]=-d[i];
        return -lower(neg,d)<=Wide(2)*M*T*T;
    }
};
static int verify(const char* file,const string& name,int width){
    check((name=="regular"||name=="one")&&width>=0&&width<500000,"shape");
    Box box{};
    for(int j=0;j<6;j++){
        Z a=name=="regular"?400000:(j?0:3364485);
        box.lo[j]=max(Z(0),a-width);
        box.hi[j]=a+width+int(name=="one"&&!j);
    }
    check(accumulate(box.hi.begin(),box.hi.end(),Z(0))<M,"Gram");
    Input in(file);
    int base=in.small(5,50000),n=in.small(base,120000),m=in.small(1,200000),pieces=in.small(m,600000);
    vector<Pt> y(base),x(n);
    vector<int> type(base),mask(n);
    for(int i=0;i<base;i++){
        y[i]=in.read(50000);type[i]=in.small(0,4);
    }
    for(auto& u:x)u=in.read(2*R);
    map<vector<int>,int> index;
    vector<array<int,3>> faces;
    vector<Id> parent(m);
    vector<int> colour(m);
    for(int i=0;i<base;i++)index[{i}]=i;
    int hits=0;
    array<Pt,4> refs{};
    Pt ray={17,41,97,-348,193};
    for(int k=0;k<m;k++){
        auto& row=parent[k];
        for(auto& i:row)i=in.small(0,base-1);
        colour[k]=in.small(0,4);
        for(int j=0;j<4;j++){
            refs[j]=y[row[j]];
            array<int,3> f{};
            int a=0;
            for(int h=0;h<4;h++)if(h!=j)f[a++]=row[h];
            sort(f.begin(),f.end());
            faces.push_back(f);
        }
        auto sign=determinant(refs);
        check(sign!=0,"degenerate reference");
        int positive=0;
        for(int j=0;j<4;j++){
            Pt z=refs[j];
            refs[j]=ray;
            auto d=determinant(refs);
            refs[j]=z;
            check(d!=0,"ray");
            positive+=(d>0)==(sign>0);
        }
        hits+=positive==4;
    }
    check(hits%2==1,"even degree");
    sort(faces.begin(),faces.end());
    for(size_t j=0;j<faces.size();j+=2)check(faces[j]==faces[j+1],"open face");
    int count=0;
    for(int k=0;k<m;k++){
        auto ids=parent[k];
        int tags=0;
        Pt normal{};
        for(auto i:ids){tags|=1<<type[i];for(int l=0;l<5;l++)normal[l]+=y[i][l];}
        for(auto i:ids)check(dot(normal,y[i])>0,"reference halfspace");
        for(int j=0;j<5;j++)if(tags>>j&1){
            auto e=in.read(3*R);
            ++count;
            for(int h=1;h<16;h++){
                vector<int> key;
                int t=0;
                for(int l=0;l<4;l++)if(h>>l&1){
                    int id=ids[l];key.push_back(id);t|=1<<type[id];
                }
                if(!(t>>j&1)||popcount(unsigned(t))!=int(key.size()))continue;
                sort(key.begin(),key.end());
                int id=index.emplace(key,int(index.size())).first->second;
                check(id<n,"vertex index");
                mask[id]|=1<<colour[k];
                check(dot(normal,x[id])>0,"final halfspace");
                if(j==4){
                    check(2*x[id][4]<=-R,"cap");
                }else{
                    Pt f=sub(x[id],e);
                    for(int i=0;i<5;i++)f[i]+=x[id][i];
                    for(int i=0;i<4;i++)f[i]+=R/2;
                    f[j]-=2*R;
                    check(box.lower(e,f)>=Wide(2)*M*R*R,"ball support");
                }
            }
        }
    }
    string excess{};
    check(!(in.in>>excess)&&in.in.eof()&&count==pieces&&int(index.size())==n,"length");
    Z pairs=0;
    for(int i=0;i<n;i++){
        check(mask[i]!=0&&box.within(x[i],Pt{}),"origin");
        for(int j=0;j<i;j++)if(mask[i]&mask[j]){
            check(box.within(x[i],x[j]),"same colour");
            ++pairs;
        }
    }
    cout<<"PASS "<<name<<" radius "<<width<<" hits "<<hits<<" vertices "<<n<<" pairs "<<pairs<<"\n";
    return 0;
}
int main(int argc,char** argv){
    try{
        if(argc!=4)return 2;
        return verify(argv[1],argv[2],stoi(argv[3]));
    }catch(const exception& e){
        cerr<<"FAIL "<<e.what()<<"\n";
        return 1;
    }
}
