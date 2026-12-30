// Minimal reserve length from forbidden suffixes; maximal two arc lengths from forbidden prefixes.
#define main archived_main
#include "arcs.cpp"
#undef main
#include <bitset>
constexpr int K=1440;
using Sizes=array<int,K>;
static Sizes span,suffix;
static array<I,N> mrad;
static array<int,N> ix;
static void angles(){
    for(int i=0;i<N;i++){
        double t=atan2(p[i].x[3],p[i].x[2])*K/(2*acos(-1.));
        ix[i]=(int(floor(t))+K)%K;
    }
}
static bool build(int t,int a,int b,int c){
    I h=3*I(t)*t*100000000;
    array<int,3> g{a,b,c};
    for(int j=0;j<N;j++){
        I r=g[p[j].nn]*I(250000);
        mrad[j]=p[j].b-r*r;
    }
    span.fill(K/2);
    suffix.fill(K);
    for(auto [d,i,j]:farPairs)if(d>h){
        int u=ix[i],v=ix[j];
        bool f=mrad[i]>=0,l=mrad[j]>=0;
        if(f&&l){
            int s=(u-v+K)%K,k=(v-u+K)%K;
            span[u]=min(span[u],k);
            span[v]=min(span[v],s);
            if(p[i].nn==p[j].nn){
                int z=(u+1)%K,w=(v+1)%K;
                suffix[z]=min(suffix[z],s);
                suffix[w]=min(suffix[w],k);
            }
        }else if(p[i].nn==p[j].nn){
            if(!f&&!l)return false;
            suffix[((f?u:v)+1)%K]=0;
        }
    }
    for(int j=0;j<2*K;j++){
        int r=(2*K-1-j)%K;
        span[r]=min(span[r],1+span[(r+1)%K]);
        suffix[j%K]=min(suffix[j%K],1+suffix[(j+K-1)%K]);
    }
    return true;
}
static bool witness(int t,int a,int b,int c){
    if(!build(t,a,b,c))return false;
    int margin=-1,w=-1;
    for(int i=0;i<K;i++){
        int slack=span[i]+span[(i+span[i])%K]+suffix[i]-K;
        if(slack>margin){margin=slack;w=i;}
    }
    if(w<0)return false;
    cout<<t<<" "<<a<<" "<<b<<" "<<c<<" "<<w<<" "<<span[w]<<" "<<span[(w+span[w])%K]<<" "<<margin<<endl;
    return true;
}
int main(int argc,char** v){
    if(argc!=3)return 1;
    read(v[1]);angles();
    int mode=atoi(v[2]);
    for(int i=0;i<N;i++){
        I x=p[i].x[0],y=p[i].x[1];
        p[i].nn=x>=0&&3*x*x>=y*y?0:(y>=0?1:2);
    }
    if(string(v[1]).find("nine-")==0)for(int i=3;i<12;i++)
        p[i].nn=i<6?1:0;
    if(mode==2){
        for(int g:{204,190,168,160,164,172,176,180}){
            if(!build(9485,g,g,g))continue;
            for(int j=0;j<K;j++){
                if(span[j]+span[(j+span[j])%K]+suffix[j]<K)continue;
                cout<<g<<" "<<j<<" "<<span[j]<<" "<<suffix[j];
                for(int l=95;l<=160;l++)cout<<" "<<(span[j]>=4*l?span[(j+4*l)%K]:0);
                cout<<"\n";
            }
        }
        return 0;
    }
    if(mode==0){
        for(int t=9399;t<=9485;t=min(9485,t+5)){
            for(int j=0;j<=60;j++)
                for(int s:{1,-1}){
                    int g=210+s*j;
                    if(witness(t,g,g,g))return 0;
                }
            if(t==9485)break;
        }
        cout<<"MISS"<<endl;return 0;
    }
    if(mode==1){
        for(int a:{200,210,220,190,230,180,240})
            for(int b:{200,210,220,190,230,180,240})
                for(int c:{200,210,220,190,230,180,240})
                    if(witness(9399,a,b,c))return 0;
        cout<<"MISS"<<endl;return 0;
    }
    // Shared gate and widths: one bit for each pair of 1-degree widths.
    for(int g=190;g<=230;g+=2){
        array<bitset<51>,51> ok{};
        if(build(mode,g,g,g)){
            for(int i=0;i<K;i++)for(int l=70;l<=120&&4*l<=span[i];l++){
                int r=max(70,(K-suffix[i]+3)/4-l);
                int top=min(120,span[(i+4*l)%K]/4);
                for(;r<=top;r++)ok[l-70].set(r-70);
            }
        }
        for(const auto& row:ok)cout<<row;
        cout<<"\n";
    }
    return 0;
}
