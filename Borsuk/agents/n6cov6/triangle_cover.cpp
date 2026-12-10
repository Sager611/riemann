// Exact mesh screen: the unsafe dedication graph must contain no live triangle.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string_view>
#include <vector>

using I = std::int64_t;
using U = std::uint64_t;
using Row = std::array<I, 3>;
using Fit = std::array<I, 4>;
using Fan = std::array<Row, 4>;
using Range = std::array<I, 2>;
using Box = std::array<Range, 3>;
constexpr Fan H{{{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}}};
constexpr unsigned W = 32;

struct Cut { unsigned mask; I k; Box a; };
struct Frame { Fan f; std::array<unsigned,4> forbid{}; U own{}; };
constexpr auto CONTAINS=[] {
    std::array<std::array<U,2>,64> a{};
    for (unsigned m=0;m<64;++m) for (unsigned d=0;d<64;++d) {
        if ((m&d)==d) { a[m][0]|=U(1)<<d; a[d][1]|=U(1)<<m; }
    }
    return a;
}();
struct Node {
    Box b;
    unsigned m;
    std::array<std::array<U,W>,3> ok{};
};

void require(bool b, const char* msg) {
    if (!b) { std::cerr << msg << '\n'; std::exit(1); }
}
I dot(const Row& a, const Row& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Row sub(const Row& a, const Row& b) {
    return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};
}
Row cross(const Row& a, const Row& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
I low(const Row& v, const Box& b) {
    I sum{};
    for (unsigned i=0; i<3; ++i) sum+= v[i]*b[i][v[i]<0 ? 1 : 0];
    return sum;
}
I dot_low(const Box& a, const Box& b) {
    I sum{};
    for (unsigned i=0; i<3; ++i) {
        const auto [c,d]=a[i]; const auto [e,f]=b[i];
        sum+=std::min({c*e,c*f,d*e,d*f});
    }
    return sum;
}
Range norm2(const Box& a) {
    Range r{};
    for (const auto& [b,c]:a) {
        if (b>0 || c<0) r[0]+=std::min(b*b,c*c);
        r[1]+=std::max(b*b,c*c);
    }
    return r;
}
bool violates(const Box& a,const Cut& c) {
    const I d=dot_low(a,c.a);
    const auto [lo,hi]=norm2(a);
    const I k2=c.k*c.k;
    return c.k>=0 ? d>0 && d*d>k2*hi : d>=0 || d*d<k2*lo;
}
unsigned winner(const Fan& f,const Box& b) {
    const Row m{b[0][0]+b[0][1], b[1][0]+b[1][1], b[2][0]+b[2][1]};
    unsigned j=0;
    for (unsigned k=1; k<4; ++k) if(dot(f[k],m)>dot(f[j],m)) j=k;
    for (unsigned k=0; k<4; ++k) if(k!=j && low(sub(f[j],f[k]),b)<=0) return 4;
    return j;
}
bool make(Frame& r,const std::array<Box,6>& base,const Fit& g,bool all_dedicated) {
    const auto [a,x,y,z]=g;
    const Row v{x,y,z};
    const I s=dot(v,v), den=a*a+s;
    if (den==0) return false;
    for (unsigned i=0; i<4; ++i) {
        const Row cr=cross(v,H[i]);
        const I t=dot(v,H[i]);
        for (unsigned k=0; k<3; ++k) r.f[i][k]=(a*a-s)*H[i][k]+2*t*v[k]+2*a*cr[k];
    }
    for (unsigned i=0;i<4;++i) for (unsigned j=0;j<=i;++j) {
        require(dot(r.f[i],r.f[j])==(i==j ? 3 : -1)*den*den,"bad frame Gram matrix");
    }
    std::array<unsigned,6> w{};
    for (unsigned i=0; i<6; ++i) {
        const unsigned j=winner(r.f,base[i]);
        if(j==4 || (all_dedicated && (j==0 || (i>0 && j==w[i-1])))) return false;
        r.forbid[j]|=1u<<i;
        w[i]=j;
    }
    for (unsigned d=0;d<64;++d) {
        if (d&r.forbid[0]) continue;
        bool ok=true;
        for (unsigned i=0;i<5;++i) {
            const auto pair=(d>>i)&3u;
            if ((pair==0 && i%2==0) || (pair==3 && w[i]==w[i+1])) ok=false;
        }
        if(ok) r.own|=U(1)<<d;
    }
    return r.own!=0;
}
bool append(std::vector<Frame>& frames,const std::array<Box,6>& base,const Fit& g,bool all_dedicated) {
    Frame r{};
    if(!make(r,base,g,all_dedicated)) return false;
    frames.push_back(r);
    return true;
}

bool separate(const Node& a,const Node& b) {
    for (unsigned k=0; k<W; ++k) {
        if ((a.ok[0][k] & (b.ok[1][k]|b.ok[2][k])) ||
            (a.ok[1][k] & (b.ok[0][k]|b.ok[2][k])) ||
            (a.ok[2][k] & (b.ok[0][k]|b.ok[1][k]))) return true;
    }
    return false;
}
bool possible_pair(const Node& a,const Node& b) {
    const unsigned m=a.m & b.m;
    if ((m & (m>>1u))!=0) return false; // K4 with an old unit edge.
    const I d=dot_low(a.b,b.b);
    return d<0 && 81*d*d>=4*norm2(a.b)[0]*norm2(b.b)[0];
}
void show(const Node& x) {
    std::cout << x.m;
    for (const auto& [a,b]:x.b) std::cout << ' ' << a << ':' << b;
    std::cout << '\n';
}
bool mixed_cover(const std::array<Node,3>& z, const std::vector<Frame>& mixed) {
    for (const auto& r:mixed) {
        const std::array<unsigned,3> c{{winner(r.f,z[0].b),winner(r.f,z[1].b),winner(r.f,z[2].b)}};
        for(unsigned i=0;i<3;++i) {
            const auto a=(i+1)%3, b=(i+2)%3;
            if(c[a]==0 || c[b]==0 || c[a]==4 || c[b]==4 || c[a]==c[b]) continue;
            const auto forbid=(z[a].m & r.forbid[c[a]]) | (z[b].m & r.forbid[c[b]]);
            if(r.own & CONTAINS[63u^forbid][0] & CONTAINS[z[i].m][1]) return true;
        }
    }
    return false;
}
void read_box(Box& box) {
    for (auto& [a,b]:box) {
        require(bool(std::cin >> a >> b),"missing endpoint");
        require(a>=-1000000 && b<=1000000 && a<=b, "bad input interval");
    }
}
int main(int argc,char** argv) {
    constexpr I n=10;
    require(argc==1 || (argc==2 && std::string_view(argv[1])=="--mutate"),"invalid argument");
    const bool mutate=argc==2;
    std::array<Box,6> base{};
    for (auto& b:base) read_box(b);
    unsigned cnt{};
    require(bool(std::cin>>cnt) && cnt==20,"missing mask cuts");
    std::vector<Cut> cut(cnt);
    std::vector<unsigned> masks{0};
    for (auto& q:cut) {
        require(bool(std::cin>>q.mask>>q.k),"missing mask/cap");
        require(q.mask>=1 && q.mask<64 && q.k>=-1000000 && q.k<=1000000,"bad mask/cap");
        require(std::find(masks.begin(),masks.end(),q.mask)==masks.end(),"duplicate mask");
        read_box(q.a);
        masks.push_back(q.mask);
    }
    std::vector<Frame> frames;
    require(bool(std::cin>>cnt) && cnt==15,"missing seed frames");
    for (unsigned i=0; i<cnt; ++i) {
        Fit q{};
        for (auto& a:q) require(bool(std::cin>>a) && a>=-128 && a<=128,"bad seed frame");
        require(append(frames,base,q,true),"seed frame not dedicated");
    }
    require(append(frames,base,Fit{-26,29,-48,-1},true),"targeted frame not dedicated");
    std::vector<Frame> mixed;
    std::mt19937 rng(1337263);
    for (unsigned it=0; (frames.size()<64*W || mixed.size()<1536) && it<65536; ++it) {
        Fit q{};
        for (auto& a:q) a=I(rng()%97u)-48;
        if(frames.size()<64*W) append(frames,base,q,true);
        if(mixed.size()<1536) append(mixed,base,q,false);
    }
    require(bool(std::cin >> std::ws) && std::cin.eof(),"trailing certificate input");
    require(frames.size()==64*W && mixed.size()==1536,"not enough exact frames");
    if(mutate) mixed.clear();
    std::vector<Node> nodes;
    for (unsigned i=0; i<3; ++i) for (const I s:{-n,n}) {
        for (I j=-n; j<n; j+=2) for (I k=-n; k<n; k+=2) {
            Box b{};
            b[i]={s,s}; b[(i+1)%3]={j,j+2}; b[(i+2)%3]={k,k+2};
            U dead{};
            for (const auto& c:cut) if (violates(b,c)) dead|=U(1) << c.mask;
            const auto start=nodes.size();
            for (const auto m:masks) {
                if (std::ranges::any_of(cut,[&](const Cut& c){
                    return (c.mask&m)==c.mask && (dead&(U(1)<<c.mask))!=0;
                })) continue;
                nodes.push_back(Node{.b=b,.m=m});
            }
            for (unsigned t=0; t<frames.size(); ++t) {
                const auto& r=frames[t];
                const auto a=winner(r.f,b);
                if(a==0 || a==4) continue;
                for (auto p=start;p<nodes.size();++p) if(!(nodes[p].m&r.forbid[a]))
                    nodes[p].ok[a-1][t/64] |= U(1)<<(t%64);
            }
        }
    }
    const auto size=nodes.size();
    const auto nw=(size+63)/64;
    require(size<=600*21,"node limit");
    std::vector<U> edge(size*nw);
    U ne=0, nt=0;
    for (std::size_t i=0; i<size; ++i) for (std::size_t j=0; j<i; ++j) {
        if(!possible_pair(nodes[i],nodes[j]) || separate(nodes[i],nodes[j])) continue;
        const unsigned common=nodes[i].m & nodes[j].m;
        for(std::size_t m=0;m<=(j/64);++m) {
            U hits=edge[i*nw+m]&edge[j*nw+m];
            while(hits) {
                const auto k=m*64+static_cast<std::size_t>(std::countr_zero(hits));
                if (!(common & nodes[k].m)) {
                    ++nt;
                    if (!mixed_cover({nodes[i],nodes[j],nodes[k]},mixed)) {
                        std::cout << "unresolved triangle box\n";
                        show(nodes[i]); show(nodes[j]); show(nodes[k]);
                        return 1;
                    }
                }
                hits&=hits-1;
            }
        }
        edge[i*nw+j/64] |= U(1)<<(j%64);
        ++ne;
    }
    std::cout << "No unresolved triangle: " << frames.size() << '+' << mixed.size() << " frames, " << size
              << " vertices, " << ne << " unsafe edges, " << nt << " mixed checks\n";
}
