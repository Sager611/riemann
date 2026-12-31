"""Memory-only alterations to untrusted corner proposer. Checkers consume unchanged binary format."""

import subprocess as sp

from build import BIN, OLD


def build() -> None:
    for label, source in (("g", OLD / "gen" / "box.cpp"), ("p", BIN / "pbox.cpp")):
        src = source.read_text()
        replacements = [
            (
                "struct Box{",
                """struct Unit{
                unsigned long long val=0;
                Unit& operator=(const V4&v){
                    int k=0;
                    for(int i=1;i<4;i++)if(abs(v[i])>abs(v[k]))k=i;
                    val=k+(v[k]<0?4:0);
                    for(int i=0;i<4;i++)if(i!=k){
                        unsigned a=(unsigned)lround((v[i]+1.)*524287.);
                        val|=(unsigned long long)a<<(3+20*(i-(i>k)));
                    }
                    return *this;
                }
                operator V4()const{
                    int k=val&3;
                    V4 v{};double z=1;
                    for(int i=0;i<4;i++)if(i!=k){
                        v[i]=((val>>(3+20*(i-(i>k))))&1048575)/524287.-1.;
                        z-=v[i]*v[i];
                    }
                    v[k]=(val&4?-1.:1.)*sqrt(max(0.,z));
                    return v;
                }
                double operator[](int i)const{return V4(*this)[i];}
            };
            using Packed=vector<Unit>;
            static void store(Packed&out,const vector<V4>&v){
                out.resize(v.size());for(size_t i=0;i<v.size();i++)out[i]=v[i];
            }
            static void pack_halfspaces(const Cx&C,const Con&K,const vector<V4>&X,const vector<double>&sc,Packed&out){
                vector<V4> v; halfspaces(C,K,X,sc,v); store(out,v);
            }
            static double pack_opt(const Cx&C,const Con&K,vector<V4>&X,Packed&out,vector<double>&sc,Opt o,bool dbg){
                vector<V4> v(out.size()); for(size_t i=0;i<v.size();i++)v[i]=V4(out[i]);
                double t=optimise(C,K,X,v,sc,o,dbg);store(out,v);return t;
            }
            struct Box{""",
            ),
            ("vector<vector<V4>> X,e;", "vector<vector<V4>> X; vector<Packed> e;"),
            ("halfspaces(C,B.K[l]", "pack_halfspaces(C,B.K[l]"),
            ("optimise(C,B.K[l]", "pack_opt(C,B.K[l]"),
            ("B.X.assign(16,X);", "B.X.assign(16,X);vector<V4>().swap(e);"),
        ]
        for a, b in replacements:
            assert src.count(a) == (2 if a == "optimise(C,B.K[l]" else 1)
            src = src.replace(a, b)
        i = src.index("    // orient the tets")
        j = src.index("    FILE*o=", i)
        block = """vector<I4> T=C.T;
        {
            int n=(int)lround(cbrt(T.size()/300.0));
            const auto &X=halfBase(n).X;
            for(auto &t:T){
                int perm[4]={0,1,2,3}; double det=0;
                do {
                    double w=1;
                    for(int i=0;i<4;i++){
                        w*=X[t[i]][perm[i]];
                        for(int j=0;j<i;j++)if(perm[j]>perm[i])w=-w;
                    }
                    det+=w;
                }while(next_permutation(perm,perm+4));
                if(det<0)swap(t[0],t[1]);
            }
        }
        C.Q.shrink_to_fit();vector<I4>().swap(C.T);
        for(auto&v:C.nb)v.shrink_to_fit();
        vector<V4>().swap(e);
        #ifdef __APPLE__
        malloc_zone_pressure_relief(nullptr,0);
        #endif
        """
        src = src.replace("const bool dbg=false", "const bool dbg=true")
        assert src[:i].count("const bool dbg=true") == 1
        assert src.index("    // orient the tets") == i - 1
        i -= 1
        j -= 1
        src = (src[:i] + src[j:]).replace("  Box B;", block + "  Box B;")
        f = BIN / ("small" + label + ".cpp")
        f.write_text("#ifdef __APPLE__\n#include <malloc/malloc.h>\n#endif\n" + src)
        sp.run(
            [
                "clang++",
                "-O3",
                "-march=native",
                "-ffast-math",
                "-std=c++17",
                "-w",
                "-I",
                str(OLD / "gen"),
                str(f),
                "-o",
                str(BIN / ("small" + label)),
            ],
            check=True,
        )


if __name__ == "__main__":
    build()
