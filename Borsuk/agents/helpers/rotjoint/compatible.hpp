// Included after Test in joint.cpp. All cutoffs are floating-point heuristics
// for conservative inequalities; this is not an interval checker.
struct Clump { V e; double c; };
struct Ends {
    std::vector<V> v;
    V lo{},hi{},mid{};
    explicit Ends(const Cell& p){
        lo.fill(2);hi.fill(-2);
        for(const auto& z:p.poly){
            v.push_back(z.p);
            for(int k=0;k<4;k++){
                lo[k]=std::min(lo[k],z.p[k]);hi[k]=std::max(hi[k],z.p[k]);
            }
        }
        mid=scale(add(lo,hi),.5);
    }
};
struct Chord {
    std::array<Ends,2> end;
    V midlo,midhi;
    Clump cap;
    Chord(const Ends& a,const Ends& b,Clump c):end{a,b},
        midlo(scale(add(a.lo,b.lo),.5)),midhi(scale(add(a.hi,b.hi),.5)),cap(c){}
};
struct Long {size_t a,b;double l;};
static std::vector<Long> longs(const Cell& p){
    std::vector<Long> L;
    for(size_t i=1;i<p.poly.size();i++)for(size_t j=0;j<i;j++){
        const double s=sq(delta(p.poly[i].p,p.poly[j].p));
        if(s>=1-2e-8)L.push_back({i,j,s});
    }
    return L;
}
static Ends endbox(const Test& p,const V& e,double l){
    Test x=p;
    // Keep e.z >= l; failed clipping keeps the full enclosure.
    x.clip({scale(e,-1),-l,0});
    return Ends(x);
}
static double sup(const Cell& p,const V& e){
    double h=-4;
    for(const auto& z:p.poly)h=std::max(h,dot(z.p,e));
    return h;
}
static std::vector<Chord> cover(Test& p,const Fan& f,int i,int tight,double merge){
    p.start(f,i);
    std::vector<Long> L;
    for(int k=0;;k++){
        L=longs(p);
        if(k>=tight||L.empty())break;
        std::vector<char> active(p.poly.size());
        for(Long d:L)active[d.a]=active[d.b]=1;
        Plane best{};
        for(size_t j=0;j<p.poly.size();j++)if(active[j]){
            Plane cut=p.separate(p.poly[j].p);
            if(cut.gap>best.gap)best=cut;
        }
        if(best.gap<2e-4||!p.clip(best))break;
    }
    std::sort(L.begin(),L.end(),[](Long a,Long b){return a.l>b.l;});
    std::vector<Clump> clumps;
    for(Long d:L){
        const double m=std::sqrt(d.l),c=std::min(1.,(1.-2e-8)/m);
        const V e=scale(delta(p.poly[d.a].p,p.poly[d.b].p),1/m);
        auto it=std::find_if(clumps.begin(),clumps.end(),[&](Clump q){return std::abs(dot(q.e,e))>=merge;});
        if(it==clumps.end())clumps.push_back({e,c});
        else{
            const double b=std::min(1.,std::abs(dot(it->e,e)));
            it->c=std::min(it->c,c*b-std::sqrt((1-c*c)*(1-b*b)));
        }
    }
    std::vector<Chord> out;
    for(const auto& g:clumps){
        const V ne=scale(g.e,-1);
        const double neg=sup(p,ne),pos=sup(p,g.e),c=g.c-2e-8;
        out.emplace_back(endbox(p,g.e,c-neg),endbox(p,ne,c-pos),Clump{g.e,c});
    }
    return out;
}
static double boxgap(const V& alo,const V& ahi,const V& blo,const V& bhi){
    double s=0;
    for(int k=0;k<4;k++){
        const double g=std::max({0.,alo[k]-bhi[k],blo[k]-ahi[k]});
        s+=g*g;
    }
    return s;
}
static bool far(const Ends& a,const Ends& b,int iters){
    if(boxgap(a.lo,a.hi,b.lo,b.hi)>1+2e-8)return true;
    V v=delta(a.mid,b.mid);
    for(int k=0;k<iters;k++){
        const double vv=sq(v);
        if(vv<1e-10)return false;
        const auto am=std::min_element(a.v.begin(),a.v.end(),[&](V x,V y){return dot(x,v)<dot(y,v);});
        const auto bm=std::max_element(b.v.begin(),b.v.end(),[&](V x,V y){return dot(x,v)<dot(y,v);});
        const V w=delta(*am,*bm);
        if(dot(w,v)>std::sqrt(vv)*(1+2e-8))return true;
        if(sq(w)<1)return false; // a vertex pair isn't far; keep it.
        const V d=delta(w,v);
        const double dd=sq(d);
        if(dd<1e-12)return false;
        const double t=std::clamp(-dot(v,d)/dd,0.,1.);
        if(t<1e-8)return false;
        v=add(v,scale(d,t));
    }
    return false;
}
static bool compatible(const Chord& a,const Chord& b,int iters){
    const double mg=boxgap(a.midlo,a.midhi,b.midlo,b.midhi);
    if(mg>.50000002)return false;
    const double angle=std::acos(std::min(1.,std::abs(dot(a.cap.e,b.cap.e))))+
        std::acos(std::clamp(a.cap.c,-1.,1.))+std::acos(std::clamp(b.cap.c,-1.,1.));
    if(angle<pi/2 && mg>.5*(1-std::cos(angle))+2e-8)return false;
    for(const auto& x:a.end)for(const auto& y:b.end)if(far(x,y,iters))return false;
    return true;
}
static int clique(Test& test,const Fan& f,int mask,int tight,double merge,int iters){
    const int n=std::popcount(unsigned(mask));
    if(n<2)return n;
    std::array<std::vector<Chord>,5> cap;
    for(int i=0;i<5;i++)if(mask&(1<<i)){
        cap[i]=cover(test,f,i,tight,merge);
        if(cap[i].empty())mask^=1<<i;
    }
    std::array<int,5> adjacent{};
    for(int i=0;i<5;i++)if(mask&(1<<i))for(int j=0;j<i;j++)if(mask&(1<<j)){
        bool ok=false;
        for(const auto& a:cap[i]){
            if(std::any_of(cap[j].begin(),cap[j].end(),[&](const Chord& b){return compatible(a,b,iters);})){
                ok=true;break;
            }
        }
        if(ok){adjacent[i]|=(1<<j);adjacent[j]|=(1<<i);}
    }
    int best=0;
    for(int m=mask;m;m=(m-1)&mask){
        const int c=std::popcount(unsigned(m));
        if(c<=best)continue;
        bool ok=true;
        for(int i=0;i<5;i++)if(m&(1<<i))ok&=(m^(1<<i))==(m&adjacent[i]);
        if(ok)best=c;
    }
    return best;
}
