// Dual upper bound: z_i and z_i-p_i belong to K. For a unit n this gives
// n.(z_i-z_j) <= 1+min(0,n.p_i)-max(0,n.p_j). Subtract a nonnegative
// multiplier times the left side in the objective and add its RHS.
static double expclip(double x){return std::exp(std::clamp(x,-std::log(20.),std::log(20.)));}
struct Opt { V at; double h; };
static Opt optimise(const Geo& geo,const V& q,const V& d){
    const double r=std::sqrt(sq(d));
    if(r<1e-14)return {{},1e-12};
    const V u=scale(d,1/r);
    const double c=std::clamp(dot(u,q),-1.,1.);
    const P x=geo.maximizer(c);
    const V w=delta(u,scale(q,c));
    const double s=std::sqrt(sq(w));
    return {add(scale(q,x[0]),scale(w,s>1e-12?x[1]/s:0)),r*(c*x[0]+s*x[1]+1e-9)};
}
static double dual(const Geo& geo,const Fan& f,const V& q,int k,int passes){
    Fan d=f;d[k]=scale(d[k],3);
    std::array<Opt,5> opt{};
    double h=0;
    for(int i=0;i<5;i++){opt[i]=optimise(geo,q,d[i]);h+=opt[i].h;}
    for(int pass=0;pass<passes;pass++){
        int i=-1,j=-1;
        V n{};
        double best=1+2e-8;
        for(int a=0;a<5;a++)for(int b=0;b<a;b++){
            const V w=delta(opt[a].at,opt[b].at);
            for(V z:{w,delta(w,f[a]),add(w,f[b]),add(delta(w,f[a]),f[b])}){
                const double zz=sq(z);
                if(zz>best){best=zz;n=z;i=a;j=b;}
            }
        }
        if(i<0)break;
        n=scale(n,1/std::sqrt(best));
        const double rhs=1+std::min(0.,dot(n,f[i]))-std::max(0.,dot(n,f[j]));
        bool improved=false;
        for(double l=.5;l>=1./2048;l*=.5){
            const V v=scale(n,l),a=delta(d[i],v),b=add(d[j],v);
            const Opt oa=optimise(geo,q,a),ob=optimise(geo,q,b);
            const double bnd=h+oa.h+ob.h-opt[i].h-opt[j].h+l*rhs;
            if(bnd<h-1e-10){
                h=bnd;d[i]=a;d[j]=b;opt[i]=oa;opt[j]=ob;improved=true;break;
            }
        }
        if(!improved)break;
    }
    return h+1e-9;
}
// If an endpoint lies in E, then n.z_i <= 1+min(0,n.p_i)+h_E(n).
// Search for a useful dual cut using a projected-distance iteration.
static Plane endpointcut(const Ends& e,const V& z){
    V v=delta(z,e.mid);
    for(int k=0;k<8;k++){
        const double vv=sq(v);
        if(vv<1e-10)return {};
        const auto m=std::max_element(e.v.begin(),e.v.end(),[&](V x,V y){return dot(x,v)<dot(y,v);});
        const V w=delta(z,*m);
        const double t=std::sqrt(vv);
        const double gap=dot(w,v)/t-1;
        if(gap>2e-8){
            const V n=scale(v,1/t);
            return {n,1+dot(*m,n)+1e-8,gap};
        }
        if(sq(w)<1)return {};
        const V d=delta(w,v);
        const double dd=sq(d);
        if(dd<1e-12)return {};
        const double l=std::clamp(-dot(v,d)/dd,0.,1.);
        if(l<1e-8)return {};
        v=add(v,scale(d,l));
    }
    return {};
}
static double cond_obj(const Geo& geo,const Fan& f,const V& q,const Chord& cap,
                       const std::array<Opt,5>& start,int k,int passes){
    double total=0;
    for(int i=0;i<5;i++){
        V d=scale(f[i],i==k?3:1);
        Opt a=start[i];
        double cost=a.h;
        for(int p=0;p<passes;p++){
            Plane best;
            for(const auto& e:cap.end)for(const V& z:{a.at,delta(a.at,f[i])}){
                const Plane h=endpointcut(e,z);
                if(h.gap>best.gap)best=h;
            }
            if(best.gap<2e-8)break;
            const double rhs=best.rhs+std::min(0.,dot(best.dir,f[i]));
            bool improved=false;
            for(double l=.5;l>=1./512;l*=.5){
                const V v=delta(d,scale(best.dir,l));
                const Opt b=optimise(geo,q,v);
                const double val=cost+b.h-a.h+l*rhs;
                if(val<cost-1e-10){
                    a=b;d=v;cost=val;improved=true;break;
                }
            }
            if(!improved)break;
        }
        total+=cost;
    }
    return total+1e-9;
}
static double conditioned(Test& test,const Fan& f,int mask,int tight,double merge,double hi){
    const int n=std::popcount(unsigned(mask));
    if(n<2)return 0;
    const Geo& geo=*test.geo;
    const V q=test.q;
    std::array<Opt,5> start{};
    for(int i=0;i<5;i++)start[i]=optimise(geo,q,f[i]);
    const int k=int(std::min_element(start.begin(),start.end(),[](Opt a,Opt b){return a.h<b.h;})-start.begin());
    start[k]=optimise(geo,q,scale(f[k],3));
    std::array<double,5> ceiling{};
    int m=0;
    for(int i=0;i<5;i++)if(mask&(1<<i)){
        const auto cap=cover(test,f,i,tight,merge);
        if(cap.empty())continue;
        double bound=0;
        for(const auto& c:cap){
            bound=std::max(bound,expclip(20*cond_obj(geo,f,q,c,start,k,4)-69));
            if(bound>=hi-1e-8){bound=hi;break;}
        }
        ceiling[m++]=std::min(hi,bound);
    }
    std::sort(ceiling.begin(),ceiling.end(),std::greater<double>());
    double ub=0;
    for(int i=1;i<m;i++)ub=std::max(ub,i*ceiling[i]);
    return ub;
}
static double upper_objective(const Geo& geo,Fan fan,const V& q,bool lower,int passes){
    std::array<double,5> h{};
    double sum=0;
    for(size_t i=0;i<5;i++){
        if(lower)fan[i]=scale(fan[i],-1);
        h[i]=geo.support(std::clamp(dot(fan[i],q),-1.,1.));sum+=h[i];
    }
    if(!lower){
        const int k=int(std::min_element(h.begin(),h.end())-h.begin());
        return dual(geo,fan,q,k,passes);
    }
    std::array<int,5> order{0,1,2,3,4};
    std::sort(order.begin(),order.end(),[&](int a,int b){return h[a]>h[b];});
    double bound=0;
    for(int k:order){
        if(sum+2*h[k]<=bound)break;
        bound=std::max(bound,std::min(sum+2*h[k],dual(geo,fan,q,k,passes)));
    }
    return bound;
}
