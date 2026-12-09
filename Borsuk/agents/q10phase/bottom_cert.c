/* Exact interval replay. Floats propose only a rational direction or an edge. */
#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define S INT64_C(67108864)
#define TANG INT64_C(32768)
typedef int64_t Z;
typedef struct { Z l, h; } I;
typedef struct { I w[2], b[3]; } Point; /* W=(w[0],sqrt(3)*w[1]) */
typedef struct { I b[3], h; double d[3], e; } View; /* h=H-L(w) */
typedef struct { View a, b; } Edge;
typedef struct { I p, k, h; double dp, dk, dh; } Ring;
typedef struct { I g[3][3][3]; double d[3][3][3]; } Frame;

static const Z raw[3][2][5] = {
    {{-477355,-371365,576375,14080,-70242},{709766,95188,-32782,-5000,682280}},
    {{872091,-19013,31712,391798,232303},{-603609,381,-384877,-286476,-200800}},
    {{316426,-316426,-283217,-386260,23943},{-498497,404362,508895,52,-835}},
};
static const int perm[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
static I r3, r, one, H;
static Ring ring[130];
static Edge edge[144];
static int nr, ne;
static uint64_t boxes, shells, extras;

static void need(bool ok, const char *msg) {
    if (!ok) { fprintf(stderr,"FAIL: %s\n",msg); exit(1); }
}
static Z mn(Z a,Z b) { return a<b?a:b; }
static Z mx(Z a,Z b) { return a>b?a:b; }
static Z flo(Z a,Z b) { return a/b-(a%b<0); }
static Z cei(Z a,Z b) { return a/b+(a%b>0); }
static I iv(Z l,Z h) {
    need(l<=h && l>=-16*S && h<=16*S,"interval range");
    return (I){l,h};
}
static I rat(Z a,Z b) {
    need(b>0 && a>=-4*TANG*TANG && a<=4*TANG*TANG,"rational range");
    return iv(flo(a*S,b),cei(a*S,b));
}
static I add(I a,I b) { return iv(a.l+b.l,a.h+b.h); }
static I neg(I a) { return (I){-a.h,-a.l}; }
static I sub(I a,I b) { return add(a,neg(b)); }
static I mul(I a,I b) {
    Z p=a.l*b.l,q=a.l*b.h,t=a.h*b.l,u=a.h*b.h;
    return iv(flo(mn(mn(p,q),mn(t,u)),S),cei(mx(mx(p,q),mx(t,u)),S));
}
static I divi(I a,I b) {
    need(b.l>0,"division interval");
    Z p=a.l*S,q=a.h*S;
    return iv(mn(flo(p,b.l),flo(p,b.h)),mx(cei(q,b.l),cei(q,b.h)));
}
static I abs_i(I a) {
    if (a.l>=0) return a;
    if (a.h<=0) return neg(a);
    return (I){0,mx(-a.l,a.h)};
}
static I sq(I a) { a=abs_i(a); return mul(a,a); }
static I times(I a,Z n) {
    need(n>=-3 && n<=3,"small multiplier");
    return n>=0?iv(n*a.l,n*a.h):times(neg(a),-n);
}
static I imax(I a,I b) { return (I){mx(a.l,b.l),mx(a.h,b.h)}; }
static double mid(I a) { return (double)(a.l+a.h)/(2.*S); }
/* Floor square root, using only nonnegative integers. */
static Z isqrt(Z a) {
    need(a>=0 && a<=16*S*S,"sqrt range");
    Z lo=0,hi=1;
    while (hi*hi<=a) hi*=2;
    while (hi-lo>1) { Z m=(lo+hi)/2; if(m*m<=a) lo=m; else hi=m; }
    return lo;
}
static Z up_sqrt(Z a) { Z z=isqrt(a); return z+(z*z<a); }
static I sqrt_i(I a) { return iv(isqrt(mx(a.l,0)*S),up_sqrt(a.h*S)); }
static I w2(Point a) { return add(sq(a.w[0]),times(sq(a.w[1]),3)); }
static I norm2(Point a) {
    I q=w2(a);
    for(int j=0;j<3;j++) q=add(q,sq(a.b[j]));
    return q;
}
static void contact_dots(Point a,I v[3]) {
    v[0]=a.w[0];
    v[1]=mul(rat(1,2),sub(times(a.w[1],3),a.w[0]));
    v[2]=mul(rat(1,2),sub(neg(times(a.w[1],3)),a.w[0]));
}
static Point act(Point a,int p,int sg) {
    I d[3]; contact_dots(a,d);
    const int *e=perm[p];
    Point b={{d[e[0]],divi(sub(d[e[1]],d[e[2]]),rat(3,1))},{{0,0},{0,0},{0,0}}};
    for(int j=0;j<3;j++) b.b[j]=(sg&(1<<j))?neg(a.b[e[j]]):a.b[e[j]];
    return b;
}
static Point diff(Point a,Point b) {
    for(int j=0;j<2;j++) a.w[j]=sub(a.w[j],b.w[j]);
    for(int j=0;j<3;j++) a.b[j]=sub(a.b[j],b.b[j]);
    return a;
}
static View view(Point a) {
    I d[3]; contact_dots(a,d);
    View x={{a.b[0],a.b[1],a.b[2]},sub(H,imax(d[0],imax(d[1],d[2]))),{0,0,0},0};
    for(int j=0;j<3;j++) x.d[j]=mid(x.b[j]);
    x.e=mid(x.h);
    return x;
}
static void geometry(bool mutate) {
    one=rat(1,1); H=rat(2,5); r3=sqrt_i(rat(3,1)); r=mul(r3,rat(1,2));
    Point p[3][2];
    for(int m=0;m<3;m++) {
        for(int j=0;j<2;j++) {
            for(int k=0;k<2;k++) p[m][j].w[k]=rat(raw[m][j][k],1000000);
            for(int k=0;k<3;k++) p[m][j].b[k]=rat(raw[m][j][k+2],1000000);
        }
        I sc=sqrt_i(divi(rat(3,1),norm2(diff(p[m][0],p[m][1]))));
        for(int k=0;k<3;k++) need(raw[m][0][k+2]*raw[m][1][k+2]<0,"paired signs");
        for(int j=0;j<2;j++) {
            for(int k=0;k<2;k++) p[m][j].w[k]=mul(p[m][j].w[k],sc);
            for(int k=0;k<3;k++) p[m][j].b[k]=mul(p[m][j].b[k],sc);
        }
    }
    /* Two menus; every tested circle may be used in the finite witness. */
    for(int mode=0;mode<2;mode++) for(int j=0;j<=(mode?90:38);j++) {
        I v=mode?rat(j,100):rat(91*j,3800);
        I N=mul(add(rat(3,1),sq(v)),rat(1,4));
        I P=divi(sub(sub(rat(2,1),v),N),r3);
        I k2=sub(sub(N,sq(v)),sq(P));
        need(k2.l>0 && P.l>0 && v.l>=0 && v.h<=S,"circle domain");
        I K=sqrt_i(k2);
        need(add(sub(add(N,one),mul(v,rat(1,2))),mul(r3,K)).h<3*S,"other tips");
        for(int m=0;m<3;m++) for(int t=0;t<2;t++) {
            Point x=p[m][t]; I D[3]; contact_dots(x,D);
            for(int k=0;k<3;k++) {
                I B=sqrt_i(add(sq(x.b[(k+1)%3]),sq(x.b[(k+2)%3])));
                I d2=add(add(norm2(x),N),times(sub(add(mul(P,abs_i(x.b[k])),mul(K,B)),mul(D[k],v)),2));
                need(d2.h<3*S,"pair vs circle");
            }
        }
        I h=sub(H,v);
        ring[nr++]=(Ring){P,K,h,mid(P),mid(K),mid(h)};
    }
    for(int m=0;m<3;m++) for(int t=0;t<2;t++) {
        Point x=p[m][t]; I n=norm2(x),d[3]; contact_dots(x,d);
        need(n.h<S,"pair norm");
        for(int k=0;k<3;k++) {
            need(sub(n,times(d[k],2)).h<2*S,"pair vs contact");
            need(add(add(n,d[k]),mul(r3,abs_i(x.b[k]))).h<2*S,"pair vs tip");
        }
        for(int h=0;h<3;h++) for(int z=0;z<2;z++) for(int j=0;j<6;j++) {
            if(h==m && z!=t && j==0) continue; /* exact edge attains worst sign */
            Point y=act(p[h][z],j,0);
            I q=w2(diff(x,y));
            for(int k=0;k<3;k++) q=add(q,sq(add(abs_i(x.b[k]),abs_i(y.b[k]))));
            need(q.h<3*S,"pair orbit compatibility");
        }
    }
    for(int m=0;m<(mutate?2:3);m++) for(int j=0;j<6;j++) for(int sg=0;sg<8;sg++) {
        edge[ne++]=(Edge){view(act(p[m][0],j,sg)),view(act(p[m][1],j,sg))};
    }
    printf("geometry OK: %d circle levels, %d orbit edges\n",nr,ne); fflush(stdout);
}

static Frame frame(const Z m[3]) {
    I u[3],s[3],b=one,f[3][3],c[3];
    for(int i=0;i<3;i++) { u[i]=(I){m[i],m[i]}; s[i]=sq(u[i]); b=add(b,s[i]); }
    for(int i=0;i<3;i++) {
        I M[3];
        for(int j=0;j<3;j++) {
            I x;
            if(i==j) x=sub(b,times(add(s[(i+1)%3],s[(i+2)%3]),2));
            else {
                I z=u[3-i-j]; if(j==(i+1)%3) z=neg(z);
                x=times(add(mul(u[i],u[j]),z),2);
            }
            M[j]=divi(x,b);
        }
        f[0][i]=M[0]; f[1][i]=add(mul(rat(-1,2),M[0]),mul(r,M[1]));
        f[2][i]=sub(mul(rat(-1,2),M[0]),mul(r,M[1])); c[i]=M[2];
    }
    Frame F;
    for(int j=0;j<3;j++) for(int i=0;i<3;i++) {
        F.g[j][0][i]=sub(f[j][i],c[i]);
        for(int k=1;k<3;k++) F.g[j][k][i]=sub(f[j][i],f[(j+k)%3][i]);
        for(int k=0;k<3;k++) F.d[j][k][i]=mid(F.g[j][k][i]);
    }
    return F;
}
static I dot(const I a[3],const I b[3]) {
    return add(add(mul(a[0],b[0]),mul(a[1],b[1])),mul(a[2],b[2]));
}
static bool win_i(const I g[3][3],const I b[3],I h,Z e) {
    return add(h,dot(g[0],b)).l>e && dot(g[1],b).l>e && dot(g[2],b).l>e;
}
static void regression(void) {
    I half=rat(1,2), zero=rat(0,1), ir2=divi(one,sqrt_i(rat(2,1)));
    I f[3][3]={{one,zero,zero},{neg(half),r,zero},{neg(half),neg(r),zero}};
    const Z center[3]={0,0,0}; Frame F=frame(center);
    for(int i=0;i<3;i++) {
        I b[2][3];
        for(int v=0;v<2;v++) {
            Z s=v?1:-1;
            b[v][0]=sub(mul(half,f[i][0]),times(mul(ir2,f[i][1]),s));
            b[v][1]=add(mul(half,f[i][1]),times(mul(ir2,f[i][0]),s));
            b[v][2]=i==0?times(half,s):zero;
            I L=i==0?zero:i==1?(v?half:rat(1,4)):mul(half,r);
            need(win_i(F.g[i],b[v],sub(H,L),0),"R2 base: strict matched wins");
        }
        for(int j=0;j<3;j++) {
            bool lose=false;
            for(int k=0;k<3;k++) if(k!=j) {
                /* A 60-degree spin sends f_j to -f_(j+2). */
                I g[3]; for(int t=0;t<3;t++) g[t]=sub(f[(k+2)%3][t],f[(j+2)%3][t]);
                if(dot(g,b[0]).h<0 || dot(g,b[1]).h<0) lose=true;
            }
            need(lose,"R2 spin: each label loses at one endpoint");
        }
    }
    puts("R2 regression OK: all three base pairs strict; 60-degree spin separates all");
}
static bool win_d(const double g[3][3],const View *a,double e) {
    for(int k=0;k<3;k++) {
        double r0=k?0:a->e;
        for(int j=0;j<3;j++) r0+=g[k][j]*a->d[j];
        if(!(r0>e)) return false;
    }
    return true;
}
static bool try_edges(const Frame *F,Z e) {
    double ed=(double)e/S;
    for(int m=0;m<ne;m++) for(int j=0;j<3;j++) {
        const View *a=&edge[m].a, *b=&edge[m].b;
        if(win_d(F->d[j],a,ed) && win_d(F->d[j],b,ed)
            && win_i(F->g[j],a->b,a->h,e) && win_i(F->g[j],b->b,b->h,e)) return true;
    }
    return false;
}
/* A potential angle is snapped to a signed rational half-angle direction. */
static bool angle(const I g[3][3],const Ring *v,int i,int sg,Z err,
                  const double a[3],const double b[3],const double c[3],double x,double y) {
    double e=(double)err/S;
    for(int j=0;j<3;j++) if(!(a[j]+b[j]*x+c[j]*y>e)) return false;
    if(!isfinite(x)||!isfinite(y)) return false;
    double q=fmin(1.,fabs(y)/(1.+fabs(x)));
    Z z=(Z)(q*(double)TANG+.5),m=TANG;
    need(z>=0 && z<=m,"rational direction index");
    I p[3]; p[i]=times(v->p,-sg);
    p[(i+1)%3]=mul(v->k,rat((x<0?-1:1)*(m*m-z*z),m*m+z*z));
    p[(i+2)%3]=mul(v->k,rat((y<0?-1:1)*2*m*z,m*m+z*z));
    return win_i(g,p,v->h,err);
}
static bool neighbor(const Frame *F,int j,int i,int sg,Z err) {
    const double (*g)[3]=F->d[j];
    double e=(double)err/S;
    int ix=(i+1)%3,iy=(i+2)%3;
    double norm[3]; for(int k=0;k<3;k++) norm[k]=sqrt(g[k][ix]*g[k][ix]+g[k][iy]*g[k][iy]);
    /* Even indices then odds: try a coarser menu first. */
    for(int parity=0;parity<2;parity++) for(int m=parity;m<nr;m+=2) {
        const Ring *v=&ring[m];
        double a[3],b[3],c[3]; bool possible=true;
        for(int k=0;k<3;k++) {
            a[k]=(k?0:v->dh)-sg*v->dp*g[k][i];
            b[k]=v->dk*g[k][ix]; c[k]=v->dk*g[k][iy];
            if(a[k]+v->dk*norm[k]<=e) possible=false;
        }
        if(!possible) continue;
        for(int k=0;k<3;k++) if(angle(F->g[j],v,i,sg,err,a,b,c,
            norm[k]>0?g[k][ix]/norm[k]:1.,norm[k]>0?g[k][iy]/norm[k]:0.)) return true;
        for(int k=0;k<3;k++) for(int t=k+1;t<3;t++) {
            double x=b[k]-b[t],y=c[k]-c[t],z=a[t]-a[k],d=x*x+y*y;
            if(d<=0 || z*z>d) continue;
            double l=sqrt(d-z*z)/d;
            if(angle(F->g[j],v,i,sg,err,a,b,c,x*z/d-y*l,y*z/d+x*l)
              ||angle(F->g[j],v,i,sg,err,a,b,c,x*z/d+y*l,y*z/d-x*l)) return true;
        }
    }
    return false;
}
static bool try_tips(const Frame *F,Z e) {
    I h=rat(3,20); /* H-L(-a_i/2) */
    for(int i=0;i<3;i++) for(int sg=-1;sg<=1;sg+=2) {
        I b=times(r,sg);
        bool ok=true,seen=false;
        for(int j=0;j<3;j++) {
            if(mul(b,F->g[j][1][i]).h < -e || mul(b,F->g[j][2][i]).h < -e) continue;
            seen=true;
            if(add(h,mul(b,F->g[j][0][i])).l<=e || !neighbor(F,j,i,sg,e)) { ok=false; break; }
        }
        if(ok&&seen) return true;
    }
    return false;
}
static void cover(I a[3]) {
    need(++boxes<=2000000,"box budget");
    Z m[3],d[3],s=0,t=0; int j=0;
    for(int i=0;i<3;i++) {
        Z u=abs_i(a[i]).l;
        if(1000*u>415*S) return;
        t+=u;
        m[i]=(a[i].l+a[i].h)/2;
        d[i]=mx(m[i]-a[i].l,a[i].h-m[i]);
        s+=d[i]*d[i];
        if(d[i]>d[j]) j=i;
    }
    if(t>S) return;
    Z err=4*up_sqrt(s);
    Frame F=frame(m);
    if(try_edges(&F,err)) { extras++; return; }
    if(try_tips(&F,err)) { shells++; return; }
    if(d[j]<=16) {
        fprintf(stderr,"unresolved center %.9f %.9f %.9f after %" PRIu64 " boxes\n",
                (double)m[0]/S,(double)m[1]/S,(double)m[2]/S,boxes);
        exit(1);
    }
    I b=a[j]; a[j].h=m[j]; cover(a);
    a[j]=(I){m[j],b.h}; cover(a); a[j]=b;
}
int main(int argc,char **argv) {
    bool mutate=argc==2 && strcmp(argv[1],"--mutate")==0;
    need(argc==1 || mutate,"usage: bottom_cert [--mutate]");
    geometry(mutate); regression();
    I a[3]={{-S/2,S/2},{-S/2,S/2},{-S/2,S/2}}; cover(a);
    printf("COVER OK: %" PRIu64 " boxes, %" PRIu64 " tip leaves, %" PRIu64 " orbit leaves\n",boxes,shells,extras);
    return 0;
}
