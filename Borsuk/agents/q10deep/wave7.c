/* Outward integer intervals, exact rotations. No floating-point decisions. */
#define main q10phase_main
#include "../q10phase/bottom_cert.c"
#undef main

typedef struct { I v[5]; } Vec;
typedef struct { int i,j; Z t; } Turn;
static const Turn turns[10]={{0,4,33785},{0,3,-16286},{0,2,30051},{0,1,-4893},
                            {1,4,-1215252},{1,3,-35698},{1,2,-13191},
                            {2,4,-109239},{2,3,66697},{3,4,-117670}};
static const Z cutoff=3*S-S/65536;

static Vec contact(int i) {
    return (Vec){{i?rat(-1,2):one,i?mul(r3,rat(i==1?1:-1,2)):rat(0,1),{0,0},{0,0},{0,0}}};
}
static I distance(Vec a,Vec b) {
    I d={0,0}; for(int i=0;i<5;i++) d=add(d,sq(sub(a.v[i],b.v[i]))); return d;
}
static Vec scale(Vec a,I s) {
    for(int i=0;i<5;i++) a.v[i]=mul(s,a.v[i]); return a;
}
static Vec rotate(Vec x,int i,int j,I co,I si) {
    I p=x.v[i],q=x.v[j];
    x.v[i]=sub(mul(co,p),mul(si,q)); x.v[j]=add(mul(si,p),mul(co,q));
    return x;
}
static Vec copy27(Vec x) {
    for(int k=9;k>=0;k--) {
        Turn p=turns[k]; const Z den=100000, n=p.t<0?-p.t:p.t;
        bool inv=n>den;
        I t=inv?rat(p.t<0?-den:den,n):rat(p.t,den),u=sq(t),d=add(one,u),v=sub(one,u);
        x=rotate(x,p.i,p.j,divi(inv?neg(v):v,d),divi(times(t,2),d));
    }
    return x;
}
static void fixtures(Vec s[10],Vec f[14],Vec b[27]) {
    I r5=sqrt_i(rat(5,1)),k=mul(add(one,r5),rat(1,4));
    I R=sqrt_i(divi(rat(3,1),times(add(one,k),2)));
    I a=divi(sub(rat(2,1),sq(R)),times(mul(k,R),2)), w=sqrt_i(sub(rat(3,4),sq(a)));
    I co=mul(sub(r5,one),rat(1,4)),sin1=sqrt_i(sub(one,sq(co))),sin2=sqrt_i(sub(one,sq(k)));
    I cs[5]={one,co,neg(k),neg(k),co},sn[5]={{0,0},sin1,sin2,neg(sin2),neg(sin1)};
    I q=sqrt_i(rat(23,64)), rho=rat(1,50), r27=sqrt_i(sub(rat(3,4),mul(sq(rho),rat(1,2))));
    for(int j=0;j<3;j++) {
        s[j]=f[j]=b[j]=contact(j);
        s[4+j]=(Vec){{{0,0},{0,0},mul(q,s[j].v[0]),mul(q,s[j].v[1]),rat(5,8)}};
        s[7+j]=scale(s[j],r); s[7+j].v[4]=rat(1,2);
    }
    f[3]=s[3]=(Vec){{{0,0},{0,0},{0,0},{0,0},{-S,-S}}};
    for(int i=0;i<5;i++) {
        f[4+i]=(Vec){{{0,0},{0,0},mul(R,cs[i]),mul(R,sn[i]),{0,0}}};
        f[9+i]=(Vec){{neg(w),{0,0},mul(a,cs[i]),mul(a,sn[i]),rat(1,2)}};
    }
    for(int j=0;j<14;j++) f[j]=rotate(f[j],1,3,rat(9999,10001),rat(200,10001));
    const Z raw[6][2]={{5,0},{-5,0},{0,5},{0,-5},{3,4},{-3,-4}};
    for(int i=0;i<2;i++) for(int j=0;j<6;j++) {
        Vec x={0},y={0}; I d1=mul(rho,rat(raw[j][0],5)),d2=mul(rho,rat(raw[j][1],5));
        x.v[0]=d1; x.v[1]=d2; x.v[2+i]=r27;
        y.v[2+i]=neg(r27); y.v[2+(i+1)%3]=d1; y.v[2+(i+2)%3]=d2;
        b[3+12*i+j]=x; b[9+12*i+j]=y;
    }
}
static void mixed(bool mutate) {
    Vec s[10]={0},f[14]={0},b[27]={0}; fixtures(s,f,b);
    int far=0,shorts=0;
    for(int i=0;i<10;i++) for(int j=0;j<14;j++) {
        I q=distance(s[i],f[j]);
        bool edge=(i==0&&j>0&&j<3)||(j==0&&i>0&&i<3)||(i==3&&j>=9)||(j==3&&i>=4);
        if(edge) { need(q.l<=3*S && q.h>=3*S && q.l>cutoff,"star/14 edge transcription"); far++; }
        else { need(q.h<cutoff,"star/14 short"); shorts++; }
    }
    need(far==15 && shorts==125,"star/14 pairs");
    Z largest=0; int n=0;
    for(int i=0;i<27;i++) {
        Vec p=mutate?b[i]:copy27(b[i]);
        for(int j=0;j<10;j++) { largest=mx(largest,distance(p,s[j]).h); n++; }
        for(int j=0;j<14;j++) { largest=mx(largest,distance(p,f[j]).h); n++; }
    }
    printf("Star/14 cross %d far, %d short; 27 cross %d, max upper %" PRId64 "/%" PRId64 "\n",far,shorts,n,largest,S);
    need(n==648 && largest<rat(299,100).l,"27/union cross margin");
    Vec c=copy27(b[0]);
    need(add(add(sq(c.v[2]),sq(c.v[3])),sq(c.v[4])).l>rat(1,100).h,"27 contact plane changed");
}
static I ring_f(I t,I co) {
    I q=sub(sub(rat(2,1),times(t,2)),sq(t));
    return sub(sub(rat(5,1),mul(rat(8,1),t)),times(mul(q,sub(one,co)),2));
}
static void ring_bounds(void) {
    I lo=rat(1279,2048),hi=rat(5,8),co={0,0};
    for(int i=0;i<4;i++) co=sqrt_i(mul(add(one,co),rat(1,2)));
    need(co.l>rat(199,200).h && co.h<S && ring_f(lo,co).l>0 && ring_f(hi,co).h<0,"ring: strict bracket");
    I cos3=sub(mul(rat(4,1),mul(sq(co),co)),times(co,3));
    need(times(mul(rat(23,64),sub(co,cos3)),2).l>S/65536,"ring: no extra chords at D_*");
    I incompatible=add(add(rat(7,4),lo),times(mul(mul(rat(79,100),sqrt_i(rat(23,64))),co),2));
    need(incompatible.l>rat(33,10).h,"ring: replacing the mixed leaves is inadmissible");
    puts("Ring: root, chord gap and clone incompatibility checked");
}
int main(int argc,char **argv) {
    const bool mutate=argc==2 && strcmp(argv[1],"--mutate")==0;
    need(argc==1 || mutate,"usage: wave7 [--mutate]");
    one=rat(1,1); H=rat(2,5); r3=sqrt_i(rat(3,1)); r=mul(r3,rat(1,2));
    mixed(mutate); ring_bounds(); return 0;
}
