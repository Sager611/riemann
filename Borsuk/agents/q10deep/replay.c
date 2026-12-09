/* Reuse the exact outward integer intervals and R3 data, not its frame search. */
#define main q10phase_main
#include "../q10phase/bottom_cert.c"
#undef main

static void fixture11(bool remove_pin) {
    Point p[11]={0};
    p[0].w[0]=one;
    p[1].w[0]=p[2].w[0]=rat(-1,2);
    p[1].w[1]=rat(1,2); p[2].w[1]=rat(-1,2);
    I s=rat(1,500),t=sqrt_i(sub(rat(1,4),sq(s))),r11=sqrt_i(rat(11,1));
    for(int k=0;k<2;k++) {
        Z sig=k?-1:1;
        p[3+k]=(Point){{s,{0,0}},{t,mul(r11,rat(sig,4)),rat(sig,4)}};
        for(int j=0;j<3;j++) {
            I lambda=rat(37,50),d=mul(lambda,p[j].w[0]);
            I rhs=add(sub(rat(12399,10000),mul(rat(7,10),t)),
                      add(rat(3*sig,20),times(mul(s,d),2)));
            I b=mul(r11,rat(1,2));
            I Q=mul(sub(sqrt_i(add(sq(b),mul(rat(4,1),rhs))),b),rat(1,2));
            p[5+3*k+j]=(Point){{d,mul(lambda,p[j].w[1])},
                               {rat(-7,20),times(Q,-sig),rat(3,10)}};
        }
    }
    const Z cutoff=3*S-S/65536;
    int edges=0,shorts=0;
    unsigned deleted[2]={0,0};
    for(int i=0;i<11;i++) {
        I d[3]; contact_dots(p[i],d);
        I m=imax(p[i].b[0],add(mul(rat(-1,2),p[i].b[0]),
                               mul(mul(r3,rat(1,2)),abs_i(p[i].b[1]))));
        I score=sub(add(imax(d[0],imax(d[1],d[2])),p[i].b[2]),m);
        if(i==3 || i==4) {
            need(sub(sub(H,rat(1,20480)),score).l>0,"11: deep");
            need(sub(p[i].b[0],add(mul(rat(-1,2),p[i].b[0]),
                                   mul(mul(r3,rat(1,2)),abs_i(p[i].b[1])))).l>0,"11: B0");
            need(abs_i(p[i].b[2]).h==S/4,"11: outside patches by height");
        } else {
            const int j=i<3?i:(i-5)%3;
            need(sub(score,H).l>0,"11: top");
            for(int k=0;k<3;k++) if(k!=j) need(d[j].l>d[k].h,"11: owner");
            if(i>=5) need(norm2(p[i]).h<S,"11: pin norm");
        }
        for(int j=0;j<i;j++) {
            I d2=norm2(diff(p[i],p[j]));
            const bool edge=i<3 || (i==4 && j==3) || (i>=5 && j==3+(i-5)/3);
            if(edge) {
                /* Equality follows from the defining roots; intervals check transcription. */
                need(d2.l<=3*S && d2.h>=3*S && d2.l>cutoff,"11: designated edge");
                if(i>=5 && !(remove_pin && i==5)) deleted[j-3]|=1U<<((i-5)%3);
                edges++;
            } else { need(d2.h<cutoff,"11: short pair"); shorts++; }
        }
    }
    printf("11 fixture: %d edges, %d short; deleted masks %u,%u\n",edges,shorts,deleted[0],deleted[1]);
    need(edges==10 && shorts==45 && deleted[0]==7U && deleted[1]==7U,"11: graph/lists");
}

static void r3_cap(void) {
    const Z cap=3*S-S/32768;
    Point p[3][2]={0};
    for(int m=0;m<3;m++) {
        for(int j=0;j<2;j++) {
            const Z *v=raw[m][j];
            p[m][j]=(Point){{rat(v[0],1000000),rat(v[1],1000000)},
                            {rat(v[2],1000000),rat(v[3],1000000),rat(v[4],1000000)}};
        }
        I a=sqrt_i(divi(rat(3,1),norm2(diff(p[m][0],p[m][1]))));
        for(int t=0;t<2;t++) {
            for(int j=0;j<2;j++) p[m][t].w[j]=mul(p[m][t].w[j],a);
            for(int j=0;j<3;j++) p[m][t].b[j]=mul(p[m][t].b[j],a);
        }
    }
    Z worst=0; int tests=0;
    for(int j=0;j<nr;j++) {
        I v=sub(H,ring[j].h),P=ring[j].p,K=ring[j].k,N=mul(add(rat(3,1),sq(v)),rat(1,4));
        I base=add(one,N);
        I other=add(sub(base,mul(v,rat(1,2))),mul(r3,K));
        worst=mx(worst,other.h); tests++;
        for(int m=0;m<3;m++) for(int t=0;t<2;t++) {
            Point x=p[m][t]; I d[3]; contact_dots(x,d);
            for(int k=0;k<3;k++) {
                I B=sqrt_i(add(sq(x.b[(k+1)%3]),sq(x.b[(k+2)%3])));
                I q=add(add(norm2(x),N),times(sub(add(mul(P,abs_i(x.b[k])),mul(K,B)),mul(v,d[k])),2));
                worst=mx(worst,q.h); tests++;
            }
        }
    }
    for(int m=0;m<3;m++) for(int t=0;t<2;t++) {
        Point x=p[m][t]; I d[3]; contact_dots(x,d);
        for(int k=0;k<3;k++) {
            worst=mx(worst,add(add(add(one,norm2(x)),d[k]),mul(r3,abs_i(x.b[k]))).h); tests++;
        }
        for(int h=0;h<3;h++) for(int j=0;j<6;j++) {
            Point y=act(p[h][t],j,0);
            I q=w2(diff(x,y));
            for(int k=0;k<3;k++) q=add(q,sq(add(abs_i(x.b[k]),abs_i(y.b[k]))));
            worst=mx(worst,q.h); tests++;
        }
    }
    need(tests==2596 && worst<cap,"R3 reserve cap");
    printf("R3: %d interval upper bounds <= %" PRId64 "/%" PRId64 " < C\n",tests,worst,S);
}

static void mycielski(void) {
    I r5=sqrt_i(rat(5,1)),k=mul(add(one,r5),rat(1,4));
    I R=sqrt_i(divi(rat(3,1),times(add(one,k),2)));
    I a=divi(sub(rat(2,1),sq(R)),times(mul(k,R),2));
    I b=sqrt_i(sub(rat(3,4),sq(a)));
    I co=mul(sub(r5,one),rat(1,4)),sin1=sqrt_i(sub(one,sq(co))),sin2=sqrt_i(sub(one,sq(k)));
    I cosines[5]={one,co,neg(k),neg(k),co},sines[5]={{0,0},sin1,sin2,neg(sin2),neg(sin1)};
    Point p[14]={0};
    p[0].w[0]=one;
    p[1].w[0]=p[2].w[0]=rat(-1,2);
    p[1].w[1]=rat(1,2); p[2].w[1]=rat(-1,2);
    p[3].b[2]=neg(one);
    need(a.l>rat(79,100).h && a.h<rat(4,5).l && b.l>rat(33,100).h && b.h<rat(36,100).l,"M: radii");
    for(int i=0;i<5;i++) {
        p[4+i]=(Point){{{0,0},{0,0}},{mul(R,cosines[i]),mul(R,sines[i]),{0,0}}};
        p[9+i]=(Point){{neg(b),{0,0}},{mul(a,cosines[i]),mul(a,sines[i]),rat(1,2)}};
    }
    const int f[14]={3,4,5,2,2,0,0,1,1,4,0,0,1,1};
    int edges=0,shorts=0;
    for(int i=0;i<14;i++) for(int j=0;j<i;j++) {
        int gap=(i-j)%5;
        bool edge=i<3 || (i>=9&&j==3) || (i>=4&&j>=4&&j<9&&(gap==2||gap==3));
        I d=norm2(diff(p[i],p[j]));
        if(edge) {
            need(d.l<=3*S && d.h>=3*S && d.l>3*S-S/65536,"M: edge");
            need(f[i]!=f[j],"M: repair"); edges++;
        } else { need(d.h<rat(14,5).l,"M: short pair"); shorts++; }
    }
    need(edges==23 && shorts==68,"M: graph");
    printf("Mycielski: %d edges, %d short; one-loan repair checked\n",edges,shorts);
}

int main(int argc,char **argv) {
    const bool mutate=argc==2 && strcmp(argv[1],"--mutate")==0;
    need(argc==1 || mutate,"usage: replay [--mutate]");
    geometry(false);
    fixture11(mutate);
    r3_cap();
    mycielski();
    return 0;
}
