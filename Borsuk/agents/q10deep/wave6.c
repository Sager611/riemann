/* Exact outward intervals; the fixture and distance identities are in REVIEW_REQUEST2.md. */
#define main q10phase_main
#include "../q10phase/bottom_cert.c"
#undef main

static void shell_bounds(void) {
    const I D2=rat(196607,65536), L2=rat(769,1024);
    need(sub(times(add(L2,L2),2),D2).h<rat(1,225).l,"shell: midpoint");
    need(D2.l>sq(rat(173,100)).h && L2.h<sq(rat(13,15)).l,"shell: radii");
    need(sub(sq(rat(43,50)),add(sq(rat(13,20)),sq(rat(2,15)))).l>sq(rat(27,50)).h,"shell: height");
    I mixed=add(add(one,L2),mul(rat(23,16),rat(13,15)));
    need(mixed.h<D2.l,"corridor: mixed edge");
}

static void star(bool mutate) {
    enum { N=10, APEX=3, LEAF=4, PIN=7 };
    Point p[N]={0};
    p[0].w[0]=one;
    p[1].w[0]=p[2].w[0]=rat(-1,2);
    p[1].w[1]=rat(1,2); p[2].w[1]=rat(-1,2);
    p[APEX].b[2]=neg(one);
    I q=sqrt_i(rat(23,64));
    const int full_colour[N]={0,1,2,3,4,4,4,0,1,2};
    const Z cutoff=3*S-S/65536;
    for(int j=0;j<3;j++) {
        p[LEAF+j]=(Point){{{0,0},{0,0}},
                        {mul(q,p[j].w[0]),mul(mul(q,r3),p[j].w[1]),rat(5,8)}};
        p[PIN+j]=(Point){{mul(r,p[j].w[0]),mul(r,p[j].w[1])},{{0,0},{0,0},rat(1,2)}};
    }
    unsigned lost=0, forced=0;
    int edges=0,shorts=0;
    for(int i=0;i<N;i++) {
        I d[3],m[3]; contact_dots(p[i],d);
        for(int j=0;j<3;j++) {
            m[j]=add(mul(p[j].w[0],p[i].b[0]),mul(mul(r3,p[j].w[1]),p[i].b[1]));
        }
        I score=sub(add(imax(d[0],imax(d[1],d[2])),p[i].b[2]),imax(m[0],imax(m[1],m[2])));
        if(i<APEX || i>=PIN) {
            int owner=i<APEX?i:i-PIN;
            need(score.l>H.h,"star: fixed top");
            for(int j=0;j<3;j++) if(j!=owner) need(d[owner].l>d[j].h,"star: owner");
        } else {
            need(score.h<sub(H,rat(1,20480)).l,"star: deep");
            need(p[i].b[2].h<rat(7,10).l && norm2(p[i]).l>sq(rat(73,100)).h,"star: no extra loans");
            for(int j=0;j<2;j++) {
                I z=j?rat(1,2):r;
                need(abs_i(sub(p[i].b[2],z)).l>rat(3,100).h,"star: outside patches");
            }
            if(i>=LEAF) {
                need(norm2(p[i]).h<rat(769,1024).l,"star: leaf shell");
                for(int j=0;j<3;j++) if(j!=i-LEAF) need(m[i-LEAF].l>m[j].h,"star: leaf sector");
            }
        }
        for(int j=0;j<i;j++) {
            I d2=norm2(diff(p[i],p[j]));
            if(i<APEX || (i>=LEAF && j==APEX)) {
                need(d2.l<=3*S && d2.h>=3*S && d2.l>cutoff,"star: exact edge transcription");
                need(full_colour[i]!=full_colour[j],"star: full-list repair");
                edges++;
                if(j==APEX) {
                    if(i>=PIN && !(mutate && i==PIN)) lost|=1U<<(i-PIN);
                    if(i<PIN) forced|=1U<<(i-LEAF+3);
                }
            } else { need(d2.h<cutoff,"star: short pair"); shorts++; }
        }
    }
    printf("Star: %d exact edges, %d short pairs, apex A-mask %u, imposed B-mask %u\n",edges,shorts,lost,forced);
    need(edges==9 && shorts==36 && lost==7U && forced==56U && (lost|forced)==63U,"star: prescription falsification");
}

int main(int argc,char **argv) {
    const bool mutate=argc==2 && strcmp(argv[1],"--mutate")==0;
    need(argc==1 || mutate,"usage: wave6 [--mutate]");
    one=rat(1,1); H=rat(2,5); r3=sqrt_i(rat(3,1)); r=mul(r3,rat(1,2));
    shell_bounds();
    star(mutate);
    return 0;
}
