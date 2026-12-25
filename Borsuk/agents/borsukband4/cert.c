/* cert.c: certificate 1 for (*) of PROOF.md, section 5, on all contact boxes of a data file.
   For every contact triangle in a box and all points x, x' of the outer body with a common colour of the fan,
   |x - x'|^2 <= max(rho, printed bound) < LIMIT. Units: unit distance = sqrt 3.
   Method: X(s, zeta, rho, sigma, delta) is enclosed by second-order interval jets; for each pair of cells and each colour
   D <= D_c + sum |dD| + (P1+P1')^2 + (P2+P2')(N+N')   (section 6).
   build: clang -O3 -std=c11 -ffp-contract=off -o cert cert.c -lm
   usage: cert fans.txt LIMIT [box id]          exit code 0 iff every tested box passes */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define EPS 1e-9
typedef struct{double a,b;} I;
static inline double dn(double x){return x-fabs(x)*4.5e-16-1e-300;} static inline double up(double x){return x+fabs(x)*4.5e-16+1e-300;}
static inline I iv(double a,double b){I r={a,b};return r;} static inline I pt(double x){return iv(x,x);}
static inline I add(I x,I y){return iv(dn(x.a+y.a),up(x.b+y.b));} static inline I sub(I x,I y){return iv(dn(x.a-y.b),up(x.b-y.a));}
static inline I neg(I x){return iv(-x.b,-x.a);}
static inline I mul(I x,I y){double p=x.a*y.a,q=x.a*y.b,r=x.b*y.a,s=x.b*y.b;double lo=fmin(fmin(p,q),fmin(r,s)),hi=fmax(fmax(p,q),fmax(r,s));return iv(dn(lo),up(hi));}
static inline I sqr(I x){double p=x.a*x.a,q=x.b*x.b;if(x.a<=0&&x.b>=0)return iv(0,up(fmax(p,q)));return iv(dn(fmin(p,q)),up(fmax(p,q)));}
static I inv(I x){if(x.a<=0){fprintf(stderr,"division\n");exit(3);}return iv(dn(1/x.b),up(1/x.a));}
/* library functions: assumed accurate to 4 ulp */
static inline double d4(double x){return x-fabs(x)*2e-15-1e-300;} static inline double u4(double x){return x+fabs(x)*2e-15+1e-300;}
static I isqrt(I x){if(x.a<0){fprintf(stderr,"sqrt\n");exit(3);}return iv(d4(sqrt(x.a)),u4(sqrt(x.b)));}
static I icos(I x){ /* arguments in [-10,10] */ double lo=fmin(cos(x.a),cos(x.b)),hi=fmax(cos(x.a),cos(x.b));int k;for(k=-4;k<=4;k++){double m=k*M_PI;if(m>=x.a-1e-12&&m<=x.b+1e-12){if(k%2==0)hi=1;else lo=-1;}}return iv(fmax(-1,d4(lo)-1e-16),fmin(1,u4(hi)+1e-16));}
static I isin(I x){return icos(sub(x,iv(dn(M_PI/2),up(M_PI/2))));}
static I iacos(I x){if(x.a<=-1||x.b>=1){fprintf(stderr,"acos\n");exit(3);}return iv(d4(acos(x.b)),u4(acos(x.a)));}
static I iatan(I x){return iv(d4(atan(x.a)),u4(atan(x.b)));}
static I iexp(I x){return iv(d4(exp(x.a)),u4(exp(x.b)));}
#define NV 5
#define NH 15
typedef struct{I v,g[NV],h[NH];} J; static int HX[NV][NV];
static J jc(I c){J r;int k;r.v=c;for(k=0;k<NV;k++)r.g[k]=pt(0);for(k=0;k<NH;k++)r.h[k]=pt(0);return r;}
static J jadd(J x,J y){int k;x.v=add(x.v,y.v);for(k=0;k<NV;k++)x.g[k]=add(x.g[k],y.g[k]);for(k=0;k<NH;k++)x.h[k]=add(x.h[k],y.h[k]);return x;}
static J jneg(J x){int k;x.v=neg(x.v);for(k=0;k<NV;k++)x.g[k]=neg(x.g[k]);for(k=0;k<NH;k++)x.h[k]=neg(x.h[k]);return x;}
static J jsub(J x,J y){return jadd(x,jneg(y));}
static J jmul(J x,J y){J r;int k,l;r.v=mul(x.v,y.v);for(k=0;k<NV;k++)r.g[k]=add(mul(x.g[k],y.v),mul(x.v,y.g[k]));for(k=0;k<NV;k++)for(l=k;l<NV;l++){int q=HX[k][l];r.h[q]=add(add(mul(x.h[q],y.v),mul(x.v,y.h[q])),add(mul(x.g[k],y.g[l]),mul(x.g[l],y.g[k])));}return r;}
static J jfun(J x,I f,I f1,I f2){J r;int k,l;r.v=f;for(k=0;k<NV;k++)r.g[k]=mul(f1,x.g[k]);for(k=0;k<NV;k++)for(l=k;l<NV;l++){int q=HX[k][l];I gg=k==l?sqr(x.g[k]):mul(x.g[k],x.g[l]);r.h[q]=add(mul(f1,x.h[q]),mul(f2,gg));}return r;}
static J jsin(J x){I s=isin(x.v),c=icos(x.v);return jfun(x,s,c,neg(s));} static J jcos(J x){I s=isin(x.v),c=icos(x.v);return jfun(x,c,neg(s),neg(c));}
static J jsqrt(J x){I s=isqrt(x.v),i=inv(s);I f1=mul(pt(0.5),i);I f2=neg(mul(pt(0.25),mul(i,sqr(i))));return jfun(x,s,f1,f2);}
static J jinv(J x){I i=inv(x.v),i2=sqr(i);return jfun(x,i,neg(i2),mul(pt(2),mul(i,i2)));}
static J jacos(J x){/* f'=-(1-x^2)^(-1/2), f''=-x(1-x^2)^(-3/2) */I w=sub(pt(1),sqr(x.v)),s=inv(isqrt(w));return jfun(x,iacos(x.v),neg(s),neg(mul(x.v,mul(s,sqr(s)))));}
static J jatan(J x){I w=inv(add(pt(1),sqr(x.v)));return jfun(x,iatan(x.v),w,neg(mul(pt(2),mul(x.v,sqr(w)))));}
static J jexp(J x){I e=iexp(x.v);return jfun(x,e,e,e);}
static const int PL[6][2]={{0,1},{0,2},{1,0},{1,2},{2,0},{2,1}}; static const int SG[6]={-1,1,1,-1,-1,1};
static int n0,n1,nz,C,L;static double lam,dl,cen[3],hf[3]; /* the current box */
static I DEG;
/* X as jets in normalised variables u in [-1,1]^5 ; full=1: over the whole box, 0: at the centre */
static void Xjet(int p,int t,int i,int j,const double*pc,const double*ph,int full,J X[3]){
  double ns=t?n1:n0;I c[5],h[5];/* centres and half sizes as intervals */
  c[0]=mul(pt(2*i+1),inv(pt(2*ns)));h[0]=inv(pt(2*ns));I hz=mul(iv(dn(M_PI/2),up(M_PI/2)),inv(pt(2.0*nz)));c[1]=mul(pt(2*j+1),hz);h[1]=hz;
  int k;for(k=0;k<3;k++){c[2+k]=pt(pc[k]);h[2+k]=pt(ph[k]);}
  J V[5];for(k=0;k<5;k++){V[k]=jc(full?add(c[k],mul(iv(-1,1),h[k])):c[k]);V[k].g[k]=h[k];}
  if(full){if(V[1].v.a<0)V[1].v.a=0;}
  J s=V[0],z=V[1],ro=V[2],d2=jc(DEG);J sg=jmul(V[3],d2),de=jmul(V[4],d2);J half=jc(pt(0.5)),one=jc(pt(1));I PI=iv(dn(M_PI),up(M_PI));J pi=jc(PI);
  J t1=jmul(half,jadd(sg,de)),t2=jmul(half,jsub(sg,de));int l=PL[p][0],m=PL[p][1];
  J wl=l==0?jc(pt(0)):l==1?t1:jneg(t2);J wc=jadd(wl,pi);J al;if((l==0&&m==1)||(l==1&&m==0))al=jsub(pi,t1);else if((l==0&&m==2)||(l==2&&m==0))al=jsub(pi,t2);else al=jsub(sg,pi);
  /* cap radius: cos(etam)=(3-2rho)/(2rho)=1.5/rho-1 */
  J em=jacos(jsub(jmul(jc(pt(1.5)),jinv(ro)),one));J cz=jcos(z),sz=jsin(z),eta;
  if(t==0)eta=jmul(em,s);else{J cot=jmul(jcos(al),jinv(jsin(al)));J ex=jsub(jc(mul(PI,pt(0.5))),jatan(jmul(cz,cot)));J G=jmul(jsub(jexp(jmul(jc(pt(lam)),s)),one),jc(inv(sub(iexp(pt(lam)),pt(1)))));eta=jadd(em,jmul(jsub(ex,em),G));}
  J ce=jcos(eta),se=jsin(eta),sr=jsqrt(ro),r;
  if(t==1)r=sr;else{J e=jneg(jmul(sr,ce));r=jadd(e,jsqrt(jadd(jmul(e,e),jsub(jc(pt(3)),ro))));}
  J q=jmul(se,cz);if(SG[p]<0)q=jneg(q);J cw=jcos(wc),sw=jsin(wc);
  X[0]=jmul(r,jsub(jmul(ce,cw),jmul(q,sw)));X[1]=jmul(r,jadd(jmul(ce,sw),jmul(q,cw)));X[2]=jmul(r,jmul(se,sz));}
/* per cell data: X centre, first derivatives (normalised), P1, P2, N */
typedef struct{double X[3],d[5][3],P1,P2,N;} CD;
static double mid(I x){return 0.5*(x.a+x.b);} static double mag(I x){return fmax(fabs(x.a),fabs(x.b));} static double wid(I x){return x.b-x.a;}
static void celldata(int p,int t,int i,int j,const double*pc,const double*ph,CD*o){J X[3];int k,l,m;Xjet(p,t,i,j,pc,ph,0,X);double wmax=0;for(m=0;m<3;m++){o->X[m]=mid(X[m].v);wmax=fmax(wmax,wid(X[m].v));for(k=0;k<5;k++){o->d[k][m]=mid(X[m].g[k]);wmax=fmax(wmax,wid(X[m].g[k]));}}
  if(wmax>1e-11){fprintf(stderr,"centre enclosure too wide %g\n",wmax);exit(3);}
  double p1=0;for(k=0;k<32;k++){double q=0;for(m=0;m<3;m++){double y=0;for(l=0;l<5;l++)y+=(k>>l&1?1:-1)*o->d[l][m];q+=y*y;}p1=fmax(p1,q);}p1=sqrt(p1);
  Xjet(p,t,i,j,pc,ph,1,X);double p2=0,nn=0;for(k=0;k<5;k++)for(l=k;l<5;l++){double q=0;for(m=0;m<3;m++){double y=mag(X[m].h[HX[k][l]]);q+=y*y;}p2+=(k==l?1:2)*sqrt(q);}for(m=0;m<3;m++){double y=mag(X[m].v);nn+=y*y;}
  o->P2=p2*(1+1e-12)+1e-12;o->P1=(p1+p2)*(1+1e-12)+1e-11;o->N=sqrt(nn)*(1+1e-12);if(o->N>1.0001*sqrt(pc[0]+ph[0]))o->N=1.0001*sqrt(pc[0]+ph[0]);}
typedef struct{int n;double *X[3],*d[5][3],*P1,*P2,*N;} SOA;
static void soa(SOA*S,const CD*D,const int*id,int n){int k,m,i;S->n=n;double*b=malloc(sizeof(double)*n*21);double*q=b;for(m=0;m<3;m++){S->X[m]=q;q+=n;}for(k=0;k<5;k++)for(m=0;m<3;m++){S->d[k][m]=q;q+=n;}S->P1=q;q+=n;S->P2=q;q+=n;S->N=q;for(i=0;i<n;i++){const CD*o=&D[id[i]];for(m=0;m<3;m++)S->X[m][i]=o->X[m];for(k=0;k<5;k++)for(m=0;m<3;m++)S->d[k][m][i]=o->d[k][m];S->P1[i]=o->P1;S->P2[i]=o->P2;S->N[i]=o->N;}}
static inline double bound(const CD*a,const CD*b,double c){double e0=a->X[0]-b->X[0],e1=a->X[1]-b->X[1],ea=a->X[2]-c*b->X[2],eb=b->X[2]-c*a->X[2];double A=e0*e0+e1*e1+a->X[2]*ea+b->X[2]*eb;double G=0;int k;
  for(k=0;k<2;k++){G+=fabs(a->d[k][0]*e0+a->d[k][1]*e1+a->d[k][2]*ea)+fabs(-b->d[k][0]*e0-b->d[k][1]*e1+b->d[k][2]*eb);}for(k=2;k<5;k++)G+=fabs((a->d[k][0]-b->d[k][0])*e0+(a->d[k][1]-b->d[k][1])*e1+a->d[k][2]*ea+b->d[k][2]*eb);double p=a->P1+b->P1;return A+2*G+p*p+(a->P2+b->P2)*(a->N+b->N)+EPS;}
#define SR 2
#define SS 3
#define SD 3
/* one box; returns the number of failing pairs, stores the largest bound */
static long check(const int*f,const int*g,double limit,double*sup,long*pairs,long*fine){
  int i,j,k,q=0,p,t,(*id)[4]=malloc(sizeof(int)*4*C);
  for(p=0;p<6;p++)for(t=0;t<2;t++)for(i=0;i<(t?n1:n0);i++)for(j=0;j<nz;j++){id[q][0]=p;id[q][1]=t;id[q][2]=i;id[q][3]=j;q++;}
  double*cs=malloc(sizeof(double)*(2*L+1));for(k=0;k<=2*L;k++)cs[k]=cos(k*dl*M_PI/180);
  /* cell data for the whole box and for SR x SS x SD contact sub-boxes */
  const int S[3]={SR,SS,SD};int ns=SR*SS*SD;CD*full=malloc(sizeof(CD)*C),*sb=malloc(sizeof(CD)*(size_t)C*ns);
  for(i=0;i<C;i++)celldata(id[i][0],id[i][1],id[i][2],id[i][3],cen,hf,&full[i]);
  int a,b,c;for(a=0;a<SR;a++)for(b=0;b<SS;b++)for(c=0;c<SD;c++){int w=(a*SS+b)*SD+c;double pc[3],ph[3];int x[3]={a,b,c};
    for(k=0;k<3;k++){ph[k]=hf[k]/S[k]*(1+1e-9);pc[k]=cen[k]-hf[k]+(2*x[k]+1)*hf[k]/S[k];}
    for(i=0;i<C;i++)celldata(id[i][0],id[i][1],id[i][2],id[i][3],pc,ph,&sb[(size_t)w*C+i]);}
  double worst=0;long np=0,nf=0,bad=0;int cl,*li=malloc(sizeof(int)*C);double*cc=malloc(sizeof(double)*C),*bd=malloc(sizeof(double)*C);
  for(cl=1;cl<=3;cl++){ /* 1: colours 1 and 0; 2: colours 2 and 4; 3: colour 3 */
    int n=0;for(i=0;i<C;i++){int in=cl==1?f[i]>=0:cl==2?g[i]>=0:(f[i]>0?f[i]:0)+(g[i]>0?g[i]:0)<L;if(in)li[n++]=i;}
    SOA Q;soa(&Q,full,li,n);
    for(i=0;i<n;i++){int u=li[i];const CD*x=&full[u];int fu=f[u]>0?f[u]:0,gu=g[u]>0?g[u]:0;
      for(j=i;j<n;j++){int v=li[j],an;if(cl==1)an=f[u]+f[v];else if(cl==2)an=g[u]+g[v];
        else{int a1=fu,b1=L-gu,a2=f[v]>0?f[v]:0,b2=L-(g[v]>0?g[v]:0),gap=a2-b1>a1-b2?a2-b1:a1-b2;if(gap<0)gap=0;an=2*L-gap;}cc[j]=cs[an];}
      const double x0=x->X[0],x1=x->X[1],x2=x->X[2],pp=x->P1,p2=x->P2,nn=x->N;const double*X0=Q.X[0],*X1=Q.X[1],*X2=Q.X[2],*P1=Q.P1,*P2=Q.P2,*NN=Q.N;
      const double*d00=Q.d[0][0],*d01=Q.d[0][1],*d02=Q.d[0][2],*d10=Q.d[1][0],*d11=Q.d[1][1],*d12=Q.d[1][2],*d20=Q.d[2][0],*d21=Q.d[2][1],*d22=Q.d[2][2],*d30=Q.d[3][0],*d31=Q.d[3][1],*d32=Q.d[3][2],*d40=Q.d[4][0],*d41=Q.d[4][1],*d42=Q.d[4][2];const double(*dx)[3]=x->d;
      for(j=i;j<n;j++){double w=cc[j],e0=x0-X0[j],e1=x1-X1[j],ea=x2-w*X2[j],eb=X2[j]-w*x2,A=e0*e0+e1*e1+x2*ea+X2[j]*eb;
        double G=fabs(dx[0][0]*e0+dx[0][1]*e1+dx[0][2]*ea)+fabs(dx[1][0]*e0+dx[1][1]*e1+dx[1][2]*ea)+fabs(-d00[j]*e0-d01[j]*e1+d02[j]*eb)+fabs(-d10[j]*e0-d11[j]*e1+d12[j]*eb)
          +fabs((dx[2][0]-d20[j])*e0+(dx[2][1]-d21[j])*e1+dx[2][2]*ea+d22[j]*eb)+fabs((dx[3][0]-d30[j])*e0+(dx[3][1]-d31[j])*e1+dx[3][2]*ea+d32[j]*eb)+fabs((dx[4][0]-d40[j])*e0+(dx[4][1]-d41[j])*e1+dx[4][2]*ea+d42[j]*eb);
        double z=pp+P1[j];bd[j]=A+2*G+z*z+(p2+P2[j])*(nn+NN[j])+EPS;}
      np+=n-i;
      for(j=i;j<n;j++){if(bd[j]<limit-0.004){if(bd[j]>worst)worst=bd[j];continue;} /* otherwise test the sub-boxes */
        nf++;double w=0;int s;for(s=0;s<ns;s++){double y=bound(&sb[(size_t)s*C+u],&sb[(size_t)s*C+li[j]],cc[j]);if(!(y<=w))w=y;}if(w>worst)worst=w;if(!(w<limit))bad++;}}
    free(Q.X[0]);}
  free(id);free(cs);free(full);free(sb);free(li);free(cc);free(bd);*sup=worst;*pairs=np;*fine=nf;return bad;}
int main(int argc,char**argv){
  int k,l,q=0,i,j,nb,b,tested=0,failed=0;double all=0;if(argc<3){fprintf(stderr,"usage: cert fans.txt LIMIT [id]\n");return 3;}
  for(k=0;k<NV;k++)for(l=k;l<NV;l++){HX[k][l]=HX[l][k]=q++;}DEG=mul(iv(dn(M_PI),up(M_PI)),inv(pt(180)));
  double limit=atof(argv[2]);FILE*F=fopen(argv[1],"r");if(!F||fscanf(F,"%d",&nb)!=1){fprintf(stderr,"bad file\n");return 3;}
  for(b=0;b<nb;b++){char id[64];if(fscanf(F,"%63s %d %d %d %lf %lf %lf %lf %lf %lf %lf %lf",id,&n0,&n1,&nz,&lam,&dl,cen,cen+1,cen+2,hf,hf+1,hf+2)!=12){fprintf(stderr,"bad header\n");return 3;}
    for(k=0;k<3;k++)hf[k]=hf[k]*(1+1e-9)+1e-12; /* the decimal box lies inside the binary one */
    C=6*(n0+n1)*nz;L=(int)floor(90/dl+0.5);if(L*dl!=90){fprintf(stderr,"levels\n");return 3;}
    int*f=malloc(sizeof(int)*C),*g=malloc(sizeof(int)*C);for(i=0;i<6*(n0+n1);i++){if(fgetc(F)!='\n'){fprintf(stderr,"row\n");return 3;}
      for(j=0;j<nz;j++){f[i*nz+j]=fgetc(F)-35;g[i*nz+j]=fgetc(F)-35;int u=f[i*nz+j],v=g[i*nz+j];if(u<-1||v<-1||u>L||v>L||(u>0?u:0)+(v>0?v:0)>L){fprintf(stderr,"cell values\n");return 3;}}}
    if(argc>3&&strcmp(argv[3],id)){free(f);free(g);continue;}
    double sup;long np,nf,bad=check(f,g,limit,&sup,&np,&nf);tested++;if(bad)failed++;if(sup>all)all=sup;
    printf("%s rho %.6f+-%.6f sigma %.4f+-%.4f delta %.4f+-%.4f cells %d pairs %ld fine %ld bound %.6f %s",id,cen[0],hf[0],cen[1],hf[1],cen[2],hf[2],C,np,nf,sup,bad?"FAIL":"ok");if(bad)printf(" (%ld pairs)",bad);printf("\n");fflush(stdout);free(f);free(g);}
  printf("boxes tested %d, failed %d, largest bound %.6f, T = %.6f\n",tested,failed,all,sqrt(all/3));return failed||!tested;}
