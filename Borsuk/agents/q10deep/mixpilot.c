/* Float proposals only: find a strict short cross margin for a rotated 27 copy. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum { N=5, M=27, K=24 };
typedef double Vec[N];
typedef double Mat[N][N];
static Vec fixtures[K], bundle[M];
static int used;
static uint64_t seed=UINT64_C(0xde44a70291456bd9);
static double rng(void) {
    seed^=seed<<13; seed^=seed>>7; seed^=seed<<17;
    return (double)(seed>>11)/9007199254740992.0;
}
static void add(double x,double y,double u,double v,double z,int tilt) {
    if(tilt) {
        double cs=9999./10001.,sn=200./10001.,tmp=cs*y-sn*v;
        v=sn*y+cs*v; y=tmp;
    }
    double row[N]={x,y,u,v,z}; memcpy(fixtures[used++],row,sizeof(row));
}
static void points(void) {
    const double pi=acos(-1.),r=sqrt(.75),rho=.02;
    for(int j=0;j<3;j++) {
        double a=cos(2*pi*j/3),b=sin(2*pi*j/3); bundle[j][0]=a; bundle[j][1]=b;
        add(a,b,0,0,0,0); add(a,b,0,0,0,1);
        add(r*a,r*b,0,0,.5,0); add(0,0,sqrt(23.)*a/8,sqrt(23.)*b/8,.625,0);
    }
    add(0,0,0,0,-1,0);
    double k=(1+sqrt(5.))/4,R=sqrt(3/(2*(1+k))),a=(2-R*R)/(2*k*R),b=sqrt(.75-a*a);
    for(int j=0;j<5;j++) {
        double x=cos(2*pi*j/5),y=sin(2*pi*j/5);
        add(0,0,R*x,R*y,0,1); add(-b,0,a*x,a*y,.5,1);
    }
    const double u[6][2]={{1,0},{-1,0},{0,1},{0,-1},{.6,.8},{-.6,-.8}};
    double rb=sqrt(.75-rho*rho/2);
    for(int i=0;i<2;i++) for(int j=0;j<6;j++) {
        double *x=bundle[3+12*i+j],*y=bundle[9+12*i+j];
        x[0]=rho*u[j][0]; x[1]=rho*u[j][1]; x[2+i]=rb;
        y[2+i]=-rb; y[2+(i+1)%3]=rho*u[j][0]; y[2+(i+2)%3]=rho*u[j][1];
    }
}
static void turn(Mat q,int i,int j,double angle) {
    double a=cos(angle),b=sin(angle);
    for(int k=0;k<N;k++) {
        double p=q[i][k],t=q[j][k]; q[i][k]=a*p-b*t; q[j][k]=b*p+a*t;
    }
}
static double score(Mat q,double *worst) {
    double loss=0; *worst=0;
    for(int i=0;i<M;i++) {
        Vec u={0};
        for(int k=0;k<N;k++) for(int j=0;j<N;j++) u[k]+=q[k][j]*bundle[i][j];
        for(int t=0;t<used;t++) {
            double d=0;
            for(int k=0;k<N;k++) { double s=u[k]-fixtures[t][k]; d+=s*s; }
            *worst=fmax(*worst,d); double e=fmax(0,d-2.984); loss+=e*e;
        }
    }
    return loss;
}
static void factors(Mat q) {
    /* Reduce to I by left rotations; reconstruct by inverse rotations in reverse. */
    for(int col=0;col<N-1;col++) for(int row=N-1;row>col;row--) {
        double a=atan2(-q[row][col],q[col][col]);
        turn(q,col,row,a);
        printf("%d %d %.10f\n",col,row,tan(-a/2));
    }
}
int main(void) {
    points();
    if(used!=23) return 2;
    double best=5;
    for(int s=0;s<8;s++) {
        Mat q={0}; for(int k=0;k<N;k++) q[k][k]=1;
        for(int i=0;i<N-1;i++) for(int j=i+1;j<N;j++) turn(q,i,j,6.28*rng());
        double worst,loss=score(q,&worst);
        for(int t=0;t<4000;t++) {
            Mat p; memcpy(p,q,sizeof(p));
            int i=(int)(N*rng()),j=(int)((N-1)*rng()); if(j>=i) j++;
            double scale=1.-(double)t/4000.;
            turn(p,i,j,(rng()-.5)*(.012+.35*scale));
            double m,l=score(p,&m);
            if(l<loss || rng()<exp((loss-l)/(1e-5+2e-4*scale*scale))) {
                memcpy(q,p,sizeof(q)); loss=l;
            }
            if(m<best) best=m;
            if(m<2.982) { printf("candidate max d²=%.12f\n",m); factors(p); return 0; }
        }
    }
    printf("pilot missed threshold; smallest proposed max %.12f\n",best);
    return 1;
}
