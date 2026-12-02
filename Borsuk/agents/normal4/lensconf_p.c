// lensconf_p.c -- PAIR-LENS conflict graph G_eps (SINGULAR.md s8): y ~ z iff |y - z| <= 1 and some u has y - u in Omega cap B(z,1),
//   z + u in (Omega cap B(y,1)) + sB (s = 2 sin(eps/2) + 1e-6, env PEPS = eps in degrees; s = 0 exact). Pairs with |y - z| > 1 never conflict.
// (derived from lensconf.c -- conflict graph of lenses L(y) = {u in S^3 : y - u in Omega}, Omega = B(0,R) cap B(p_k,1).)
// conflict(y,y') <=> L(y) cap -L(y') != empty <=> min{|u| : A u >= b} <= 1 (8 constraints, see FIXED_FAMILY.md).
// usage: lensconf pairs PTS.txt OUT.txt            (all pairs; out lines: i j minnorm2 [1=far])
//        lensconf cand  PTS.txt CAND.txt OUT.txt    (each candidate vs all points; out: c j minnorm2)
// PTS: first line "r m", then m contact lines, then n, then n point lines (4 doubles).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

static double r_, P[10][4]; static int m_;
typedef struct { double a[11][4]; double b[11]; } Rows; // rows for L(y): c=0 then contacts (m<=10)

static void rows_of(const double *y, Rows *R){
  // ball 0 radius^2 r: <y,u> >= (|y|^2 + 1 - r)/2
  double yy=0; for(int t=0;t<4;t++){ R->a[0][t]=y[t]; yy+=y[t]*y[t]; }
  R->b[0]=(yy+1-r_)/2;
  for(int k=0;k<m_;k++){ double d2=0; for(int t=0;t<4;t++){ double d=y[t]-P[k][t]; R->a[k+1][t]=d; d2+=d*d; } R->b[k+1]=d2/2; }
}

// min |u|^2 s.t. A u >= b ; returns 1e9 if infeasible. active-set enumeration (KKT), n<=10 rows.
static int combs[12000][5], ncomb=0, combk[12000];
static double minnorm2(double A[][4], double *b, int n, double *uo){
  int any=0; for(int i=0;i<n;i++) if(b[i]>1e-15) any=1;
  if(!any){ if(uo) memset(uo,0,4*sizeof(double)); return 0; }
  for(int c=0;c<ncomb;c++){
    int k=combk[c]; int *S=combs[c]; int bad=0;
    for(int i=0;i<k;i++) if(S[i]>=n){bad=1;break;} if(bad) continue;
    double G[4][5]; // augmented
    for(int i=0;i<k;i++){ for(int j=0;j<k;j++){ double s=0; for(int t=0;t<4;t++) s+=A[S[i]][t]*A[S[j]][t]; G[i][j]=s; } G[i][k]=b[S[i]]; }
    // gaussian elimination with partial pivot
    int sing=0;
    for(int col=0;col<k;col++){
      int piv=col; for(int i=col+1;i<k;i++) if(fabs(G[i][col])>fabs(G[piv][col])) piv=i;
      if(fabs(G[piv][col])<1e-13){sing=1;break;}
      if(piv!=col) for(int j=0;j<=k;j++){ double tmp=G[col][j]; G[col][j]=G[piv][j]; G[piv][j]=tmp; }
      for(int i=0;i<k;i++) if(i!=col){ double f=G[i][col]/G[col][col]; for(int j=col;j<=k;j++) G[i][j]-=f*G[col][j]; }
    }
    if(sing) continue;
    double lam[4]; int neg=0;
    for(int i=0;i<k;i++){ lam[i]=G[i][k]/G[i][i]; if(lam[i]< -1e-12) neg=1; }
    if(neg) continue;
    double u[4]={0,0,0,0}; for(int i=0;i<k;i++) for(int t=0;t<4;t++) u[t]+=lam[i]*A[S[i]][t];
    int feas=1; for(int i=0;i<n;i++){ double s=0; for(int t=0;t<4;t++) s+=A[i][t]*u[t]; if(s<b[i]-1e-10){feas=0;break;} }
    if(!feas) continue;
    if(uo) memcpy(uo,u,4*sizeof(double));
    return u[0]*u[0]+u[1]*u[1]+u[2]*u[2]+u[3]*u[3];
  }
  return 1e9;
}

// ---- LDP via Lawson-Hanson NNLS: min |u| s.t. A u >= b  (n rows, 4 cols) ----
static double ldp_minnorm2(double A[][4], double *b, int n, double *uo){
  // E = [A^T ; b^T] (5 x n), f = e5 ; NNLS min |E l - f|, l >= 0
  double E[5][24]; for(int j=0;j<n;j++){ for(int t=0;t<4;t++) E[t][j]=A[j][t]; E[4][j]=b[j]; }
  double l[24]={0}, z[24], w[24]; int Pset[24]={0}; int it=0;
  while(1){
    double res[5]; for(int i=0;i<5;i++){ double s=(i==4)?-1.0:0.0; for(int j=0;j<n;j++) s+=E[i][j]*l[j]; res[i]=-s; } // f - E l
    int tbest=-1; double wbest=1e-13;
    for(int j=0;j<n;j++){ double s=0; for(int i=0;i<5;i++) s+=E[i][j]*res[i]; w[j]=s; if(!Pset[j] && s>wbest){wbest=s;tbest=j;} }
    if(tbest<0 || ++it>200) break;
    Pset[tbest]=1;
    while(1){
      // least squares on passive set
      int idx[24], k=0; for(int j=0;j<n;j++) if(Pset[j]) idx[k++]=j;
      double G[24][25];
      for(int a=0;a<k;a++){ for(int c=0;c<k;c++){ double s=0; for(int i=0;i<5;i++) s+=E[i][idx[a]]*E[i][idx[c]]; G[a][c]=s; }
        G[a][k]=E[4][idx[a]]; } // E^T f = row 4 entries
      int sing=0;
      for(int col=0;col<k;col++){ int piv=col; for(int i=col+1;i<k;i++) if(fabs(G[i][col])>fabs(G[piv][col])) piv=i;
        if(fabs(G[piv][col])<1e-15){sing=1;break;}
        if(piv!=col) for(int j=0;j<=k;j++){ double tmp=G[col][j]; G[col][j]=G[piv][j]; G[piv][j]=tmp; }
        for(int i=0;i<k;i++) if(i!=col){ double f=G[i][col]/G[col][col]; for(int j=col;j<=k;j++) G[i][j]-=f*G[col][j]; } }
      for(int j=0;j<n;j++) z[j]=0;
      if(sing){ Pset[tbest]=0; goto done_outer; }
      for(int a=0;a<k;a++) z[idx[a]]=G[a][k]/G[a][a];
      int allpos=1; for(int a=0;a<k;a++) if(z[idx[a]]<=1e-15) allpos=0;
      if(allpos){ for(int j=0;j<n;j++) l[j]=z[j]; break; }
      double alpha=1e30; for(int a=0;a<k;a++){ int j=idx[a]; if(z[j]<=1e-15){ double al=l[j]/(l[j]-z[j]); if(al<alpha) alpha=al; } }
      for(int j=0;j<n;j++) l[j]+=alpha*(z[j]-l[j]);
      for(int j=0;j<n;j++) if(Pset[j] && l[j]<=1e-15){ Pset[j]=0; l[j]=0; }
    }
  }
  done_outer:;
  double r5[5]; for(int i=0;i<5;i++){ double s=(i==4)?-1.0:0.0; for(int j=0;j<n;j++) s+=E[i][j]*l[j]; r5[i]=s; } // E l - f
  if(fabs(r5[4])<1e-14) return 1e9; // infeasible
  double u[4]; for(int t=0;t<4;t++) u[t]=-r5[t]/r5[4];
  if(uo) memcpy(uo,u,4*sizeof(double));
  return u[0]*u[0]+u[1]*u[1]+u[2]*u[2]+u[3]*u[3];
}
static void gen_combs(int n){
  ncomb=0;
  for(int k=1;k<=4;k++){
    int S[5]; for(int i=0;i<k;i++) S[i]=i;
    while(1){
      memcpy(combs[ncomb],S,k*sizeof(int)); combk[ncomb]=k; ncomb++;
      int i=k-1; while(i>=0 && S[i]==n-k+i) i--; if(i<0) break; S[i]++; for(int j=i+1;j<k;j++) S[j]=S[j-1]+1;
    }
  }
}
static double S_=0.0;
static double conflict_val(const Rows *Ry, const Rows *Rz, int nr, double *uo){
  double A[23][4], b[23]; int n=0;
  for(int i=0;i<nr;i++){ memcpy(A[n],Ry->a[i],4*sizeof(double)); b[n]=Ry->b[i]; n++; }
  for(int i=0;i<nr;i++){ for(int t=0;t<4;t++) A[n][t]=-Rz->a[i][t];
    b[n]=Rz->b[i] - (i==0 ? (sqrt(r_)*S_ + S_*S_/2) : (S_ + S_*S_/2)); n++; }
  // mutual row: y - u in B(z,1)  <=>  <y - z, u> >= |y - z|^2/2 ;  y - z = (y - p_0) - (z - p_0): use rows 0 (a = y itself)
  { double d2=0; for(int t=0;t<4;t++){ A[n][t]=Ry->a[0][t]-Rz->a[0][t]; d2+=A[n][t]*A[n][t]; } b[n]=d2/2; n++; }
  if(getenv("LENS_ENUM")) return minnorm2(A,b,n,uo);
  double v=ldp_minnorm2(A,b,n,uo);
  return v;
}
static double *readpts(FILE *f, int *np){ int n; if(fscanf(f,"%d",&n)!=1) exit(2); double *X=malloc(sizeof(double)*4*n);
  for(int i=0;i<n;i++) for(int t=0;t<4;t++) if(fscanf(f,"%lf",&X[4*i+t])!=1) exit(3); *np=n; return X; }
int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage\n");return 1;}
  FILE *f=fopen(argv[2],"r"); if(!f) return 2;
  if(fscanf(f,"%lf %d",&r_,&m_)!=2) return 2;
  for(int k=0;k<m_;k++) for(int t=0;t<4;t++) if(fscanf(f,"%lf",&P[k][t])!=1) return 2;
  int n; double *X=readpts(f,&n); fclose(f);
  int nr=m_+1; gen_combs(2*nr);
  if(getenv("PEPS")) S_=2*sin(atof(getenv("PEPS"))*M_PI/360.0)+1e-6;
  double lo=2-2*sqrt(r_)-S_;
  if(getenv("PBAND")){ double lb=1-S_; if(lb>lo) lo=lb; }   // FPN*: per-body conflicts need |y - z| >= 1 - 2 sin(eps/2) (L1)
  Rows *RR=malloc(sizeof(Rows)*n); for(int i=0;i<n;i++) rows_of(X+4*i,&RR[i]);
  if(!strcmp(argv[1],"pairs")){
    FILE *o=fopen(argv[3],"w"); long ne=0;
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
      double d2=0; for(int t=0;t<4;t++){ double d=X[4*i+t]-X[4*j+t]; d2+=d*d; }
      if(d2>1.0+1e-12) continue;
      if(d2<lo*lo-1e-12) continue;
      double v1=conflict_val(&RR[i],&RR[j],nr,NULL);
      double v2=conflict_val(&RR[j],&RR[i],nr,NULL); // symmetric in theory
      double v=v1<v2?v1:v2;
      if(v<=1.0+1e-9){ fprintf(o,"%d %d %.12f 0\n",i,j,v); ne++; }
    }
    fclose(o); fprintf(stderr,"n=%d edges=%ld\n",n,ne);
  } else if(!strcmp(argv[1],"cand")){
    FILE *g=fopen(argv[3],"r"); int nc; double *C=readpts(g,&nc); fclose(g);
    FILE *o=fopen(argv[4],"w");
    for(int c=0;c<nc;c++){ Rows Rc; rows_of(C+4*c,&Rc);
      for(int j=0;j<n;j++){
        double d2=0; for(int t=0;t<4;t++){ double d=C[4*c+t]-X[4*j+t]; d2+=d*d; }
        if(d2>1.0+1e-12) continue;
        if(d2<lo*lo-1e-12) continue;
        double v=conflict_val(&Rc,&RR[j],nr,NULL);
        if(v<=1.0+1e-9) fprintf(o,"%d %d %.12f\n",c,j,v);
      }
    }
    fclose(o);
  } else if(!strcmp(argv[1],"kill")){ // kill PTS COLS CAND OUT : print candidates conflicting with all 5 colours + their conflict lists
    FILE *g=fopen(argv[3],"r"); int *col=malloc(sizeof(int)*n); for(int i=0;i<n;i++) if(fscanf(g,"%d",&col[i])!=1) return 4; fclose(g);
    g=fopen(argv[4],"r"); int nc; double *C=readpts(g,&nc); fclose(g);
    FILE *o=fopen(argv[5],"w"); int *lst=malloc(sizeof(int)*n); long nk=0;
    for(int c=0;c<nc;c++){ Rows Rc; rows_of(C+4*c,&Rc); int mask=0, nl=0;
      for(int j=0;j<n;j++){
        double d2=0; for(int t=0;t<4;t++){ double d=C[4*c+t]-X[4*j+t]; d2+=d*d; }
        int conf=0;
        if(d2>1.0+1e-12) conf=0;
        else if(d2>=lo*lo-1e-12){ double v=conflict_val(&Rc,&RR[j],nr,NULL); if(v<=1.0+1e-9) conf=1; }
        if(conf){ mask|=1<<col[j]; lst[nl++]=j; }
      }
      if(mask==31){ nk++; fprintf(o,"%d %d",c,nl); for(int k=0;k<nl;k++) fprintf(o," %d",lst[k]); fprintf(o,"\n"); }
    }
    fclose(o); fprintf(stderr,"kills=%ld/%d\n",nk,nc);
  } else if(!strcmp(argv[1],"one")){ // debug: conflict value + u for pair i j
    int i=atoi(argv[3]), j=atoi(argv[4]); double u[4];
    double v=conflict_val(&RR[i],&RR[j],nr,u); printf("%.15f  u= %.15f %.15f %.15f %.15f\n",v,u[0],u[1],u[2],u[3]);
  }
  return 0;
}
