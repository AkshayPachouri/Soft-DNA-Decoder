/* Splice-based consensus polishing (included from cons.c).
 * For each read: full forward F and backward B of the pair-HMM against template t.
 * Any local edit t' = t[0..a) + X + t[b..T) is scored per read in O(n*|X|) by computing |X| new
 * forward columns from F[.][a] and joining them to B at original column b ("cut" between columns).
 * Start/end truncation terms are added exactly. */
#define SPN 128   /* max read length used for polishing */
typedef struct { int n; const char*r; double *M,*I,*D,*bM,*bI,*bD; } RB;  /* (n+1) x (T+1) row-major by column: idx = j*(n+1)+i */

static void rb_compute(RB*x,const char*t,int T){
  const Par*p=&P0; double aMM=1-p->d-p->ins, aMD=p->d, aMI=p->ins, aDD=p->ed, aDM=1-p->ed, aII=p->ei, aIM=1-p->ei;
  double em1=1-p->eps, em0=p->eps/3; int n=x->n; const char*r=x->r; int S=n+1;
  double *M=x->M,*I=x->I,*D=x->D; double dc[MAXT+3]; hp_d(t,T,aMD,dc);
  for(int j=0;j<=T;j++){
    double*cM=M+j*S,*cI=I+j*S,*cD=D+j*S; const double*pM=M+(j-1)*S,*pI=I+(j-1)*S,*pD=D+(j-1)*S;
    cM[0]= j<=MAXS?p->pst[j]:0; cI[0]=0; cD[0]= j>0? dc[j]*pM[0]+aDD*pD[0]:0;
    for(int i=1;i<=n;i++){
      if(j>0){ double e= r[i-1]==t[j-1]?em1:em0; cM[i]=e*((1-dc[j]-aMI)*pM[i-1]+aIM*pI[i-1]+aDM*pD[i-1]); cD[i]=dc[j]*pM[i]+aDD*pD[i]; }
      else { cM[i]=0; cD[i]=0; }
      cI[i]=0.25*(aMI*cM[i-1]+aII*cI[i-1]);
    }
  }
  double *bM=x->bM,*bI=x->bI,*bD=x->bD;
  for(int j=T;j>=0;j--){
    double*cM=bM+j*S,*cI=bI+j*S,*cD=bD+j*S; const double*nM=bM+(j+1)*S,*nD=bD+(j+1)*S;
    for(int i=n;i>=0;i--){
      double pe=(i==n && (T-j)<=MAXS)? p->pst[T-j]:0;
      double nm=(i<n&&j<T)? (r[i]==t[j]?em1:em0)*nM[i+1]:0;
      double ni=(i<n)? 0.25*cI[i+1]:0;
      double nd=(j<T)? nD[i]:0;
      cM[i]=(1-dc[j+1]-aMI)*nm+aMI*ni+dc[j+1]*nd+pe; cI[i]=aIM*nm+aII*ni+pe; cD[i]=aDM*nm+aDD*nd+pe;
    }
  }
}
static double rb_total(const RB*x,int T){
  const Par*p=&P0; int n=x->n,S=n+1; double s=0;
  for(int j=0;j<=T;j++){ int d=T-j; if(d<=MAXS) s+=p->pst[d]*(x->M[j*S+n]+x->I[j*S+n]+x->D[j*S+n]); }
  return s;
}
/* probability of read under t' = t[0..a) + X[0..m) + t[b..T) */
static double rb_splice(const RB*x,const char*t,int T,int a,int b,const char*X,int m){
  const Par*p=&P0; double aMM=1-p->d-p->ins, aMD=p->d, aMI=p->ins, aDD=p->ed, aDM=1-p->ed, aII=p->ei, aIM=1-p->ei;
  double em1=1-p->eps, em0=p->eps/3; int n=x->n,S=n+1; const char*r=x->r;
  int delta=m-(b-a), Tn=T+delta, c=a+m;
  double sum=0; char tp[MAXT+4]; memcpy(tp,t,a); for(int q=0;q<m;q++) tp[a+q]=X[q]; memcpy(tp+c,t+b,T-b); double dcn[MAXT+4]; hp_d(tp,Tn,aMD,dcn);
  /* end terms for unchanged prefix columns c'<a (t' coords == original) */
  for(int cc=Tn-MAXS<0?0:Tn-MAXS; cc<a && cc<=c; cc++){ int d=Tn-cc; if(d>=0&&d<=MAXS) sum+=p->pst[d]*(x->M[cc*S+n]+x->I[cc*S+n]+x->D[cc*S+n]); }
  double bufA[3][SPN+2], bufB[3][SPN+2]; double (*pc)[SPN+2]=bufA, (*nc)[SPN+2]=bufB;
  const double *cM=x->M+a*S,*cI=x->I+a*S,*cD=x->D+a*S;
  if(m>0){ for(int i=0;i<=n;i++){ pc[0][i]=cM[i]; pc[1][i]=cI[i]; pc[2][i]=cD[i]; } }
  { int d=Tn-a; if(a<=c && d>=0 && d<=MAXS) sum+=p->pst[d]*(cM[n]+cI[n]+cD[n]); }  /* column a itself */
  for(int q=0;q<m;q++){
    int col=a+q+1; char base=X[q];
    nc[0][0]= col<=MAXS?p->pst[col]:0; nc[1][0]=0; nc[2][0]=dcn[col]*pc[0][0]+aDD*pc[2][0];
    for(int i=1;i<=n;i++){ double e= r[i-1]==base?em1:em0;
      nc[0][i]=e*((1-dcn[col]-aMI)*pc[0][i-1]+aIM*pc[1][i-1]+aDM*pc[2][i-1]);
      nc[2][i]=dcn[col]*pc[0][i]+aDD*pc[2][i];
      nc[1][i]=0.25*(aMI*nc[0][i-1]+aII*nc[1][i-1]); }
    { int d=Tn-col; if(d>=0&&d<=MAXS) sum+=p->pst[d]*(nc[0][n]+nc[1][n]+nc[2][n]); }
    double (*tmp)[SPN+2]=pc; pc=nc; nc=tmp;
  }
  if(m>0){ cM=pc[0]; cI=pc[1]; cD=pc[2]; }
  if(b<T){
    const double *nbM=x->bM+(b+1)*S, *nbD=x->bD+(b+1)*S; char tb=t[b];
    for(int i=0;i<n;i++) sum+=((1-dcn[c+1]-aMI)*cM[i]+aIM*cI[i]+aDM*cD[i])*(r[i]==tb?em1:em0)*nbM[i+1];
    for(int i=0;i<=n;i++) sum+=(dcn[c+1]*cM[i]+aDD*cD[i])*nbD[i];
  }
  for(int j0=c+1;j0<=MAXS;j0++){ int oj=j0-delta; if(oj>=0&&oj<=T) sum+=p->pst[j0]*x->bM[oj*S+0]; }
  return sum;
}

typedef struct { int a,b,m; char X[2]; } Cand;
static __thread double *SPbuf=NULL; static __thread size_t SPcap=0;

/* greedy exhaustive single-edit hill climbing; length free within [L-6,L+6]; then forced to L. returns T */
static int polish_splice(const char*R,const int*off,const int*len,int nr,char*t,int T,int L,int maxrounds){
  RB rb[64]; if(nr>64) nr=64;
  size_t per=(size_t)6*(SPN+1)*(MAXT+3); size_t need=per*nr;
  if(SPcap<need){ free(SPbuf); SPbuf=malloc(sizeof(double)*need); SPcap=need; }
  for(int k=0;k<nr;k++){ int n=len[k]; if(n>SPN) n=SPN; double*b0=SPbuf+per*k; size_t blk=(size_t)(SPN+1)*(MAXT+3);
    rb[k]=(RB){n,R+off[k],b0,b0+blk,b0+2*blk,b0+3*blk,b0+4*blk,b0+5*blk}; }
  static __thread Cand C[4*MAXT*6]; static __thread double sc[4*MAXT*6];
  for(int round=0;round<maxrounds;round++){
    double base=0; for(int k=0;k<nr;k++){ rb_compute(&rb[k],t,T); base+=log(rb_total(&rb[k],T)+1e-300); }
    int nc=0;
    for(int a=0;a<T;a++) for(int x=0;x<4;x++) if(x!=t[a]){ C[nc].a=a;C[nc].b=a+1;C[nc].m=1;C[nc].X[0]=x;nc++; }
    if(T>L-6) for(int a=0;a<T;a++) if(a==0||t[a]!=t[a-1]){ C[nc].a=a;C[nc].b=a+1;C[nc].m=0;nc++; }
    if(T<L+6) for(int a=0;a<=T;a++) for(int x=0;x<4;x++) if(a==0||t[a-1]!=x){ C[nc].a=a;C[nc].b=a;C[nc].m=1;C[nc].X[0]=x;nc++; }
    int best=-1; double bv=base+1e-7;
    /* when T!=L and no improving move exists, take the best move toward L */
    int bestL=-1; double bvL=-1e300;
    for(int q=0;q<nc;q++){ double s=0; for(int k=0;k<nr;k++) s+=log(rb_splice(&rb[k],t,T,C[q].a,C[q].b,C[q].X,C[q].m)+1e-300); sc[q]=s;
      if(s>bv){bv=s;best=q;}
      int Tn=T+C[q].m-(C[q].b-C[q].a); if(abs(Tn-L)<abs(T-L) && s>bvL){bvL=s;bestL=q;} }
    if(best<0){ if(T==L) break; best=bestL; if(best<0) break; }
    Cand e=C[best]; char tt[MAXT+4]; int Tn=0;
    memcpy(tt,t,e.a); Tn=e.a; for(int q=0;q<e.m;q++) tt[Tn++]=e.X[q]; memcpy(tt+Tn,t+e.b,T-e.b); Tn+=T-e.b;
    memcpy(t,tt,Tn); T=Tn;
  }
  return T;
}
/* exported unit test: compare splice vs full recompute on one read and random edits */
double splice_test(const char*r,int n,const char*t,int T,int a,int b,const char*X,int m,double*full){
  init_par(); static __thread double buf[6*(SPN+1)*(MAXT+3)]; size_t blk=(size_t)(SPN+1)*(MAXT+3);
  RB x={n,r,buf,buf+blk,buf+2*blk,buf+3*blk,buf+4*blk,buf+5*blk}; rb_compute(&x,t,T);
  char tt[MAXT+4]; int Tn=a; memcpy(tt,t,a); for(int q=0;q<m;q++) tt[Tn++]=X[q]; memcpy(tt+Tn,t+b,T-b); Tn+=T-b;
  RB y=x; static __thread double buf2[6*(SPN+1)*(MAXT+3)]; y.M=buf2;y.I=buf2+blk;y.D=buf2+2*blk;y.bM=buf2+3*blk;y.bI=buf2+4*blk;y.bD=buf2+5*blk;
  rb_compute(&y,tt,Tn); *full=rb_total(&y,Tn);
  return rb_splice(&x,t,T,a,b,X,m);
}

/* polish at fixed length using splice screening.
 * Each round: exact splice scores for substitutions (where reads disagree), all single deletions (run starts)
 * and single insertions (best base per gap from 4). Paired length-preserving moves are tried with full
 * likelihood only for indels whose single-edit score is within PF_TH nats of the current template. */
static double PF_TH=6.0; static int PF_TOP=6;
void set_pf(double th,int top){ PF_TH=th; PF_TOP=top; }
static double total_ll(const char*R,const int*off,const int*len,int nr,const char*t,int T);
static void polish_fixed2(const char*R,const int*off,const int*len,int nr,char*t,int T){
  RB rb[64]; if(nr>64) nr=64;
  size_t per=(size_t)6*(SPN+1)*(MAXT+3); size_t need=per*nr;
  if(SPcap<need){ free(SPbuf); SPbuf=malloc(sizeof(double)*need); SPcap=need; }
  for(int k=0;k<nr;k++){ int n=len[k]; if(n>SPN) n=SPN; double*b0=SPbuf+per*k; size_t blk=(size_t)(SPN+1)*(MAXT+3);
    rb[k]=(RB){n,R+off[k],b0,b0+blk,b0+2*blk,b0+3*blk,b0+4*blk,b0+5*blk}; }
  char tt[MAXT+4], t2[MAXT+4], bt[MAXT+4], prevt[MAXT+4]; double prevb=-1e300;
  for(int round=0;round<12;round++){
    double base=0; for(int k=0;k<nr;k++){ rb_compute(&rb[k],t,T); base+=log(rb_total(&rb[k],T)+1e-300); }
    if(HPON){ if(round>0 && base<prevb-1e-9){ memcpy(t,prevt,T); break; } memcpy(prevt,t,T); prevb=base; }
    double bv=base+1e-6; int found=0;
    /* substitutions: all positions, all bases (exact) */
    for(int a=0;a<T;a++) for(int x=0;x<4;x++){ if(x==t[a]) continue; char X=x; double s=0;
      for(int k=0;k<nr;k++) s+=log(rb_splice(&rb[k],t,T,a,a+1,&X,1)+1e-300);
      if(s>bv){ bv=s; memcpy(bt,t,T); bt[a]=x; found=1; } }
    /* single indel screening */
    double gd[MAXT+2]; int dpos[MAXT+2], nd=0; double gi[MAXT+3]; char gib[MAXT+3]; int ipos[MAXT+3], ni=0;
    for(int a=0;a<T;a++){ if(a>0&&t[a]==t[a-1]) continue; double s=0; for(int k=0;k<nr;k++) s+=log(rb_splice(&rb[k],t,T,a,a+1,NULL,0)+1e-300);
      if(s-base>-PF_TH){ gd[nd]=s; dpos[nd]=a; nd++; } }
    for(int a=0;a<=T;a++){ double best=-1e300; char bb=0; for(int x=0;x<4;x++){ if(a>0&&t[a-1]==x) continue; char X=x; double s=0;
        for(int k=0;k<nr;k++) s+=log(rb_splice(&rb[k],t,T,a,a,&X,1)+1e-300); if(s>best){best=s;bb=x;} }
      if(best-base>-PF_TH){ gi[ni]=best; gib[ni]=bb; ipos[ni]=a; ni++; } }
    /* keep top PF_TOP of each */
    for(int q=0;q<nd;q++) for(int w=q+1;w<nd;w++) if(gd[w]>gd[q]){ double g=gd[q];gd[q]=gd[w];gd[w]=g; int p=dpos[q];dpos[q]=dpos[w];dpos[w]=p; }
    for(int q=0;q<ni;q++) for(int w=q+1;w<ni;w++) if(gi[w]>gi[q]){ double g=gi[q];gi[q]=gi[w];gi[w]=g; int p=ipos[q];ipos[q]=ipos[w];ipos[w]=p; char b=gib[q];gib[q]=gib[w];gib[w]=b; }
    if(nd>PF_TOP) nd=PF_TOP; if(ni>PF_TOP) ni=PF_TOP;
    /* deletion + compensating insertion at either end (full likelihood) */
    for(int q=0;q<nd;q++){ Edit d={1,dpos[q],0,0}; int T1=apply_edit(t,T,d,tt);
      for(int side=0;side<2;side++) for(int b=0;b<4;b++){ Edit a2={2,side?T1:0,b,0}; apply_edit(tt,T1,a2,t2);
        double v=total_ll(R,off,len,nr,t2,T); if(v>bv){bv=v;memcpy(bt,t2,T);found=1;} } }
    for(int q=0;q<ni;q++){ Edit a2={2,ipos[q],gib[q],0}; int T1=apply_edit(t,T,a2,tt);
      for(int side=0;side<2;side++){ Edit d={1,side?T1-1:0,0,0}; apply_edit(tt,T1,d,t2);
        double v=total_ll(R,off,len,nr,t2,T); if(v>bv){bv=v;memcpy(bt,t2,T);found=1;} } }
    /* internal pairs */
    if(!found) for(int x=0;x<nd;x++) for(int y=0;y<ni;y++){ int dj=dpos[x], ij=ipos[y]; if(ij==dj||ij==dj+1) continue;
        Edit a2={2,ij,gib[y],0}; int T1=apply_edit(t,T,a2,tt); Edit d={1, dj<ij?dj:dj+1, 0,0}; apply_edit(tt,T1,d,t2);
        double v=total_ll(R,off,len,nr,t2,T); if(v>bv){bv=v;memcpy(bt,t2,T);found=1;} }
    if(!found) break;
    memcpy(t,bt,T);
  }
}
