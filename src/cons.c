/* Soft consensus for clusters of noisy reads of one design sequence of known length L.
 * 1) draft: iterative align-and-vote (edit distance, free template ends), forced to length L
 * 2) pair-HMM forward-backward of every read against the draft (free ends for truncation)
 *    -> per-position log-likelihoods for the 4 bases (soft output).
 * Bases are 0..3 (A,C,G,T). Build: gcc -O3 -fopenmp -shared -fPIC -o libcons.so cons.c -lm
 */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <xmmintrin.h>
#include <omp.h>

#define MAXR 400
#define MAXT 200
#define MAXS 14   /* max truncation considered at each end */
#define BAND 16
static int SEED_LEN=78; void set_seed_len(int l){ SEED_LEN=l; }
static int POLISH_READS=24; static int MODE=0; static int FL_CAND=16, PF_CAND=8; static int RESTARTS=4; static double LL_OK=-39.6;
void set_restarts(int r,double thr){ RESTARTS=r; LL_OK=thr; }
void set_cands(int a,int b){ FL_CAND=a; PF_CAND=b; }
void set_mode(int m){ MODE=m; }
void set_polish_reads(int k){ POLISH_READS=k; }   /* half-width of the alignment band around the read/template diagonal */

typedef struct { double d, ed, ins, ei, eps; double pst[MAXS+1]; } Par;
static Par P0 = {0.0683, 0.17, 0.0136, 0.07, 0.029, {0}};
static int par_init=0;
static void init_par(void){
  if(par_init) return;
  double sh[10]={0.4882,0.1189,0.0635,0.0342,0.0202,0.0137,0.0117,0.0110,0.0096,0.0091}, t=0;
  for(int i=0;i<10;i++) t+=sh[i];
  for(int i=0;i<=MAXS;i++) P0.pst[i] = i<10 ? 0.97*sh[i]/t : 0.03/(MAXS-9);
  par_init=1;
}
void set_trunc(double p0){ init_par(); for(int i=0;i<=MAXS;i++) P0.pst[i]= i==0? p0 : (1-p0)/MAXS; }
static double HPD[7]={0,0,0,0,0,0,0}; static int HPON=0;
void set_hp(double d1,double d2,double d3,double d4,double d5){ HPD[1]=d1;HPD[2]=d2;HPD[3]=d3;HPD[4]=d4;HPD[5]=d5;HPD[6]=d5; HPON=1; }
void set_hp_off(void){ HPON=0; }
/* dc[j] = deletion prob of template base t[j-1] (column j), j=1..T; dc[0]=dc[T+1]=d */
static void hp_d(const char*t,int T,double d,double*dc){
  dc[0]=d; dc[T+1]=d; if(!HPON){ for(int j=1;j<=T;j++) dc[j]=d; return; }
  int i=0; while(i<T){ int k=i; while(k<T&&t[k]==t[i]) k++; int rl=k-i; if(rl>6) rl=6; for(int x=i;x<k;x++) dc[x+1]=HPD[rl]; i=k; } }
void set_params(double d,double ed,double ins,double ei,double eps){ init_par(); P0.d=d;P0.ed=ed;P0.ins=ins;P0.ei=ei;P0.eps=eps; }

/* edit-distance alignment of read r (len n) to template t (len T), free template ends (<=MAXS).
 * outputs for each template pos j: ali[j] = read base, 4 = deletion, -1 = not covered; insb[j] = first inserted base after j or -1 */
static __thread int pre_base;  /* read base immediately before template start, -1 if none */
static void align_ed(const char*r,int n,const char*t,int T,signed char*ali,signed char*insb){
  static __thread int D[MAXR+1][MAXT+1]; static __thread char B[MAXR+1][MAXT+1];
  for(int j=0;j<=T;j++){ D[0][j]= j<=MAXS?0:j; B[0][j]= j<=MAXS?0:2; }
  for(int i=1;i<=n;i++){ D[i][0]=i; B[i][0]=1;
    for(int j=1;j<=T;j++){
      int m=D[i-1][j-1]+(r[i-1]!=t[j-1]), a=D[i-1][j]+1, b=D[i][j-1]+1, v=m; char bb=3;
      if(a<v){v=a;bb=1;} if(b<v){v=b;bb=2;} D[i][j]=v;B[i][j]=bb; } }
  int bj=T,bv=1<<30; for(int j=T-MAXS<0?0:T-MAXS;j<=T;j++) if(D[n][j]<bv){bv=D[n][j];bj=j;}
  for(int j=0;j<T;j++){ali[j]=-1;insb[j]=-1;}
  int i=n,j=bj; pre_base=-1;
  while(i>0){ char bb=B[i][j];
    if(j==0){ pre_base=r[i-1]; break; }
    if(bb==3){ ali[j-1]=r[i-1]; i--; j--; }
    else if(bb==1){ insb[j-1]=r[i-1]; i--; }  /* insertion after template j-1 (keeps last seen = first inserted) */
    else { ali[j-1]=4; j--; } }
}

static __thread int SEED_RANK=0;
static int draft_consensus(const char*R,const int*off,const int*len,int nr,int L,char*t){
  /* start from the read whose length is the SEED_RANK-th closest to 78 */
  int best=0; { int used[MAXR]; memset(used,0,sizeof(int)*(nr<MAXR?nr:MAXR));
    for(int r=0;r<=SEED_RANK && r<nr;r++){ int bd=1<<30; for(int k=0;k<nr&&k<MAXR;k++){ if(used[k])continue; int dd=abs(len[k]-SEED_LEN); if(dd<bd){bd=dd;best=k;} } used[best]=1; } }
  int T=len[best]; if(T>MAXT-2)T=MAXT-2; memcpy(t,R+off[best],T);
  static __thread int cnt[MAXT][5], icnt[MAXT][5], cov[MAXT];
  signed char ali[MAXT], insb[MAXT]; char nt[MAXT];
  for(int it=0;it<14;it++){
    int pre[4]={0,0,0,0}, npre=0;
    memset(cnt,0,sizeof(int)*5*T); memset(icnt,0,sizeof(int)*5*T); memset(cov,0,sizeof(int)*T);
    for(int k=0;k<nr;k++){ int n=len[k]; if(n>MAXR)n=MAXR; align_ed(R+off[k],n,t,T,ali,insb);
      if(pre_base>=0){pre[pre_base]++;npre++;}
      for(int j=0;j<T;j++){ if(ali[j]>=0){cnt[j][(int)ali[j]]++;cov[j]++;} if(insb[j]>=0) icnt[j][(int)insb[j]]++; } }
    int nT=0; int final = (it>=5);
    if(2*npre>cov[0] && T<MAXT-3){ int pb=0; for(int b=1;b<4;b++) if(pre[b]>pre[pb]) pb=b; nt[nT++]=pb; }
    for(int j=0;j<T;j++){
      int bb=0; for(int b=1;b<5;b++) if(cnt[j][b]>cnt[j][bb]) bb=b;
      if(cov[j]==0) bb=t[j];
      if(bb<4 && nT<MAXT-2) nt[nT++]=bb;
      int is=0,ib=0; for(int b=0;b<4;b++){is+=icnt[j][b]; if(icnt[j][b]>icnt[j][ib]) ib=b;}
      if(2*is>cov[j] && cov[j]>0 && nT<MAXT-2) nt[nT++]=ib;
    }
    (void)final;
    int same=(nT==T && !memcmp(nt,t,T)); memcpy(t,nt,nT); T=nT; if(same) break;
  }
  if(L<0) return T;
  /* force length L using deletion / insertion vote fractions */
  while(T!=L){
    for(int k=0;k<0;k++);
    memset(cnt,0,sizeof(int)*5*T); memset(icnt,0,sizeof(int)*5*T); memset(cov,0,sizeof(int)*T);
    for(int k=0;k<nr;k++){ int n=len[k]; if(n>MAXR)n=MAXR; align_ed(R+off[k],n,t,T,ali,insb);
      for(int j=0;j<T;j++){ if(ali[j]>=0){cnt[j][(int)ali[j]]++;cov[j]++;} if(insb[j]>=0) icnt[j][(int)insb[j]]++; } }
    if(T>L){ int bj=0; double bf=-1; for(int j=0;j<T;j++){double f=cov[j]?(double)cnt[j][4]/cov[j]:0.5; if(f>bf){bf=f;bj=j;}}
      memmove(t+bj,t+bj+1,T-bj-1); T--; }
    else { int bj=0; double bf=-1; int ib=0; for(int j=0;j<T;j++){int is=0; for(int b=0;b<4;b++) is+=icnt[j][b]; double f=cov[j]?(double)is/cov[j]:0; if(f>bf){bf=f;bj=j;}}
      for(int b=0;b<4;b++) if(icnt[bj][b]>icnt[bj][ib]) ib=b;
      if(bf<=0){ bj=T-1; ib=0; }
      memmove(t+bj+2,t+bj+1,T-bj-1); t[bj+1]=ib; T++; }
  }
  return T;
}

static int draft_consensus_free(const char*R,const int*off,const int*len,int nr,int L,char*t){ (void)L; return draft_consensus(R,off,len,nr,-1,t); }
static double total_ll(const char*R,const int*off,const int*len,int nr,const char*t,int T);
static int force_len(const char*R,const int*off,const int*len,int nr,char*t,int T,int L);
/* forward-backward; accumulates per-position base log-likelihood into ll[L][4]; returns log P */
typedef struct { double del[MAXT+1]; double ins[MAXT+2][4]; double sub[MAXT+1][4]; } Stats;
static double fb(const char*r,int n,const char*t,int T,double ll[][4],Stats*st){
  static __thread double fM[MAXR+1][MAXT+2],fI[MAXR+1][MAXT+2],fD[MAXR+1][MAXT+2];
  static __thread double bM[MAXR+1][MAXT+2],bI[MAXR+1][MAXT+2],bD[MAXR+1][MAXT+2];
  const Par*p=&P0; double aMM=1-p->d-p->ins, aMD=p->d, aMI=p->ins, aDD=p->ed, aDM=1-p->ed, aII=p->ei, aIM=1-p->ei;
  double em1=1-p->eps, em0=p->eps/3; double dc[MAXT+3]; hp_d(t,T,aMD,dc);
  for(int j=0;j<=T;j++){ fM[0][j]= j<=MAXS?p->pst[j]:0; fI[0][j]=0; fD[0][j]= j>0? dc[j]*fM[0][j-1]+aDD*fD[0][j-1] : 0; }
  for(int i=1;i<=n;i++){
    memset(fM[i],0,sizeof(double)*(T+2)); memset(fI[i],0,sizeof(double)*(T+2)); memset(fD[i],0,sizeof(double)*(T+2));
    fI[i][0]=0.25*(aMI*fM[i-1][0]+aII*fI[i-1][0]);
    int ctr=(int)((double)i*T/n+0.5), lo=ctr-BAND, hi=ctr+BAND; if(lo<1)lo=1; if(hi>T)hi=T;
    for(int j=lo;j<=hi;j++){
      double e = r[i-1]==t[j-1]?em1:em0;
      fM[i][j]=e*((1-dc[j]-aMI)*fM[i-1][j-1]+aIM*fI[i-1][j-1]+aDM*fD[i-1][j-1]);
      fI[i][j]=0.25*(aMI*fM[i-1][j]+aII*fI[i-1][j]);
      fD[i][j]=dc[j]*fM[i][j-1]+aDD*fD[i][j-1]; } }
  double Ptot=0;
  for(int j=0;j<=T;j++){ double pe = (T-j)<=MAXS ? p->pst[T-j] : 0; Ptot += pe*(fM[n][j]+fI[n][j]+fD[n][j]); }
  if(!(Ptot>0)) return -1e300;
  for(int i=n;i>=0;i--){
    memset(bM[i],0,sizeof(double)*(T+2)); memset(bI[i],0,sizeof(double)*(T+2)); memset(bD[i],0,sizeof(double)*(T+2));
    int ctr=(int)((double)i*T/n+0.5), lo=ctr-BAND-1, hi=ctr+BAND+1; if(lo<0)lo=0; if(hi>T)hi=T;
    if(i==0){ lo=0; }
    if(i==n){ hi=T; if(lo>T-MAXS-1) lo=T-MAXS-1; if(lo<0) lo=0; }
    for(int j=hi;j>=lo;j--){
    double pe = (i==n && (T-j)<=MAXS) ? p->pst[T-j] : 0;
    double nm = (i<n && j<T) ? (r[i]==t[j]?em1:em0)*bM[i+1][j+1] : 0;
    double ni = (i<n) ? 0.25*bI[i+1][j] : 0;
    double nd = (j<T) ? bD[i][j+1] : 0;
    bM[i][j]=(1-dc[j+1]-aMI)*nm+aMI*ni+dc[j+1]*nd+pe;
    bI[i][j]=aIM*nm+aII*ni+pe;
    bD[i][j]=aDM*nm+aDD*nd+pe; } }
  if(st){
    for(int j=1;j<=T;j++){ double dsum=0; for(int i=0;i<=n;i++) dsum+=fD[i][j]*bD[i][j]; st->del[j-1]+=dsum/Ptot;
      for(int i=1;i<=n;i++) st->sub[j-1][(int)r[i-1]]+=fM[i][j]*bM[i][j]/Ptot; }
    for(int j=0;j<=T;j++) for(int i=1;i<=n;i++) st->ins[j][(int)r[i-1]]+=fI[i][j]*bI[i][j]/Ptot;
  }
  if(!ll) return log(Ptot);
  /* soft evidence per template position */
  for(int j=1;j<=T;j++){
    double g[4]={0,0,0,0}, gs=0;
    for(int i=1;i<=n;i++){ double gg=fM[i][j]*bM[i][j]/Ptot; if(gg>1e-12){ g[(int)r[i-1]]+=gg; gs+=gg; } }
    if(gs>1) gs=1;
    for(int b=0;b<4;b++){
      /* P(read evidence | true base b) relative to uninformative */
      double v=(1-gs) + 4.0*( g[b]*em1 + (gs-g[b])*em0 );
      ll[j-1][b]+=log(v);
    } }
  return log(Ptot);
}

static double fwd(const char*r,int n,const char*t,int T){
  static __thread double fM[2][MAXT+2],fI[2][MAXT+2],fD[2][MAXT+2];
  const Par*p=&P0; double aMM=1-p->d-p->ins, aMD=p->d, aMI=p->ins, aDD=p->ed, aDM=1-p->ed, aII=p->ei, aIM=1-p->ei;
  double em1=1-p->eps, em0=p->eps/3; double dc[MAXT+3]; hp_d(t,T,aMD,dc);
  for(int j=0;j<=T;j++){ fM[0][j]= j<=MAXS?p->pst[j]:0; fI[0][j]=0; fD[0][j]= j>0? dc[j]*fM[0][j-1]+aDD*fD[0][j-1] : 0; }
  int c=0;
  for(int i=1;i<=n;i++){ int q=c^1; memset(fM[q],0,sizeof(double)*(T+2)); memset(fI[q],0,sizeof(double)*(T+2)); memset(fD[q],0,sizeof(double)*(T+2));
    fI[q][0]=0.25*(aMI*fM[c][0]+aII*fI[c][0]);
    int ctr=(int)((double)i*T/n+0.5), lo=ctr-BAND, hi=ctr+BAND; if(lo<1)lo=1; if(hi>T)hi=T;
    for(int j=lo;j<=hi;j++){
      double e = r[i-1]==t[j-1]?em1:em0;
      fM[q][j]=e*((1-dc[j]-aMI)*fM[c][j-1]+aIM*fI[c][j-1]+aDM*fD[c][j-1]);
      fI[q][j]=0.25*(aMI*fM[c][j]+aII*fI[c][j]);
      fD[q][j]=dc[j]*fM[q][j-1]+aDD*fD[q][j-1]; }
    c=q; }
  double Ptot=0;
  for(int j=0;j<=T;j++){ double pe = (T-j)<=MAXS ? p->pst[T-j] : 0; Ptot += pe*(fM[c][j]+fI[c][j]+fD[c][j]); }
  return Ptot>0?log(Ptot):-1e300;
}
static double total_ll(const char*R,const int*off,const int*len,int nr,const char*t,int T){
  double s=0; for(int k=0;k<nr;k++) s+=fwd(R+off[k],len[k],t,T); return s; }

typedef struct { int type,pos,base; double score; } Edit; /* type 0 sub,1 del,2 ins (before pos) */
static int apply_edit(const char*t,int T,Edit e,char*o){
  if(e.type==0){ memcpy(o,t,T); o[e.pos]=e.base; return T; }
  if(e.type==1){ memcpy(o,t,e.pos); memcpy(o+e.pos,t+e.pos+1,T-e.pos-1); return T-1; }
  memcpy(o,t,e.pos); o[e.pos]=e.base; memcpy(o+e.pos+1,t+e.pos,T-e.pos); return T+1;
}
#include "splice.c"
static int polish(const char*R,const int*off,const int*len,int nr,char*t,int T){
  Stats st; char tt[MAXT+4];
  double cur=total_ll(R,off,len,nr,t,T);
  for(int round=0;round<30;round++){
    memset(&st,0,sizeof st);
    for(int k=0;k<nr;k++) fb(R+off[k],len[k],t,T,NULL,&st);
    Edit cand[64]; int nc=0;
    for(int j=0;j<T && nc<60;j++){
      int bb=0; for(int b=1;b<4;b++) if(st.sub[j][b]>st.sub[j][bb]) bb=b;
      if(bb!=t[j] && st.sub[j][bb]>0.5*st.sub[j][(int)t[j]]){ cand[nc++]=(Edit){0,j,bb,0}; }
      /* deletion: aggregate expected deletions over the homopolymer run containing j */
      if(j==0 || t[j]!=t[j-1]){ int e=j; double ds=0; while(e<T && t[e]==t[j]){ ds+=st.del[e]; e++; }
        if(ds/nr>0.3) cand[nc++]=(Edit){1,j,0,0}; }
    }
    for(int j=0;j<=T && nc<60;j++){ double is=0; int ib=0; for(int b=0;b<4;b++){ is+=st.ins[j][b]; if(st.ins[j][b]>st.ins[j][ib]) ib=b; }
      if(is/nr>0.3){ cand[nc++]=(Edit){2,j,ib,0}; } }
    if(nc==0) break;
    int best=-1; double bsc=cur+1e-6;
    for(int c=0;c<nc;c++){ int T2=apply_edit(t,T,cand[c],tt); if(T2<10||T2>MAXT-4) continue;
      double v=total_ll(R,off,len,nr,tt,T2); cand[c].score=v; if(v>bsc){bsc=v;best=c;} }
    if(best<0) break;
    T=apply_edit(t,T,cand[best],tt); memcpy(t,tt,T); cur=bsc;
  }
  return T;
}

/* force length L: stat-guided candidates (expected deletions/insertions per position) + both ends */
static int force_len(const char*R,const int*off,const int*len,int nr,char*t,int T,int L){
  char tt[MAXT+4], bt[MAXT+4]; Stats st;
  int guard=0;
  while(T!=L && guard++<40){
    memset(&st,0,sizeof st);
    for(int k=0;k<nr;k++) fb(R+off[k],len[k],t,T,NULL,&st);
    Edit cand[300]; int nc=0; int FLC=FL_CAND>280?280:FL_CAND;
    if(T>L){
      cand[nc++]=(Edit){1,0,0,0}; cand[nc++]=(Edit){1,T-1,0,0};
      double sc[MAXT]; for(int j=0;j<T;j++) sc[j]=st.del[j];
      for(int r=0;r<FLC;r++){ int bj=-1; double bv=0.01*nr; for(int j=0;j<T;j++) if(sc[j]>bv){bv=sc[j];bj=j;} if(bj<0)break; sc[bj]=-1; cand[nc++]=(Edit){1,bj,0,0}; }
    } else {
      double sc[MAXT+2]; for(int j=0;j<=T;j++){ sc[j]=0; for(int b=0;b<4;b++) sc[j]+=st.ins[j][b]; }
      for(int r=0;r<FLC;r++){ int bj=-1; double bv=0.01*nr; for(int j=0;j<=T;j++) if(sc[j]>bv){bv=sc[j];bj=j;} if(bj<0)break; sc[bj]=-1;
        int ib=0; for(int b=1;b<4;b++) if(st.ins[bj][b]>st.ins[bj][ib]) ib=b; cand[nc++]=(Edit){2,bj,ib,0}; }
      /* the ends: let the reads vote for the base via substitution stats of a neighbour is weak; try all 4 */
      for(int b=0;b<4 && nc<298;b++){ cand[nc++]=(Edit){2,0,b,0}; cand[nc++]=(Edit){2,T,b,0}; }
    }
    double bv=-1e300; int bT=T;
    for(int c=0;c<nc;c++){ int T2=apply_edit(t,T,cand[c],tt); double v=total_ll(R,off,len,nr,tt,T2); if(v>bv){bv=v;memcpy(bt,tt,T2);bT=T2;} }
    memcpy(t,bt,bT); T=bT;
  }
  while(T>L) T--;               /* safety: should not happen */
  while(T<L) t[T++]=0;
  return T;
}

/* length-preserving polish: indel candidates paired with a compensating indel at either end, plus substitutions */
static void polish_fixed(const char*R,const int*off,const int*len,int nr,char*t,int T){
  Stats st; char tt[MAXT+4], t2[MAXT+4];
  double cur=total_ll(R,off,len,nr,t,T);
  for(int round=0;round<12;round++){
    memset(&st,0,sizeof st);
    for(int k=0;k<nr;k++) fb(R+off[k],len[k],t,T,NULL,&st);
    double bv=cur+1e-6; char bt[MAXT+4]; int found=0;
    /* substitutions */
    for(int j=0;j<T;j++){ int bb=0; for(int b=1;b<4;b++) if(st.sub[j][b]>st.sub[j][bb]) bb=b;
      if(bb!=t[j] && st.sub[j][bb]>0.3*st.sub[j][(int)t[j]]){ Edit e={0,j,bb,0}; apply_edit(t,T,e,tt);
        double v=total_ll(R,off,len,nr,tt,T); if(v>bv){bv=v;memcpy(bt,tt,T);found=1;} } }
    /* indel candidates ranked by expected mass (run-aggregated deletions, gap insertions); top 4 */
    double dsc[MAXT+2], isc[MAXT+2];
    for(int j=0;j<T;j++){ dsc[j]=-1; if(j==0||t[j]!=t[j-1]){ double ds=0; int e=j; while(e<T&&t[e]==t[j]){ds+=st.del[e];e++;} dsc[j]=ds/nr; } }
    for(int j=0;j<=T;j++){ isc[j]=0; for(int b=0;b<4;b++) isc[j]+=st.ins[j][b]; isc[j]/=nr; }
    for(int r=0;r<PF_CAND;r++){
      int bj=-1, typ=0; double best=0.07;
      for(int j=0;j<T;j++) if(dsc[j]>best){best=dsc[j];bj=j;typ=1;}
      for(int j=0;j<=T;j++) if(isc[j]>best){best=isc[j];bj=j;typ=2;}
      if(bj<0) break;
      if(typ==1){ dsc[bj]=-1; Edit d={1,bj,0,0}; int T1=apply_edit(t,T,d,tt);
        for(int side=0;side<2;side++) for(int b=0;b<4;b++){ Edit a2={2,side?T1:0,b,0}; apply_edit(tt,T1,a2,t2);
          double v=total_ll(R,off,len,nr,t2,T); if(v>bv){bv=v;memcpy(bt,t2,T);found=1;} } }
      else { isc[bj]=-1; int ib=0; for(int b=1;b<4;b++) if(st.ins[bj][b]>st.ins[bj][ib]) ib=b;
        Edit a2={2,bj,ib,0}; int T1=apply_edit(t,T,a2,tt);
        for(int side=0;side<2;side++){ Edit d={1,side?T1-1:0,0,0}; apply_edit(tt,T1,d,t2);
          double v=total_ll(R,off,len,nr,t2,T); if(v>bv){bv=v;memcpy(bt,t2,T);found=1;} } }
    }
    /* internal paired moves: delete at a run start + insert at a gap (either order), top-6 of each by mass */
    if(!found){
      int dl[6],nd=0, il[6],ni=0;
      for(int j=0;j<T;j++) dsc[j]=-1;
      for(int j=0;j<T;j++) if(j==0||t[j]!=t[j-1]){ double ds=0; int e=j; while(e<T&&t[e]==t[j]){ds+=st.del[e];e++;} dsc[j]=ds/nr; }
      for(int j=0;j<=T;j++){ isc[j]=0; for(int b=0;b<4;b++) isc[j]+=st.ins[j][b]; isc[j]/=nr; }
      for(int r=0;r<6;r++){ int bj=-1; double bb=0.04; for(int j=0;j<T;j++) if(dsc[j]>bb){bb=dsc[j];bj=j;} if(bj<0)break; dsc[bj]=-1; dl[nd++]=bj; }
      for(int r=0;r<6;r++){ int bj=-1; double bb=0.04; for(int j=0;j<=T;j++) if(isc[j]>bb){bb=isc[j];bj=j;} if(bj<0)break; isc[bj]=-1; il[ni++]=bj; }
      for(int x=0;x<nd;x++) for(int y=0;y<ni;y++){
        int dj=dl[x], ij=il[y]; if(ij==dj||ij==dj+1) continue;
        int ib=0; for(int b=1;b<4;b++) if(st.ins[ij][b]>st.ins[ij][ib]) ib=b;
        /* apply insertion first (gap index ij in original coords), then deletion at adjusted position */
        Edit a2={2,ij,ib,0}; int T1=apply_edit(t,T,a2,tt);
        Edit d={1, dj<ij?dj:dj+1, 0,0}; apply_edit(tt,T1,d,t2);
        double v=total_ll(R,off,len,nr,t2,T); if(v>bv){bv=v;memcpy(bt,t2,T);found=1;}
      }
    }
    if(!found) break;
    memcpy(t,bt,T); cur=bv;
  }
}

/* batch over clusters; reads concatenated in R with off/len; cluster c owns reads co[c]..co[c+1]-1.
 * out: draft[c*L..], ll[c*L*4..] (natural log-likelihoods, max-normalised per position), nused[c] */
void consensus_batch(const char*R,const long*off,const int*len,const long*co,int nc,int L,char*draft,double*llout,int*nused,int maxreads){
  init_par();
  #pragma omp parallel
  { _mm_setcsr(_mm_getcsr() | 0x8040); }  /* flush denormals to zero (FTZ|DAZ): far-off-diagonal DP cells underflow */
  #pragma omp parallel for schedule(dynamic,16)
  for(int c=0;c<nc;c++){
    long a=co[c], b=co[c+1]; int nr=(int)(b-a); if(nr>maxreads) nr=maxreads;
    char*t=draft+(long)c*L; double (*ll)[4]=(double(*)[4])(llout+(long)c*L*4);
    for(int j=0;j<L;j++) for(int q=0;q<4;q++) ll[j][q]=0;
    nused[c]=nr;
    if(nr==0){ memset(t,0,L); continue; }
    int *ofs=malloc(sizeof(int)*nr), *ln=malloc(sizeof(int)*nr);
    long base=off[a]; int ok=1;
    for(int k=0;k<nr;k++){ long o=off[a+k]-base; if(o>2000000000L) ok=0; ofs[k]=(int)o; ln[k]=len[a+k]>MAXR?MAXR:len[a+k]; }
    if(!ok){ free(ofs);free(ln); nused[c]=0; continue; }
    int np_=nr<POLISH_READS?nr:POLISH_READS;
    char best_t[MAXT+4]; double best_ll=-1e300;
    for(int rs=0; rs<RESTARTS; rs++){
      SEED_RANK=rs;
      char tw[MAXT+4]; int T=draft_consensus_free(R+base,ofs,ln,np_,L,tw);
      if(MODE&4){ T=polish_splice(R+base,ofs,ln,np_,tw,T,L,60); if(T!=L) T=force_len(R+base,ofs,ln,np_,tw,T,L); }
      else {
      if(!(MODE&1)) T=polish(R+base,ofs,ln,np_,tw,T);
      T=force_len(R+base,ofs,ln,np_,tw,T,L);
      if(MODE&8) polish_fixed2(R+base,ofs,ln,np_,tw,L);
      else if(!(MODE&2)) polish_fixed(R+base,ofs,ln,np_,tw,L); }
      double v=total_ll(R+base,ofs,ln,np_,tw,L);
      if(v>best_ll){ best_ll=v; memcpy(best_t,tw,L); }
      if(v/np_ > LL_OK) break;   /* looks like a clean fit: no restart */
    }
    char*tw=best_t;
    memcpy(t,tw,L);
    for(int k=0;k<nr;k++) fb(R+base+ofs[k],ln[k],t,L,ll,NULL);
    for(int j=0;j<L;j++){ double m=ll[j][0]; for(int q=1;q<4;q++) if(ll[j][q]>m) m=ll[j][q]; for(int q=0;q<4;q++) ll[j][q]-=m; }
    free(ofs); free(ln);
  }
}

/* exported: log-likelihood of reads given template (for diagnostics) */
double template_ll(const char*R,const int*off,const int*len,int nr,const char*t,int T){ init_par(); return total_ll(R,off,len,nr,t,T); }

/* single-cluster consensus (same pipeline as consensus_batch), for the C driver */
void cluster_consensus_rs(const char*R,const int*ofs,const int*ln,int nr,int L,char*t,double ll[][4],int rs0,int nrs){
  for(int j=0;j<L;j++) for(int q=0;q<4;q++) ll[j][q]=0;
  int np_=nr<POLISH_READS?nr:POLISH_READS;
  char best_t[MAXT+4]; double best_ll=-1e300;
  for(int rs=rs0; rs<rs0+nrs; rs++){
    SEED_RANK=rs;
    char tw[MAXT+4]; int T=draft_consensus_free(R,ofs,ln,np_,L,tw);
    if(MODE&4){ T=polish_splice(R,ofs,ln,np_,tw,T,L,60); if(T!=L) T=force_len(R,ofs,ln,np_,tw,T,L); }
    else {
      if(!(MODE&1)) T=polish(R,ofs,ln,np_,tw,T);
      T=force_len(R,ofs,ln,np_,tw,T,L);
      if(MODE&8) polish_fixed2(R,ofs,ln,np_,tw,L);
      else if(!(MODE&2)) polish_fixed(R,ofs,ln,np_,tw,L); }
    double v=total_ll(R,ofs,ln,np_,tw,L);
    if(v>best_ll){ best_ll=v; memcpy(best_t,tw,L); }
    if(v/np_ > LL_OK) break;
  }
  memcpy(t,best_t,L);
  for(int k=0;k<nr;k++) fb(R+ofs[k],ln[k],t,L,ll,NULL);
  for(int j=0;j<L;j++){ double m=ll[j][0]; for(int q=1;q<4;q++) if(ll[j][q]>m) m=ll[j][q]; for(int q=0;q<4;q++) ll[j][q]-=m; }
}

void cluster_consensus(const char*R,const int*ofs,const int*ln,int nr,int L,char*t,double ll[][4]){ cluster_consensus_rs(R,ofs,ln,nr,L,t,ll,0,RESTARTS); }
