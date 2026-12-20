/* IRA (staircase-parity) binary LDPC: construction, linear-time encoder, normalised min-sum decoder.
 * Build: gcc -O3 -march=native -fopenmp -shared -fPIC -o libldpc.so ldpc.c -lm
 * H has m=n-k rows. Info column c (0..k-1) connects to wc distinct pseudo-random rows (seeded).
 * Parity column k+i connects rows i and i+1 (staircase). Codeword = [info | parity]. */
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

typedef struct { int n,k,m; int *rptr,*cols; int *cptr,*rows; int *edge_of; } Code;
static uint64_t rs;
static uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

/* column weight profile: fraction f8 of info columns get weight 8, rest weight 3 */
static Code* build(int n,int k,unsigned long seed,double f8){
  Code*C=calloc(1,sizeof(Code)); C->n=n;C->k=k;C->m=n-k; int m=C->m; rs=seed*2654435761UL+88172645463325252UL;
  int *cw=malloc(sizeof(int)*k); long E=0;
  for(int c=0;c<k;c++){ cw[c]= ((double)(rnd()%1000000)/1e6 < f8) ? 8 : 3; if(cw[c]>m) cw[c]=m; E+=cw[c]; }
  E += 2*m-1;
  int *er=malloc(sizeof(int)*E), *ec=malloc(sizeof(int)*E); long e=0;
  /* spread info edges evenly over rows: use a shuffled stream of row ids */
  long need=0; for(int c=0;c<k;c++) need+=cw[c];
  int *stream=malloc(sizeof(int)*need); for(long i=0;i<need;i++) stream[i]=(int)(i%m);
  for(long i=need-1;i>0;i--){ long j=rnd()%(i+1); int t=stream[i];stream[i]=stream[j];stream[j]=t; }
  long sp=0;
  for(int c=0;c<k;c++){ int got=0; int rr[8];
    while(got<cw[c]){ int r=stream[sp%need]; sp++; int dup=0; for(int q=0;q<got;q++) if(rr[q]==r) dup=1; if(dup){ r=(int)(rnd()%m); dup=0; for(int q=0;q<got;q++) if(rr[q]==r) dup=1; if(dup) continue; }
      rr[got++]=r; er[e]=r; ec[e]=c; e++; } }
  for(int i=0;i<m;i++){ er[e]=i; ec[e]=k+i; e++; if(i+1<m){ er[e]=i+1; ec[e]=k+i; e++; } }
  E=e;
  C->rptr=calloc(m+1,sizeof(int)); C->cptr=calloc(n+1,sizeof(int));
  for(long i=0;i<E;i++){ C->rptr[er[i]+1]++; C->cptr[ec[i]+1]++; }
  for(int i=0;i<m;i++) C->rptr[i+1]+=C->rptr[i]; for(int i=0;i<n;i++) C->cptr[i+1]+=C->cptr[i];
  C->cols=malloc(sizeof(int)*E); C->rows=malloc(sizeof(int)*E); C->edge_of=malloc(sizeof(int)*E);
  int *rf=calloc(m,sizeof(int)), *cf=calloc(n,sizeof(int));
  for(long i=0;i<E;i++){ int r=er[i],c=ec[i]; int pr=C->rptr[r]+rf[r]++; C->cols[pr]=c; int pc=C->cptr[c]+cf[c]++; C->rows[pc]=r; C->edge_of[pc]=pr; }
  free(rf);free(cf);free(er);free(ec);free(stream);free(cw);
  return C;
}
#define MAXCODES 8
static Code* cache[MAXCODES]; static int cn[MAXCODES],ck[MAXCODES]; static unsigned long cs[MAXCODES]; static double cf8[MAXCODES]; static int ncache=0;
static Code* get(int n,int k,unsigned long seed,double f8){
  for(int i=0;i<ncache;i++) if(cn[i]==n&&ck[i]==k&&cs[i]==seed&&cf8[i]==f8) return cache[i];
  Code*C=build(n,k,seed,f8); if(ncache<MAXCODES){cache[ncache]=C;cn[ncache]=n;ck[ncache]=k;cs[ncache]=seed;cf8[ncache]=f8;ncache++;} return C; }

/* encode nb blocks: info uint8[nb*k] (0/1) -> cw uint8[nb*n] */
void ldpc_encode(int n,int k,unsigned long seed,double f8,const uint8_t*info,uint8_t*cw,int nb){
  Code*C=get(n,k,seed,f8); int m=C->m;
  #pragma omp parallel for
  for(int b=0;b<nb;b++){ const uint8_t*u=info+(long)b*k; uint8_t*x=cw+(long)b*n; memcpy(x,u,k);
    uint8_t p=0; for(int i=0;i<m;i++){ uint8_t s=0; for(int q=C->rptr[i];q<C->rptr[i+1];q++){ int c=C->cols[q]; if(c<k) s^=u[c]; } p^=s; x[k+i]=p; } }
}

/* decode nb blocks of channel LLRs (positive => bit 0). out bits; ok[b]=1 if syndrome satisfied */
void ldpc_decode(int n,int k,unsigned long seed,double f8,const float*llr,uint8_t*out,int*ok,int nb,int maxit,float alpha){
  Code*C=get(n,k,seed,f8); int m=C->m; long E=C->rptr[m];
  #pragma omp parallel for schedule(dynamic,1)
  for(int b=0;b<nb;b++){
    const float*L=llr+(long)b*n; uint8_t*x=out+(long)b*n;
    float *c2v=calloc(E,sizeof(float)), *v2c=malloc(sizeof(float)*E), *post=malloc(sizeof(float)*n);
    int success=0;
    for(int it=0;it<maxit;it++){
      /* variable update */
      for(int v=0;v<n;v++){ float s=L[v]; for(int q=C->cptr[v];q<C->cptr[v+1];q++) s+=c2v[C->edge_of[q]];
        post[v]=s; x[v]= s<0; for(int q=C->cptr[v];q<C->cptr[v+1];q++){ int e=C->edge_of[q]; v2c[e]=s-c2v[e]; } }
      /* syndrome check */
      int bad=0; for(int i=0;i<m && !bad;i++){ uint8_t s=0; for(int q=C->rptr[i];q<C->rptr[i+1];q++) s^=x[C->cols[q]]; if(s) bad=1; }
      if(!bad){ success=1; break; }
      /* check update: alpha>0 -> normalised min-sum; alpha<=0 -> sum-product via phi(x)=-log(tanh(x/2)) */
      if(alpha>0){
      for(int i=0;i<m;i++){ float m1=1e30f,m2=1e30f; int am=-1, sg=0;
        for(int q=C->rptr[i];q<C->rptr[i+1];q++){ float a=v2c[q]; if(a<0){sg^=1;a=-a;} if(a<m1){m2=m1;m1=a;am=q;} else if(a<m2) m2=a; }
        for(int q=C->rptr[i];q<C->rptr[i+1];q++){ float mag= q==am?m2:m1; int s=sg ^ (v2c[q]<0); c2v[q]= alpha*(s?-mag:mag); } }
      } else {
      for(int i=0;i<m;i++){ double tot=0; int sg=0;
        for(int q=C->rptr[i];q<C->rptr[i+1];q++){ double a=v2c[q]; if(a<0){sg^=1;a=-a;} if(a<1e-7)a=1e-7; if(a>30)a=30; double ph=-log(tanh(a/2)); post[0]=0; tot+=ph; v2c[q]=(float)(v2c[q]<0?-ph:ph); }
        for(int q=C->rptr[i];q<C->rptr[i+1];q++){ double ph=fabs(v2c[q]); double r=tot-ph; if(r<1e-7)r=1e-7; if(r>30)r=30; double mag=-log(tanh(r/2)); int s=sg ^ (v2c[q]<0); c2v[q]=(float)(s?-mag:mag); } }
      }
    }
    ok[b]=success; free(c2v);free(v2c);free(post);
  }
}
