// Decay-challenge decoder: k-mer counting + index-seeded greedy de Bruijn walk -> int8 bit LLRs per oligo.
// usage: kdec R1.txt out.bin N L [K=19] [err=0.02] [clip=12]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>
static int K; static uint64_t KM; static uint64_t *keys; static uint32_t *cnts; static uint64_t TM;
static inline uint64_t hsh(uint64_t x){ x+=0x9E3779B97F4A7C15ULL; x=(x^(x>>30))*0xBF58476D1CE4E5B9ULL; x=(x^(x>>27))*0x94D049BB133111EBULL; return x^(x>>31); }
static inline uint64_t rcm(uint64_t x){ uint64_t r=0; for(int i=0;i<K;i++){ r=(r<<2)|(3-(x&3)); x>>=2;} return r; }
static inline uint64_t canon(uint64_t x){ uint64_t r=rcm(x); return r<x?r:x; }
static void add(uint64_t c){ uint64_t k=c+1, i=hsh(c)&TM;
  for(;;){ uint64_t cur=__atomic_load_n(&keys[i],__ATOMIC_RELAXED);
    if(cur==k){ __atomic_fetch_add(&cnts[i],1,__ATOMIC_RELAXED); return; }
    if(cur==0){ uint64_t z=0; if(__atomic_compare_exchange_n(&keys[i],&z,k,0,__ATOMIC_ACQ_REL,__ATOMIC_RELAXED)){ __atomic_fetch_add(&cnts[i],1,__ATOMIC_RELAXED); return;} if(z==k){ __atomic_fetch_add(&cnts[i],1,__ATOMIC_RELAXED); return;} }
    i=(i+1)&TM; } }
static inline uint32_t get(uint64_t x){ uint64_t c=canon(x), k=c+1, i=hsh(c)&TM;
  for(;;){ uint64_t cur=keys[i]; if(cur==k) return cnts[i]; if(cur==0) return 0; i=(i+1)&TM; } }
static uint16_t crc16(uint32_t v){ uint8_t b[3]={v>>16,v>>8,v}; uint16_t c=0x1D0F; for(int j=0;j<3;j++){ c^=(uint16_t)b[j]<<8; for(int t=0;t<8;t++) c= (c&0x8000)? (c<<1)^0x1021 : c<<1; } return c; }
static const double ETAB[13][4]={{0.5,0.5,0.5,0.5},
{0.0364,0.5,0.5,0.5},{0.0231,0.116,0.56,0.5},{0.0172,0.0493,0.312,0.555},{0.0100,0.0190,0.148,0.348},
{0.0061,0.0083,0.058,0.221},{0.0038,0.0042,0.0234,0.126},{0.0026,0.0026,0.0088,0.059},{0.0018,0.0018,0.0036,0.0285},
{0.0014,0.0014,0.0015,0.0114},{0.0012,0.0012,0.0014,0.0056},{0.0010,0.0010,0.0010,0.0020},{0.0008,0.0008,0.0008,0.0016}};
static int8_t code[256];
int main(int argc,char**argv){
  if(argc<5){ fprintf(stderr,"usage\n"); return 1; }
  const char*fn=argv[1],*of=argv[2]; int N=atoi(argv[3]), L=atoi(argv[4]); K=argc>5?atoi(argv[5]):19;
  double er=argc>6?atof(argv[6]):0.02, clip=argc>7?atof(argv[7]):12.0;
  KM=(K==32)?~0ULL:((1ULL<<(2*K))-1);
  memset(code,-1,256); code['A']=0; code['C']=1; code['G']=2; code['T']=3;
  double t0=omp_get_wtime();
  FILE*f=fopen(fn,"rb"); fseek(f,0,SEEK_END); long sz=ftell(f); fseek(f,0,SEEK_SET);
  char*buf=malloc(sz+1); if(fread(buf,1,sz,f)!=(size_t)sz) return 2; fclose(f); buf[sz]=0;
  long nl=0; for(long i=0;i<sz;i++) if(buf[i]=='\n') nl++;
  long*st=malloc(sizeof(long)*(nl+1)); int*ln=malloc(sizeof(int)*(nl+1)); long r=0, s=0;
  for(long i=0;i<=sz;i++) if(i==sz||buf[i]=='\n'){ if(i>s){ st[r]=s; ln[r]=(int)(i-s); r++; } s=i+1; }
  nl=r; long tot=0;
  #pragma omp parallel for reduction(+:tot)
  for(long q=0;q<nl;q++){ char*p=buf+st[q]; int n=ln[q]; char*a=memmem(p,n,"AGATCGGAAGAGC",13); if(a) n=(int)(a-p);
    while(n>0&&(p[n-1]=='C'||p[n-1]=='T')) n--; ln[q]=n; if(n>=K) tot+=n-K+1; }
  uint64_t ts=1; while(ts< (uint64_t)(tot*0.45)+1024) ts<<=1; TM=ts-1;
  keys=calloc(ts,8); cnts=calloc(ts,4);
  fprintf(stderr,"reads %ld kmers %ld table %lu (%.1f GB) prep %.1fs\n",nl,tot,ts,ts*12/1e9,omp_get_wtime()-t0);
  #pragma omp parallel for schedule(dynamic,4096)
  for(long q=0;q<nl;q++){ char*p=buf+st[q]; int n=ln[q]; uint64_t x=0; int v=0;
    for(int i=0;i<n;i++){ int c=code[(uint8_t)p[i]]; if(c<0){ v=0; x=0; continue; } x=((x<<2)|c)&KM; if(++v>=K) add(canon(x)); } }
  double t1=omp_get_wtime(); fprintf(stderr,"counted %.1fs\n",t1-t0);
  // seeds
  const uint32_t INV=930461u, MASK=(1u<<20)-1; uint64_t*seed=calloc(N,8);
  #pragma omp parallel for schedule(static,65536)
  for(uint64_t i=0;i<ts;i++){ if(!keys[i]) continue; uint64_t x=keys[i]-1; uint64_t c=cnts[i]; uint64_t cmax=(1ULL<<(64-2*K))-1; if(c>cmax) c=cmax;
    for(int o=0;o<2;o++){ uint64_t s2=o?rcm(x):x; uint64_t w=s2>>(2*(K-18)); uint32_t v=(uint32_t)(w>>16); uint16_t cr=(uint16_t)(w&0xFFFF);
      if(crc16(v)!=cr) continue; uint32_t ol=(v*INV)&MASK; if(ol>=(uint32_t)N) continue;
      uint64_t pk=(c<<(2*K))|s2; uint64_t cur=__atomic_load_n(&seed[ol],__ATOMIC_RELAXED);
      while(pk>cur && !__atomic_compare_exchange_n(&seed[ol],&cur,pk,0,__ATOMIC_ACQ_REL,__ATOMIC_RELAXED)); } }
  int M=(L-18)/2, PB=2*(L-18); int calib=getenv("NOCALIB")?0:1; uint8_t*dumpc= getenv("DUMPC")? calloc((size_t)N*L*2,1):NULL; int8_t*out=calloc((size_t)N*PB,1); long nseed=0, nbase=0;
  double le=log(1-er), lo=log(er/3);
  #pragma omp parallel for schedule(dynamic,256) reduction(+:nseed,nbase)
  for(int o=0;o<N;o++){ if(!seed[o]) continue; nseed++; uint64_t s0=seed[o]&KM;
    float P[400][4]; char have[400]; memset(have,0,L); uint8_t CT[400][2]; memset(CT,0,sizeof(CT));
    for(int p=M+18;p<M+K&&p<L;p++){ int b=(s0>>(2*(M+K-1-p)))&3; for(int j=0;j<4;j++) P[p][j]=(float)log(j==b? 0.998 : 0.002/3); have[p]=1; }
    for(int dir=0;dir<2;dir++){ uint64_t cur=s0; int p= dir==0? M+K : M-1;
      while(dir==0? p<L : p>=0){ uint32_t c[4]; uint32_t S=0; int b1=0;
        for(int b=0;b<4;b++){ uint64_t nx= dir==0? (((cur<<2)|b)&KM) : ((cur>>2)|((uint64_t)b<<(2*(K-1)))); c[b]=get(nx); S+=c[b]; if(c[b]>c[b1]) b1=b; }
        if(c[b1]==0) break; int ties=0; for(int b=0;b<4;b++) if(c[b]==c[b1]) ties++; if(ties>1 && c[b1]<=1) break;
        if(calib){ uint32_t c2=0; int b2=-1; for(int b=0;b<4;b++) if(b!=b1&&c[b]>c2){c2=c[b]; b2=b;}
          double e=ETAB[c[b1]>12?12:c[b1]][c2>3?3:c2]; if(e>0.5) e=0.5; if(e<5e-4) e=5e-4;
          for(int b=0;b<4;b++) P[p][b]=(float)log(b==b1? 1-e : (b2>=0? (b==b2? e*0.8 : e*0.1) : e/3));
        } else for(int b=0;b<4;b++) P[p][b]=(float)(c[b]*le+(S-c[b])*lo);
        { uint32_t c2=0; for(int b=0;b<4;b++) if(b!=b1&&c[b]>c2) c2=c[b]; CT[p][0]=c[b1]>255?255:c[b1]; CT[p][1]=c2>255?255:c2; }
        have[p]=1; cur= dir==0? (((cur<<2)|b1)&KM) : ((cur>>2)|((uint64_t)b1<<(2*(K-1))));
        p+= dir==0?1:-1; } }
    int8_t*ob=out+(size_t)o*PB; int q=0; if(dumpc) memcpy(dumpc+(size_t)o*L*2,CT,(size_t)L*2);
    for(int p=0;p<L;p++){ if(p>=M&&p<M+18) continue; if(have[p]){ nbase++;
        float m=P[p][0]; for(int b=1;b<4;b++) if(P[p][b]>m) m=P[p][b];
        double e[4]; for(int b=0;b<4;b++) e[b]=exp(P[p][b]-m);
        double l0=log((e[0]+e[1])/(e[2]+e[3])), l1=log((e[0]+e[2])/(e[1]+e[3]));
        if(l0>clip) l0=clip; if(l0<-clip) l0=-clip; if(l1>clip) l1=clip; if(l1<-clip) l1=-clip;
        int a0=(int)lrint(l0*8), a1=(int)lrint(l1*8); if(a0==0) a0= l0>=0?1:-1; if(a1==0) a1= l1>=0?1:-1;
        if(a0>127)a0=127; if(a0<-127)a0=-127; if(a1>127)a1=127; if(a1<-127)a1=-127; ob[q]=a0; ob[q+1]=a1; }
      q+=2; } }
  FILE*g=fopen(of,"wb"); int32_t h[2]={N,PB}; fwrite(h,4,2,g); fwrite(out,1,(size_t)N*PB,g); fclose(g);
  if(dumpc){ FILE*h=fopen(getenv("DUMPC"),"wb"); fwrite(dumpc,1,(size_t)N*L*2,h); fclose(h);} 
  fprintf(stderr,"seeded %ld/%d bases_found %.4f total %.1fs\n",nseed,N,(double)nbase/((double)N*(L-18)),omp_get_wtime()-t0);
  return 0; }
