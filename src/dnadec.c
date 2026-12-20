/* dnadec: reads -> clusters -> soft consensus, all in C.
 * usage: dnadec R1.txt out.bin L [maxreads=12] [frac_passA=0.25] [seed=1]
 * Input: official dt4dds-challenges R1 txt (one read per line, adapter + padding) or already-trimmed reads.
 * Output (binary): int32 ncl; then per cluster: int32 nreads, int8 draft[L], float ll[L][4] (natural log-lik, max-normalised).
 * Build: gcc -O3 -march=native -fopenmp -o dnadec dnadec.c -lm   (cons.c + splice.c in same dir) */
#include <stdio.h>
#include <stdint.h>
#include <time.h>
#include "cons.c"

#define K 15
#define INVM 930461u  /* inverse of the codec index scrambler mod 2^20 (codec.py INV_MUL) */
static double wall(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static const char AD[]="AGATCGGAAGAGC";

static int cut_adapter(const char*s,int n){
  for(int p=20;p+13<=n;p++){ if(s[p]=='A'&&s[p+1]=='G'&&!memcmp(s+p,AD,13)) return p; }
  for(int p=20;p+13<=n;p++){ int mm=0; for(int q=0;q<13&&mm<=2;q++) mm+=s[p+q]!=AD[q]; if(mm<=2) return p; }
  return n>90?90:n;
}
static uint64_t rs64;
static uint64_t xr(void){ rs64^=rs64<<13; rs64^=rs64>>7; rs64^=rs64<<17; return rs64; }

static int find(int*par,int x){ while(par[x]!=x){ par[x]=par[par[x]]; x=par[x]; } return x; }

int main(int argc,char**argv){
  if(argc<4){ fprintf(stderr,"usage: dnadec R1.txt out.bin L [maxreads] [fracA] [seed]\n"); return 1; }
  int L=atoi(argv[3]); int maxreads=argc>4?atoi(argv[4]):12;
  int SEEDS=getenv("SEEDS")?atoi(getenv("SEEDS")):2, VOTEA=getenv("VOTEA")?atoi(getenv("VOTEA")):3, VLINK=getenv("VLINK")?atoi(getenv("VLINK")):4, MINK=getenv("MINK")?atoi(getenv("MINK")):2; double fracA=argc>5?atof(argv[5]):0.25; rs64=argc>6?strtoull(argv[6],0,10)*2654435761ULL+1:88172645463325252ULL;
  double T0=wall();
  /* ---- read + trim ---- */
  FILE*f=fopen(argv[1],"r"); if(!f){perror("in");return 1;}
  size_t cap=1<<26, used=0; char*B=malloc(cap); long rcap=1<<22, nr=0; int64_t*off=malloc(8*rcap); uint8_t*len=malloc(rcap);
  static char line[4096]; signed char lut[256]; memset(lut,-1,256); lut['A']=0;lut['C']=1;lut['G']=2;lut['T']=3;
  while(fgets(line,sizeof line,f)){
    int n=strcspn(line,"\r\n"); if(n<30) continue;
    if(line[0]=='>'||line[0]=='@'||line[0]=='+') continue;
    int m=cut_adapter(line,n); if(m<30) continue; if(m>200) m=200;
    if(used+m>cap){ cap*=2; B=realloc(B,cap); }
    if(nr==rcap){ rcap*=2; off=realloc(off,8*rcap); len=realloc(len,rcap); }
    int ok=1; for(int i=0;i<m;i++){ signed char v=lut[(unsigned char)line[i]]; if(v<0){ok=0;break;} B[used+i]=v; }
    if(!ok) continue;
    off[nr]=used; len[nr]=m; used+=m; nr++;
  }
  fclose(f);
  double T1=wall(); fprintf(stderr,"[dnadec] read %ld reads (%.0f MB) in %.1fs\n",nr,used/1e6,T1-T0);
  /* ---- random order ---- */
  int32_t*perm=malloc(4*nr); for(long i=0;i<nr;i++) perm[i]=i;
  for(long i=nr-1;i>0;i--){ long j=xr()%(i+1); int32_t t=perm[i]; perm[i]=perm[j]; perm[j]=t; }
  /* ---- pass A: greedy k-mer clustering on a subsample ---- */
  uint64_t TS=1ULL<<(2*K); int32_t*tab=malloc(4*TS); memset(tab,0xff,4*TS);
  uint64_t KM=TS-1;
  long nA=(long)(nr*fracA); if(nA<1) nA=nr;
  int ccap=1<<20, ncl=0; int32_t*seeds=malloc(4*ccap);
  int32_t*assignA=malloc(4*nA);
  for(long q=0;q<nA;q++){
    long r=perm[q]; const char*s=B+off[r]; int n=len[r];
    int32_t vc[64]; int vn[64], nv=0; uint64_t h=0;
    for(int i=0;i<n;i++){ h=((h<<2)|s[i])&KM; if(i<K-1) continue; int32_t c=tab[h]; if(c<0) continue;
      int z; for(z=0;z<nv;z++) if(vc[z]==c){vn[z]++;break;} if(z==nv && nv<64){vc[nv]=c;vn[nv]=1;nv++;} }
    int best=-1,bn=0; for(int z=0;z<nv;z++) if(vn[z]>bn){bn=vn[z];best=vc[z];}
    int c; if(bn>=VOTEA) c=best; else { if(ncl==ccap){ccap*=2;seeds=realloc(seeds,4*ccap);} c=ncl++; seeds[c]=0; }
    assignA[q]=c;
    if(seeds[c]<SEEDS){ seeds[c]++; h=0; for(int i=0;i<n;i++){ h=((h<<2)|s[i])&KM; if(i>=K-1 && tab[h]<0) tab[h]=c; } }
  }
  double T2=wall(); fprintf(stderr,"[dnadec] pass A: %ld reads -> %d clusters in %.1fs\n",nA,ncl,T2-T1);
  /* ---- drafts for pass-A clusters with >= MINA reads; dedupe by the 12-nt index field ---- */
  int MINA=getenv("MINA")?atoi(getenv("MINA")):3, IDXP=getenv("IDXP")?atoi(getenv("IDXP")):34;
  long*ca=calloc(ncl+1,8); for(long q=0;q<nA;q++) ca[assignA[q]+1]++;
  for(int i=0;i<ncl;i++) ca[i+1]+=ca[i];
  long*cp=malloc(8*(ncl+1)); memcpy(cp,ca,8*(ncl+1)); int32_t*memA=malloc(4*nA);
  for(long q=0;q<nA;q++) memA[cp[assignA[q]]++]=perm[q];
  int ndr=0; int32_t*dl=malloc(4*ncl); for(int i=0;i<ncl;i++) if(ca[i+1]-ca[i]>=MINA) dl[ndr++]=i;
  char*drafts=malloc((size_t)ndr*L); uint32_t*key=malloc(4*ndr); int32_t*dsz=malloc(4*ndr);
  #pragma omp parallel
  { char*Rb=malloc(64*256); int ofs[64], ln[64];
    #pragma omp for schedule(dynamic,256)
    for(int z=0;z<ndr;z++){ int c=dl[z]; long a0=ca[c]; int k=(int)(ca[c+1]-a0); if(k>8) k=8;
      int o=0; for(int q=0;q<k;q++){ long r=memA[a0+q]; int n=len[r]; if(n>MAXR)n=MAXR; memcpy(Rb+o,B+off[r],n); ofs[q]=o; ln[q]=n; o+=n; }
      char t[MAXT+4]; draft_consensus(Rb,ofs,ln,k,L,t); memcpy(drafts+(size_t)z*L,t,L);
      uint32_t v=0; for(int j=0;j<12;j++) v=(v<<2)|t[IDXP+j]; key[z]=v; dsz[z]=(int)(ca[c+1]-a0); }
    free(Rb); }
  /* dedupe: drafts in order of pass-A size; a draft sharing >= DUPV 15-mers with an earlier kept draft is a duplicate */
  int DUPV=getenv("DUPV")?atoi(getenv("DUPV")):10;
  int32_t*ord=malloc(4*ndr); for(int z=0;z<ndr;z++) ord[z]=z;
  { int cmp(const void*x,const void*y){ int a=*(const int32_t*)x,b=*(const int32_t*)y; return dsz[b]-dsz[a]; } qsort(ord,ndr,4,cmp); }
  memset(tab,0xff,4*TS);
  int nu_=0; int32_t*uniq=malloc(4*ndr); long ndup=0;
  for(int q=0;q<ndr;q++){ const char*t=drafts+(size_t)ord[q]*L; uint64_t h=0;
    int32_t vc[64]; int vn[64], nv=0;
    for(int i=0;i<L;i++){ h=((h<<2)|t[i])&KM; if(i<K-1) continue; int32_t c=tab[h]; if(c<0) continue;
      int z; for(z=0;z<nv;z++) if(vc[z]==c){vn[z]++;break;} if(z==nv && nv<64){vc[nv]=c;vn[nv]=1;nv++;} }
    int bn=0; for(int z=0;z<nv;z++) if(vn[z]>bn) bn=vn[z];
    if(bn>=DUPV){ ndup++; continue; }
    int u=nu_++; uniq[u]=ord[q]; h=0; for(int i=0;i<L;i++){ h=((h<<2)|t[i])&KM; if(i>=K-1 && tab[h]<0) tab[h]=u; } }
  (void)key;
  double T3=wall(); fprintf(stderr,"[dnadec] drafts: %d pass-A clusters with >=%d reads -> %d kept, %ld duplicates, %.1fs\n",ndr,MINA,nu_,ndup,T3-T2);
  /* ---- pass B: assign every read to a kept draft ---- */
  int VOTEB=getenv("VOTEB")?atoi(getenv("VOTEB")):3;
  int32_t*asg=malloc(4*nr);
  #pragma omp parallel for schedule(dynamic,4096)
  for(long r=0;r<nr;r++){
    const char*s=B+off[r]; int n=len[r];
    int32_t vc[64]; int vn[64], nv=0; uint64_t h=0;
    for(int i=0;i<n;i++){ h=((h<<2)|s[i])&KM; if(i<K-1) continue; int32_t c=tab[h]; if(c<0) continue;
      int z; for(z=0;z<nv;z++) if(vc[z]==c){vn[z]++;break;} if(z==nv && nv<64){vc[nv]=c;vn[nv]=1;nv++;} }
    int best=-1,bn=0; for(int z=0;z<nv;z++) if(vn[z]>bn){bn=vn[z];best=vc[z];}
    asg[r]= bn>=VOTEB? best : -1;
  }
  free(tab);
  /* ---- round 2: greedy-cluster reads left unassigned, draft them, add new drafts ---- */
  if(!getenv("NOROUND2")){
    long nleft=0; for(long q=0;q<nr;q++){ long r=perm[q]; if(asg[r]<0) nleft++; }
    int32_t*left=malloc(4*(nleft+1)); { long z=0; for(long q=0;q<nr;q++){ long r=perm[q]; if(asg[r]<0) left[z++]=r; } }
    int32_t*tab2=malloc(4*TS); memset(tab2,0xff,4*TS);
    int ccap2=1<<18, ncl2=0; int32_t*seeds2=malloc(4*ccap2); int32_t*as2=malloc(4*(nleft+1));
    for(long q=0;q<nleft;q++){ long r=left[q]; const char*s2=B+off[r]; int n=len[r];
      int32_t vc[64]; int vn[64], nv=0; uint64_t h=0;
      for(int i=0;i<n;i++){ h=((h<<2)|s2[i])&KM; if(i<K-1) continue; int32_t c=tab2[h]; if(c<0) continue;
        int z; for(z=0;z<nv;z++) if(vc[z]==c){vn[z]++;break;} if(z==nv && nv<64){vc[nv]=c;vn[nv]=1;nv++;} }
      int best=-1,bn=0; for(int z=0;z<nv;z++) if(vn[z]>bn){bn=vn[z];best=vc[z];}
      int c; if(bn>=VOTEA) c=best; else { if(ncl2==ccap2){ccap2*=2;seeds2=realloc(seeds2,4*ccap2);} c=ncl2++; seeds2[c]=0; }
      as2[q]=c;
      if(seeds2[c]<SEEDS){ seeds2[c]++; h=0; for(int i=0;i<n;i++){ h=((h<<2)|s2[i])&KM; if(i>=K-1 && tab2[h]<0) tab2[h]=c; } } }
    free(tab2);
    long*c2=calloc(ncl2+1,8); for(long q=0;q<nleft;q++) c2[as2[q]+1]++; for(int i=0;i<ncl2;i++) c2[i+1]+=c2[i];
    long*p2=malloc(8*(ncl2+1)); memcpy(p2,c2,8*(ncl2+1)); int32_t*m2=malloc(4*(nleft+1)); for(long q=0;q<nleft;q++) m2[p2[as2[q]]++]=left[q];
    int MINA2=getenv("MINA2")?atoi(getenv("MINA2")):4;
    int nd2=0; int32_t*dl2=malloc(4*(ncl2+1)); for(int i=0;i<ncl2;i++) if(c2[i+1]-c2[i]>=MINA2) dl2[nd2++]=i;
    char*dr2=malloc((size_t)nd2*L+1); int32_t*sz2=malloc(4*(nd2+1));
    #pragma omp parallel
    { char*Rb=malloc(64*256); int ofs[64], ln[64];
      #pragma omp for schedule(dynamic,256)
      for(int z=0;z<nd2;z++){ int c=dl2[z]; long a0=c2[c]; int k=(int)(c2[c+1]-a0); if(k>8) k=8;
        int o=0; for(int q=0;q<k;q++){ long r=m2[a0+q]; int n=len[r]; if(n>MAXR)n=MAXR; memcpy(Rb+o,B+off[r],n); ofs[q]=o; ln[q]=n; o+=n; }
        char t[MAXT+4]; draft_consensus(Rb,ofs,ln,k,L,t); memcpy(dr2+(size_t)z*L,t,L); sz2[z]=(int)(c2[c+1]-a0); }
      free(Rb); }
    /* add as new kept drafts (dedupe against existing ones through the pass-B table) */
    int32_t*tabB=malloc(4*TS); memset(tabB,0xff,4*TS);
    for(int u=0;u<nu_;u++){ const char*t=drafts+(size_t)uniq[u]*L; uint64_t h=0; for(int i=0;i<L;i++){ h=((h<<2)|t[i])&KM; if(i>=K-1 && tabB[h]<0) tabB[h]=u; } }
    drafts=realloc(drafts,(size_t)(ndr+nd2)*L); uniq=realloc(uniq,4*(size_t)(nu_+nd2+1));
    int added=0;
    for(int z=0;z<nd2;z++){ const char*t=dr2+(size_t)z*L; uint64_t h=0; int32_t vc[64]; int vn[64], nv=0;
      for(int i=0;i<L;i++){ h=((h<<2)|t[i])&KM; if(i<K-1) continue; int32_t c=tabB[h]; if(c<0) continue;
        int y; for(y=0;y<nv;y++) if(vc[y]==c){vn[y]++;break;} if(y==nv && nv<64){vc[nv]=c;vn[nv]=1;nv++;} }
      int bn=0; for(int y=0;y<nv;y++) if(vn[y]>bn) bn=vn[y];
      if(bn>=DUPV) continue;
      memcpy(drafts+(size_t)(ndr+added)*L,t,L); int u=nu_++; uniq[u]=ndr+added; added++;
      h=0; for(int i=0;i<L;i++){ h=((h<<2)|t[i])&KM; if(i>=K-1 && tabB[h]<0) tabB[h]=u; } }
    /* reassign only the leftover reads */
    #pragma omp parallel for schedule(dynamic,4096)
    for(long q=0;q<nleft;q++){ long r=left[q]; const char*s2=B+off[r]; int n=len[r];
      int32_t vc[64]; int vn[64], nv=0; uint64_t h=0;
      for(int i=0;i<n;i++){ h=((h<<2)|s2[i])&KM; if(i<K-1) continue; int32_t c=tabB[h]; if(c<0) continue;
        int z; for(z=0;z<nv;z++) if(vc[z]==c){vn[z]++;break;} if(z==nv && nv<64){vc[nv]=c;vn[nv]=1;nv++;} }
      int best=-1,bn=0; for(int z=0;z<nv;z++) if(vn[z]>bn){bn=vn[z];best=vc[z];}
      asg[r]= bn>=VOTEB? best : -1; }
    free(tabB);
    fprintf(stderr,"[dnadec] round 2: %ld leftover reads -> %d clusters, %d drafts, %d new kept, %.1fs\n",nleft,ncl2,nd2,added,wall()-T3);
  }
  int nroot=nu_;
  long*cnt=calloc(nroot+1,8); long unas=0;
  for(long q=0;q<nr;q++){ long r=perm[q]; if(asg[r]<0){unas++;continue;} cnt[asg[r]+1]++; }
  for(int i=0;i<nroot;i++) cnt[i+1]+=cnt[i];
  long*pos=malloc(8*(nroot+1)); memcpy(pos,cnt,8*(nroot+1)); int32_t*members=malloc(4*(cnt[nroot]+1));
  for(long q=0;q<nr;q++){ long r=perm[q]; if(asg[r]<0) continue; members[pos[asg[r]]++]=r; }
  int SAMPLE=getenv("SAMPLE")?atoi(getenv("SAMPLE")):1; int nkeep=0; for(int i=0;i<nroot;i++) if(cnt[i+1]-cnt[i]>=MINK && i%SAMPLE==0) nkeep++;
  { long h[8]={0}; for(int i=0;i<nroot;i++){ long z=cnt[i+1]-cnt[i]; h[z<2?0:z<4?1:z<8?2:z<16?3:z<32?4:z<64?5:6]++; } fprintf(stderr,"[dnadec] cluster sizes <2:%ld 2-3:%ld 4-7:%ld 8-15:%ld 16-31:%ld 32-63:%ld 64+:%ld\n",h[0],h[1],h[2],h[3],h[4],h[5],h[6]); }
  double T4=wall(); fprintf(stderr,"[dnadec] pass B: %d clusters, %d with >=%d reads, %ld reads unassigned, %.1fs\n",nroot,nkeep,MINK,unas,T4-T3);
  if(getenv("DUMPB")){ FILE*dg=fopen(getenv("DUMPB"),"wb"); fwrite(&nroot,4,1,dg);
    for(int i=0;i<nroot;i++){ int32_t z=(int32_t)(cnt[i+1]-cnt[i]); fwrite(&z,4,1,dg); fwrite(drafts+(size_t)uniq[i]*L,1,L,dg); } fclose(dg); }
  if(getenv("STOPB")) return 0;
  /* ---- consensus ---- */
  int*keep=malloc(4*nkeep); { int z=0; for(int i=0;i<nroot;i++) if(cnt[i+1]-cnt[i]>=MINK && i%SAMPLE==0) keep[z++]=i; }
  int8_t*draft=malloc((size_t)nkeep*L); float*llo=malloc(sizeof(float)*(size_t)nkeep*L*4); int32_t*nu=malloc(4*nkeep);
  init_par(); set_mode(8); set_polish_reads(maxreads); set_restarts(1,-39.6);
  /* optional index check table: retry consensus from other seed reads when the index field fails its check */
  uint8_t*chk=NULL; long nolig=getenv("NOLIG")?atol(getenv("NOLIG")):0; int RETRY=getenv("RETRY")?atoi(getenv("RETRY")):2;
  if(getenv("CHKFILE")){ FILE*cf=fopen(getenv("CHKFILE"),"rb"); if(cf){ chk=malloc(1<<20); if(fread(chk,1,1<<20,cf)!=(1<<20)){free(chk);chk=NULL;} fclose(cf);} }
  long nretry=0, nfixed=0;
  long done=0;
  #pragma omp parallel
  { _mm_setcsr(_mm_getcsr()|0x8040);
    char *Rb=malloc(64*256); int ofs[64], ln[64]; double ll[MAXT][4];
    #pragma omp for schedule(dynamic,64)
    for(int z=0;z<nkeep;z++){
      int c=keep[z]; long a=cnt[c], b=cnt[c+1]; int k=(int)(b-a); if(k>maxreads) k=maxreads; if(k>64) k=64;
      int o=0; for(int q=0;q<k;q++){ long r=members[a+q]; int n=len[r]; if(n>MAXR)n=MAXR; memcpy(Rb+o,B+off[r],n); ofs[q]=o; ln[q]=n; o+=n; }
      char t[MAXT+4];
      cluster_consensus(Rb,ofs,ln,k,L,t,ll);
      if(chk){ int IP=34; uint32_t v=0; for(int j=0;j<10;j++) v=(v<<2)|t[IP+j]; uint32_t cv=t[IP+10]*4+t[IP+11];
        uint32_t io=(v*(uint32_t)INVM)&0xFFFFF;
        int okidx = chk[v]==cv && (nolig==0 || io<nolig);
        if(!okidx && k>=8){
          #pragma omp atomic
          nretry++;
          for(int rs=1; rs<=RETRY && !okidx; rs++){ char t2[MAXT+4]; static __thread double l2[MAXT][4];
            cluster_consensus_rs(Rb,ofs,ln,k,L,t2,l2,rs,1);
            v=0; for(int j=0;j<10;j++) v=(v<<2)|t2[IP+j]; cv=t2[IP+10]*4+t2[IP+11]; io=(v*(uint32_t)INVM)&0xFFFFF;
            if(chk[v]==cv && (nolig==0 || io<nolig)){ okidx=1; memcpy(t,t2,L); memcpy(ll,l2,sizeof(double)*L*4);
              #pragma omp atomic
              nfixed++; } } } }
      memcpy(draft+(size_t)z*L,t,L); for(int j=0;j<L;j++) for(int x=0;x<4;x++) llo[((size_t)z*L+j)*4+x]=(float)ll[j][x];
      nu[z]=(int)(b-a);
      #pragma omp atomic
      done++;
      if(omp_get_thread_num()==0 && (done & 0x3fff)==0) fprintf(stderr,"[dnadec] consensus %ld/%d  %.0fs\n",done,nkeep,wall()-T4);
    }
    free(Rb);
  }
  double T5=wall(); fprintf(stderr,"[dnadec] consensus of %d clusters in %.1fs (index retries %ld, fixed %ld)\n",nkeep,T5-T4,nretry,nfixed);
  FILE*g=fopen(argv[2],"wb"); fwrite(&nkeep,4,1,g);
  for(int z=0;z<nkeep;z++){ fwrite(&nu[z],4,1,g); fwrite(draft+(size_t)z*L,1,L,g); fwrite(llo+(size_t)z*L*4,4,(size_t)L*4,g); }
  fclose(g);
  fprintf(stderr,"[dnadec] total %.1fs (read %.1f passA %.1f drafts %.1f passB %.1f consensus %.1f write %.1f)\n",wall()-T0,T1-T0,T2-T1,T3-T2,T4-T3,T5-T4,wall()-T5);
  return 0;
}
