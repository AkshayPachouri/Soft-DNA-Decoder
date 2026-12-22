import sys, os, time, ctypes, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault('CONS_LIB', os.path.join(HERE,'..','build','libcons.so'))
sys.path.insert(0, os.path.join(HERE,'..','py'))
import common as C
lib=C._lib
lib.set_seed_len.argtypes=[ctypes.c_int]; lib.set_trunc.argtypes=[ctypes.c_double]
lib.set_mode.argtypes=[ctypes.c_int]; lib.set_restarts.argtypes=[ctypes.c_int,ctypes.c_double]
lib.set_hp.argtypes=[ctypes.c_double]*5; lib.set_cands.argtypes=[ctypes.c_int,ctypes.c_int]; lib.set_polish_reads.argtypes=[ctypes.c_int]
D=os.environ.get('CNR', os.path.join(HERE,'clustered-nanopore-reads-dataset'))+'/'
cent=[l.strip() for l in open(D+'Centers.txt') if l.strip()]
cl=[];cur=[]
for l in open(D+'Clusters.txt'):
    l=l.strip()
    if l.startswith('='): cl.append(cur);cur=[]
    elif l: cur.append(l)
if cur: cl.append(cur)
cl=cl[1:1+len(cent)]
L=110
d,ed,ins,ei,eps=[float(x) for x in os.environ.get('PAR','0.03 0.2 0.02 0.2 0.022').split()]
lib.set_params(d,ed,ins,ei,eps)
# deletion probability by length of the letter run (1,2,3,4,5+); HP=off keeps one rate for all
if os.environ.get('HP','')!='off': lib.set_hp(*map(float,os.environ.get('HP','0.03 0.038 0.061 0.098 0.186').split()))
lib.set_cands(*map(int,os.environ.get('CANDS','64 32').split())); lib.set_polish_reads(int(os.environ.get('PR','40'))); lib.set_trunc(float(os.environ.get('T0','0.9'))); lib.set_seed_len(L)
lib.set_mode(int(os.environ.get('MODE','12'))); lib.set_restarts(int(os.environ.get('RS','4')),float(os.environ.get('LLOK','-39.6')))
maxr=int(os.environ.get('MAXR','60')); sub=os.environ.get('SUB')
idx=list(range(len(cent))) if not sub else list(range(*map(int,sub.split(':'))))
cap=int(os.environ.get('CAP','0'))
clusters=[C.seqs_to_arr(cl[i][:cap] if cap else cl[i]) if cl[i] else C.seqs_to_arr([cent[i][:0]+'A'*L]) for i in idx]
nonempty=np.array([len(cl[i])>0 for i in idx])
t0=time.time()
dr,ll,nu=C.consensus(clusters,L,maxr)
t=time.time()-t0
tru=np.array(C.seqs_to_arr([cent[i] for i in idx]))
ok=(dr==tru).all(1)&nonempty
ham=((dr!=tru).sum(1))
print(f"clusters {len(idx)} nonempty {nonempty.sum()} exact {ok.sum()} = {ok.mean()*100:.2f}% of all, {ok.sum()/nonempty.sum()*100:.2f}% of nonempty; mean hamming {ham[nonempty].mean():.3f}; base acc {1-ham[nonempty].sum()/(nonempty.sum()*L):.5f}; time {t:.1f}s")
np.save(os.environ.get('OUT','/tmp/msft_ok.npy'),ok)
if os.environ.get('FAIL'):
    import collections
    sz=np.array([len(cl[i]) for i in idx])
    f=~ok
    print('fail by cluster size', sorted(collections.Counter(np.minimum(sz[f],20)//5*5).items()))
    print('fail hamming hist', sorted(collections.Counter(np.minimum(ham[f],20)).items()))
if os.environ.get('FAIL2'):
    def ed(a,b):
        n,m=len(a),len(b); prev=list(range(m+1))
        for i in range(1,n+1):
            cur=[i]+[0]*m
            for j in range(1,m+1): cur[j]=min(prev[j]+1,cur[j-1]+1,prev[j-1]+(a[i-1]!=b[j-1]))
            prev=cur
        return prev[m]
    rows=[]
    for k in np.where(~ok & nonempty)[0]:
        i=idx[k]; s=''.join('ACGT'[x] for x in dr[k]); e=ed(s,cent[i])
        rd=[ed(r,cent[i]) for r in cl[i][:20]]; close=np.mean([x<=20 for x in rd])
        rows.append((len(cl[i]),e,round(close,2)))
    import collections
    print('fail consensus edit dist', sorted(collections.Counter(min(r[1],10) for r in rows).items()))
    print('fails with <50% reads near center (malformed):', sum(r[2]<0.5 for r in rows), 'of', len(rows))
    print([r for r in rows if r[1]>=5][:30])
if os.environ.get('FAIL3'):
    n=0; maj=0
    for k in np.where(~ok & nonempty)[0]:
        i=idx[k]; s=''.join('ACGT'[x] for x in dr[k]); c=cent[i]
        p=next(j for j in range(L) if s[j]!=c[j]); q=max(j for j in range(L) if s[j]!=c[j])
        if q-p>12: continue
        a=max(0,p-6); b=min(L,q+7)
        cs=c[a:b]; ss=s[a:b]
        nc=sum(cs in r for r in cl[i]); ns=sum(ss in r for r in cl[i])
        n+=1; maj+= ns>nc
        if n<=8: print(len(cl[i]), 'center-window reads',nc,'consensus-window reads',ns, cs, ss)
    print('local failures',n,'where more reads support our consensus than the center:',maj)
