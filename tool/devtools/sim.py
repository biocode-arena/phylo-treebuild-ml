import sys,re,numpy as np
from scipy.linalg import expm
sys.setrecursionlimit(1000000)
n=int(sys.argv[1]); L=int(sys.argv[2]); typ=sys.argv[3]; gapfrac=float(sys.argv[4]); out=sys.argv[5]; seed=int(sys.argv[6]) if len(sys.argv)>6 else 1; sc=float(sys.argv[7]) if len(sys.argv)>7 else 1.0
rng=np.random.default_rng(seed)
if typ=='dna':
    S=4; alpha='ACGT'; pi=np.array([.3,.2,.2,.3]); E=np.zeros((4,4)); ex=[1,3,.7,.8,4,1];k=0
    for a in range(4):
        for b in range(a+1,4): E[a,b]=E[b,a]=ex[k];k+=1
else:
    S=20; alpha='ARNDCQEGHILKMFPSTWYV'
    src=open('treebuild/src/model.h').read()
    ex=[float(x) for x in re.search(r'LG_EXCH\[190\] = \{(.*?)\};',src,re.S).group(1).replace('\n','').split(',')]
    pi=np.array([float(x) for x in re.search(r'LG_FREQ\[20\] = \{(.*?)\};',src,re.S).group(1).replace('\n','').split(',')]); pi/=pi.sum()
    E=np.zeros((20,20));k=0
    for i in range(1,20):
        for j in range(i): E[i,j]=E[j,i]=ex[k];k+=1
Q=E*pi[None,:]; np.fill_diagonal(Q,-Q.sum(1)); Q/=-(pi*np.diag(Q)).sum()
# random tree: Yule
nodes=[[ ] for _ in range(1)]  # children
lens={}
leaves=[0]; ch={0:[]}; nid=1
while len(leaves)<n:
    i=rng.integers(len(leaves)); x=leaves[i]
    a,b=nid,nid+1; nid+=2; ch[x]=[a,b]; ch[a]=[];ch[b]=[]
    leaves[i]=a; leaves.append(b)
for x in ch:
    for c in ch[x]:
        lens[c]= sc*(rng.exponential(0.25) if not ch[c] else rng.exponential(0.06))
rates=rng.gamma(0.7,1/0.7,size=L)
seqs={}
def sim(x,s):
    if not ch[x]: seqs[x]=s; return
    for c in ch[x]:
        t=lens[c]; ns=s.copy()
        # group sites by rate bins for efficiency
        bins=np.quantile(rates,np.linspace(0,1,17)); idx=np.clip(np.searchsorted(bins,rates)-1,0,15)
        for bi in range(16):
            m=idx==bi
            if not m.any(): continue
            r=rates[m].mean(); P=expm(Q*t*r); cp=np.cumsum(P,1)
            u=rng.random(m.sum()); old=s[m]
            ns[m]=(u[:,None]>cp[old]).sum(1).clip(0,S-1)
        sim(c,ns)
sim(0,rng.choice(S,size=L,p=pi))
lab={x:f"T{i+1:06d}" for i,x in enumerate(sorted(seqs))}
with open(out+'/msa.fasta','w') as f:
    for x in sorted(seqs):
        s=np.array(list(alpha))[seqs[x]]
        if gapfrac>0:
            g=np.zeros(L,bool); 
            while g.mean()<gapfrac*rng.uniform(0.6,1.4) and g.mean()<0.97:
                st=rng.integers(L); ln=int(rng.exponential(L*0.05))+1; g[st:st+ln]=True
            s[g]='-'
        f.write(f">{lab[x]}\n{''.join(s)}\n")
def nw(x):
    if not ch[x]: return lab[x]
    return '('+','.join(f"{nw(c)}:{lens[c]:.6f}" for c in ch[x])+')'
open(out+'/true.nwk','w').write(nw(0)+';\n')
