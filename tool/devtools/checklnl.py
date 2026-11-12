import sys,re,numpy as np
from scipy.linalg import expm
sys.setrecursionlimit(100000)
par=open(sys.argv[3]).read().split('PARAMS')[1].split()
i=par.index('pi'); j=par.index('exch'); k=par.index('rates')
pi=np.array(list(map(float,par[i+1:j]))); ex=list(map(float,par[j+1:k])); rates=np.array(list(map(float,par[k+1:k+5])))
S=len(pi); E=np.zeros((S,S)); t=0
for a in range(S):
    for b in range(a+1,S): E[a,b]=E[b,a]=ex[t]; t+=1
Q=E*pi[None,:]; np.fill_diagonal(Q,-Q.sum(1)); Q/= -(pi*np.diag(Q)).sum()
seqs={};name=None
for l in open(sys.argv[1]):
    l=l.strip()
    if l.startswith('>'): name=l[1:].split()[0]; seqs[name]=''
    else: seqs[name]+=l.upper()
m={'A':0,'C':1,'G':2,'T':3}
def tipv(sq):
    v=np.ones((len(sq),4))
    for i,c in enumerate(sq):
        if c in m: v[i]=0; v[i,m[c]]=1
    return v
s=open(sys.argv[2]).read().strip().rstrip(';')
toks=re.findall(r'\(|\)|,|:[^,();]+|[^,():;]+',s)
pos=0
def parse():
    global pos
    if toks[pos]=='(':
        pos+=1; ch=[]
        while True:
            c=parse(); bl=0
            if toks[pos].startswith(':'): bl=float(toks[pos][1:]); pos+=1
            ch.append((c,bl))
            if toks[pos]==',': pos+=1; continue
            if toks[pos]==')': pos+=1; break
        return ch
    nm=toks[pos]; pos+=1; return nm
tree=parse()
def part(node,r):
    if isinstance(node,str): return tipv(seqs[node])
    out=None
    for c,bl in node:
        P=expm(Q*bl*r); v=part(c,r)@P.T
        out=v if out is None else out*v
    return out
L=0
for r in rates: L=L+ (part(tree,r)@pi)/len(rates)
print("numpy lnL", np.log(L).sum())
