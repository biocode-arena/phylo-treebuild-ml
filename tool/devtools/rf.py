import sys,re
def parse(s):
    s=s.strip().rstrip(';')
    toks=re.findall(r'\(|\)|,|:[^,();]+|[^,():;]+',s)
    stack=[];root=[];cur=root;
    nodes=[]
    # build nested lists
    st=[[]]
    for t in toks:
        if t=='(':
            st.append([])
        elif t==')':
            c=st.pop(); st[-1].append(c)
        elif t==',' or t.startswith(':'): pass
        else: st[-1].append(t.strip())
    return st[0][0] if len(st[0])==1 else st[0]
def splits(tree):
    leaves=[]
    def lv(t):
        if isinstance(t,str): leaves.append(t); return
        for c in t: lv(c)
    lv(tree)
    idx={n:i for i,n in enumerate(sorted(leaves))}
    full=(1<<len(leaves))-1
    out=set()
    def rec(t):
        if isinstance(t,str): return 1<<idx[t]
        m=0
        for c in t: m|=rec(c)
        k=bin(m).count('1')
        if 1<k<len(leaves)-1:
            if m&1: m=full^m
            out.add(m)
        return m
    rec(tree)
    return out,len(leaves)
a,n=splits(parse(open(sys.argv[1]).read()))
b,n2=splits(parse(open(sys.argv[2]).read()))
assert n==n2,(n,n2)
rf=len(a^b)
print(f"RF={rf} nRF={rf/(2*(n-3)):.4f} n={n}")
