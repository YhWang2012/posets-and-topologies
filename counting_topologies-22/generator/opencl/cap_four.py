"""Compile a capped four-label arm from all 219 labelled four-point posets."""
from itertools import permutations,combinations
from path3_oracle import ideals,posets
from collections import defaultdict,Counter
assert __debug__
def patterns():
    ret=defaultdict(Counter);V=range(4)
    for p in posets(4):
        R={(i,j)for j in V for i in V if p[j]>>i&1}
        E={(i,j)for i,j in R if all((i,t)not in R or(t,j)not in R for t in V)}
        D=ideals(p)
        for b in range(5):
            I=(1<<b)-1
            if I not in D:continue
            for L in D:
                if L&~I:continue
                M={i for i in V if L>>i&1 and all(not(L>>j&1)or (i,j)not in R for j in V)}
                def encode(P,cap):
                    terms=[]
                    for j in V:
                        if j in P:continue
                        lower=sum(1<<k for k,v in enumerate(P)if (v,j)in E)
                        upper=sum(1<<k for k,v in enumerate(P)if (j,v)in E)
                        terms.append((lower,upper,int(cap and j in M)))
                    return tuple(sorted(terms))
                def cover(P):return all(i in P or j in P for i,j in E)
                if len(M)<=1:
                    cand=[]
                    for pair in permutations(V,2):
                        if M and pair[0]not in M:continue
                        if not cover(pair):continue
                        cmp=int(pair in R)+2*int(pair[::-1]in R)
                        cand.append((int(not cmp),cmp,encode(pair,False)))
                    _,rel,terms=min(cand)
                    kind='one' if M else 'none'
                elif len(M)==2 and cover(M):
                    terms=min(encode(pair,False)for pair in permutations(M))
                    kind='both';rel=0
                elif len(M)==4:
                    terms=encode((),True);kind='all';rel=0
                else:
                    hubs=[i for i in V if i not in M and cover([i])]
                    if hubs:
                        terms=min(encode([i],True) for i in hubs)
                        kind='star';rel=0
                    else:
                        assert len(M)==2
                        pair,=[pp for pp in permutations(set(V)-M)if pp in E]
                        terms=encode(pair,True)
                        kind='chain';rel=1
                        assert all((a|d)in (1,2)and a*d==0 and c for a,d,c in terms)
                ret[kind,rel,b][terms]+=1
    return ret
def name(a,d,c):
    if c:return {(0,0):'V',(1,0):'ax',(2,0):'ay',(0,1):'bx',(0,2):'by'}[a,d]
    return {(0,0):'N',(0,1):'F',(0,2):'G',(0,3):'I',(1,0):'H',(2,0):'J',(3,0):'U',(1,2):'L',(2,1):'R'}[a,d]
def spec():
    out=defaultdict(list)
    for (tag,rel,b),co in sorted(patterns().items()):
        expr='+'.join(str(w)+'UL*'+'*'.join(name(*a)for a in T)for T,w in sorted(co.items()))
        if rel==1:expr='(!(x&~y)?('+expr+'):0UL)'
        if rel==2:expr='(!(y&~x)?('+expr+'):0UL)'
        out[tag].append((b,expr))
    return out
if __name__=='__main__':
    for tag,lines in spec().items():
        print(tag)
        for b,exp in lines:print(b,exp)
