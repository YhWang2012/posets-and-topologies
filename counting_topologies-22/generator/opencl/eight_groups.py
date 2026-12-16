"""Encode homomorphisms from every eight-element poset using fixed vertices and stars."""
from forest import *
from functools import lru_cache
from math import factorial

def masks(E,k,L):
    return (sum(1<<i for i,x in enumerate(L)if(x,k)in E),
            sum(1<<i for i,x in enumerate(L)if(k,x)in E))
def encode(L,V,R,E,F):
    # For each remaining leaf use Hasse edges; two different components interact
    # solely through fixed vertices. All pivot and centre comparisons are retained.
    rel=tuple((i,j)for i,a in enumerate(L)for j,b in enumerate(L)if(a,b)in R)
    isolated=[];sums=[]
    for c,T in F:
        if c in L: continue
        if not T:
            isolated.append(masks(E,c,L))
            continue
        trial=[(c,T)]
        if len(T)==1:trial.append((T[0],(c,)))
        def part(a,S):
            lo,hi=masks(R,a,L)
            return (-bin(lo|hi).count('1'),lo,hi,tuple(sorted(masks(E,v,L+(a,))for v in S)))
        sums.append(min(part(a,T)for a,T in trial)[1:])
    assert len(isolated)+sum(1+len(T)for l,h,T in sums)==8-len(L)
    return rel,tuple(sorted(isolated)),tuple(sorted(sums))

def classify8(lookup=None):
    V=tuple(range(8));groups=defaultdict(Counter)
    stat=Counter()
    for line in Path('atlas8.tsv').read_text().splitlines():
        q,j,w,*z=map(int,line.split())
        R,E=edge_sets(z)
        # Prefer a cover of size <=3. Otherwise fix two vertices with
        # a residual star forest, then try covers of size 4 and so on.
        for s,allowed in ((2,0),(3,0),(2,3),(4,0),(3,2),(5,0)):
            cand=[]
            for L in combinations(V,s):
                edges=[(a,b)for a,b in E if a not in L and b not in L]
                if not allowed and edges:continue
                F=star(V,edges)
                if F is None:continue
                p=sum(bool(T)for c,T in F)
                if p>allowed:continue
                nr=sum((a,b)in R for a in L for b in L)
                cand.append((p,-nr,L,F))
            if not cand:continue
            n,h,*_=min(cand)
            trials=[]
            for a,b,H,F in cand:
                if (a,b)!=(n,h):continue
                for L in permutations(H):
                    if h<0 and (L[0],L[1])not in R:continue
                    rel,iso,sums=encode(L,V,R,E,F)
                    # Prefer dense prefixes, then a canonical ordering.
                    pref=tuple(-sum(i<k and j<k for i,j in rel)for k in range(3,s))
                    trials.append((pref,rel,iso,sums))
            pref,rel,iso,sums=min(trials)
            groups[s,rel,bool(n)][iso,sums]+=w
            if lookup is not None:
                key=((s,rel,bool(n)),(iso,sums))
                assert key not in lookup
                lookup[key]=(q,j,w)
            stat[s,n,-h]+=1
            break
        else:raise AssertionError(q)
    assert sum(stat.values())==16999
    assert sum(sum(t.values())for t in groups.values())==431723379
    print('cases',stat,flush=True)
    for k,T in sorted(groups.items()):
        print(k,len(T),sum(T.values()),'star types',len(set(v for a,b in T for v in b)),flush=True)
    return groups
if __name__=='__main__':classify8()
