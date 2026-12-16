"""Classify Hasse diagrams by deleting k vertices to leave a star forest."""
from collections import Counter,defaultdict
from itertools import combinations,permutations
from pathlib import Path
import sys,json
def edge_sets(z):
    V=range(len(z))
    R={(i,j) for j in V for i in V if z[j]>>i&1}
    E={(i,j) for i,j in R if not any((i,h)in R and (h,j)in R for h in V)}
    return R,E
def star(V,E):
    n=len(V);adj=[set()for _ in range(n)]
    for i,j in E:adj[i].add(j);adj[j].add(i)
    done=set();ans=[]
    for i in V:
        if i in done or len(adj[i])<2:continue
        if any(len(adj[j])>1 for j in adj[i]):return None
        done.add(i);done.update(adj[i]);ans.append((i,tuple(adj[i])))
    for i in V:
        if i in done:continue
        done.add(i);done.update(adj[i]);ans.append((i,tuple(adj[i])))
    return ans
def search(t,k):
    ct=Counter();ans=[];allw=0;fail=0
    for s in Path(f'atlas{t}.tsv').read_text().splitlines():
        idx,j,w,*z=map(int,s.split());V=range(t)
        R,E=edge_sets(z)
        allw+=w
        choices=[]
        for L in combinations(V,k):
            F=star(V,[(a,b)for a,b in E if a not in L and b not in L])
            if F is not None:
                size=sum(bool(S) for c,S in F)
                nr=sum((a,b)in R for a in L for b in L)
                choices.append((size,-nr,L))
        if choices:
            a,b,L=min(choices);ct[(a,-b)]+=1
            ans.append(([L for x,y,L in choices if x==a and y==b],w,z))
        else:
            ct['fail']+=1
            if fail<5:print('fail',idx,z,E)
            fail+=1
    print('t',t,'k',k,len(ans),'total mass',allw,'distribution (stars, fixed comparisons)',ct,flush=True)
    if not fail:Path(f'star{t}x{k}.json').write_text(json.dumps(ans,separators=(',',':')))
if __name__=='__main__':
    for a in sys.argv[1:]:search(*map(int,a.split(',')))
