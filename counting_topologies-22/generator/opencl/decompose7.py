from seven_origins import *
def groups7(t=7):
    groups=classify(t);stars=Counter();legacy=defaultdict(Counter)
    for (s,ma,rel),terms in groups.items():
        if s<4:
            legacy[s,rel].update(terms)
            continue
        for term,w in terms.items():
            E=set((a,b)for a,b in rel if not any((a,c)in rel and(c,b)in rel for c in range(4)))
            for i,(lo,hi)in enumerate(term):
                if lo and hi:
                    E={e for e in E if not (lo>>e[0]&1 and hi>>e[1]&1)}
                for a in range(4):
                    if lo>>a&1:E.add((a,i+4))
                    if hi>>a&1:E.add((i+4,a))
            V=range(t);R=set(E)
            for a in V:
                for b in V:
                    for c in V:
                        if (b,a)in R and (a,c)in R:R.add((b,c))
            assert sorted((a,b)for a,b in R if a<4 and b<4)==list(rel)
            cand=[]
            for x,y in permutations(V,2):
                if (y,x)in R:continue
                f=star(V,[(a,b)for a,b in E if a not in (x,y) and b not in (x,y)])
                if f is None:continue
                items=[];isol=[]
                def prop(k,L):
                    return (sum(1<<i for i,a in enumerate(L) if (a,k)in E),sum(1<<i for i,a in enumerate(L) if(k,a)in E))
                for c,leaf in f:
                    if c in(x,y):continue
                    if not leaf:isol.append(prop(c,(x,y)));continue
                    opts=[(c,leaf)]
                    if len(leaf)==1:opts.append((leaf[0],(c,)))
                    var=[]
                    for a,S in opts:
                        p=sum(1<<i for i,b in enumerate((x,y))if(b,a)in R)
                        q=sum(1<<i for i,b in enumerate((x,y))if(a,b)in R)
                        var.append((-(p|q).bit_count()if hasattr(int,'bit_count')else -bin(p|q).count('1'),p,q,tuple(sorted(prop(h,(x,y,a))for h in S))))
                    items.append(min(var)[1:])
                assert len(items)==2
                cand.append((int((x,y)not in R),tuple(sorted(isol)),tuple(sorted(items))))
            if cand:stars[min(cand)]+=w
            else:legacy[s,rel][term]+=w
    print('stars',len(stars),'sums',len(set(p for a,b,c in stars for p in c)),flush=True)
    print('exceptions',[(r,len(g))for(s,r),g in legacy.items()if s==4],flush=True)
    assert sum(sum(v.values())for v in legacy.values())+sum(stars.values())==6129859
    return legacy,stars
if __name__=='__main__':groups7()
