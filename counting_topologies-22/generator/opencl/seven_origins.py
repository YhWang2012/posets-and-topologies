from forest import *
def classify(t):
    groups=defaultdict(Counter)
    design=Counter()
    rem=0
    for s in Path(f'atlas{t}.tsv').read_text().splitlines():
        idx,j,w,*z=map(int,s.split());V=range(t)
        R,E=edge_sets(z)
        for size in (2,3,4):
            candidates=[]
            for L in combinations(V,size):
                if any(a not in L and b not in L for a,b in E):continue
                k=sum((a,b)in R for a in L for b in L)
                mat=int(size==4 and any((a,b)in R and (c,d)in R for a,b,c,d in permutations(L)))
                candidates.append((-mat,-k,L))
            if candidates:break
        if not candidates:
            rem+=1;continue
        options=[]
        M,N,_=min(candidates)
        for mat,k,L in candidates:
            if mat!=M or k!=N:continue
            for S in permutations(L):
                if mat and ((S[0],S[1])not in R or(S[2],S[3])not in R):continue
                rel=tuple((i,j)for i,a in enumerate(S)for j,b in enumerate(S)if(a,b)in R)
                term=[]
                for v in V:
                    if v in S:continue
                    lo=sum(1<<i for i,x in enumerate(S)if (x,v) in E)
                    hi=sum(1<<i for i,x in enumerate(S)if (v,x) in E)
                    term.append((lo,hi))
                options.append((rel,tuple(sorted(term))))
        rel,term=min(options)
        design[(size,-M,-N)]+=1;groups[(size,-M,rel)][term]+=w
    totals={sz:sum(len(g) for (s,m,r),g in groups.items()if s==sz)for sz in (2,3,4)}
    print(t,'assignment',design,'unhandled',rem,'grouped terms',totals,flush=True)
    print('size 4', sorted((m,r,len(g))for (s,m,r),g in groups.items()if s==4),flush=True)
    if t==7:
        assert rem==0 and sum(sum(g.values())for g in groups.values())==6129859
    return groups
if __name__=='__main__':
    for t in sys.argv[1:]:classify(int(t))
