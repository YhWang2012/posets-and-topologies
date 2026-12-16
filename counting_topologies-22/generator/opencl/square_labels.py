"""Choose the orientation for each pair of different layers of a square table."""
from forest import edge_sets,star,Counter,defaultdict,permutations,Path
from eight_code import chunks
from functools import lru_cache
import time,json,sys,math,hashlib,os
assert __debug__
def points(a):
    while a:
        yield (a&-a).bit_length()-1
        a&=a-1
@lru_cache(None)
def permute(s,relation):
    trials=[]
    for perm in permutations(range(s)):
        if relation and not relation>>(s*perm[0]+perm[1])&1:continue
        rel=tuple((i,j)for i,a in enumerate(perm)for j,b in enumerate(perm)if relation>>(a*s+b)&1)
        pref=tuple(-sum(i<k and j<k for i,j in rel) for k in range(3,s))
        trials.append((pref,rel,perm))
    pref,rel,_=min(trials)
    return pref,rel,[p for a,b,p in trials if (a,b)==(pref,rel)]
def encode(V,pred,rel,E,adj,mask,s,p,r):
    L=tuple(points(mask))
    k=sum(1<<(s*i+j)for i,x in enumerate(L)for j,y in enumerate(L)if pred[y]>>x&1)
    pref,H,orders=permute(s,k)
    assert len(H)==r
    F=star(V,[(x,y)for x,y in E if not mask&((1<<x)|(1<<y))])
    assert F is not None and sum(bool(S)for v,S in F)==p
    def masks(z,U):
        a,b=z
        return (sum(1<<j for j,v in enumerate(U)if a>>v&1),sum(1<<j for j,v in enumerate(U)if b>>v&1))
    def part(c,T,U):
        l,h=masks(rel[c],U)
        return -sum((c,v)in relpairs or (v,c)in relpairs for v in U),l,h,tuple(sorted(masks(adj[v],U+(c,))for v in T))
    relpairs={(i,j)for j in V for i in points(pred[j])} if p else ()
    best=None
    for order in orders:
        U=tuple(L[i]for i in order)
        single=[];comp=[]
        for c,T in F:
            if mask>>c&1:continue
            if not T:single.append(masks(adj[c],U));continue
            z=part(c,T,U)
            if len(T)==1:z=min(z,part(T[0],(c,),U))
            comp.append(z[1:])
        code=tuple(sorted(single)),tuple(sorted(comp))
        if best is None or code<best:best=code
    return pref,H,best
def label(m,z,rec):
    N,s,p,r,*options=rec
    V=tuple(range(m))
    R,E=edge_sets(z)
    def nb(U):
        a=[0]*m;b=[0]*m
        for i,j in U:a[j]|=1<<i;b[i]|=1<<j
        return list(zip(a,b))
    rel,adj=nb(R),nb(E)
    pref,H,code=min(encode(V,z,rel,E,adj,opt,s,p,r)for opt in options)
    a,b=code
    assert len(a)+sum(1+len(S)for l,h,S in b)==m-s
    return (s,H,bool(p)),code
def level(N,s,p,r):
    # Send structures with many ideals to the source side first. High-degree
    # kernels are then only applied to targets with small ideal lattices.
    e=s+int(p>0)
    penalty=max(0,e-3)*1.4+(.4 if p else 0)-.30*min(r,s-1)
    band=int(math.floor((penalty-3.5*math.log2(N/40))*.9))
    return min(7,max(-11,band))
def plan(m):
    t=time.perf_counter()
    atlas=Path(f'atlas{m}.tsv')
    tabs=Path(f'covers{m}.tsv')
    sha=hashlib.sha256(atlas.read_bytes()+tabs.read_bytes()+Path(__file__).read_bytes()).hexdigest()
    dest=Path(f'labels{m}.json')
    lev={};cases=Counter()
    with atlas.open()as fp,tabs.open()as f,dest.with_suffix('.part').open('w')as output:
        output.write(sha+'\n')
        for row,line in zip(fp,f):
            i,d,w,*z=map(int,row.split())
            j,N,s,p,r,*opts=map(int,line.split());assert j==i and len(z)==m
            if i==0:assert N==1<<m and not d and w==1;continue
            lvl=level(N,s,p,r)
            assert lev.setdefault(min(i,d),lvl)==lvl
            head,word=label(m,z,[N,s,p,r,*opts])
            cases[lvl]+=1
            output.write(json.dumps([i,d,w,N,lvl,head,word],separators=(',',':'))+'\n')
            if i%25000==0:print('record',i,'Of',m,round(time.perf_counter()-t,2),flush=True)
        assert not fp.readline()and not f.readline()
    assert sum(cases.values())==[318,2045,16999,183231][m-6]-1
    os.replace(dest.with_suffix('.part'),dest)
    print('PASS labels',m,'orbits',len(lev),'seconds',round(time.perf_counter()-t,3),'layers',sorted(cases.items()),flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:plan(int(arg))
