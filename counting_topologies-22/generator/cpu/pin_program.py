"""Compile order-preserving map counts on small comparability graphs into products and subset sums."""
from collections import Counter,defaultdict
from pathlib import Path
from cut_run import strength
from star_rows import atlas
from itertools import combinations
from random import Random
import sys
assert __debug__
# Negative matrix references use the transpose. The vertex labels can be renamed.
defs=[(0,0,0,0),(1,0,0,0),(0,0,0,0)]
lookup={}
weight=[0,0,0];sym={0,2}
def trans(h):
    return h if abs(h)in sym else -h
def emit(op,a=0,b=0,c=0):
    if op==12:a,b=sorted([a,b])
    if op==2:
        if a==2:return b
        if b==2:return a
        a,b=sorted((a,b))
    if op==10:
        if not a:return b
        if not b:return a
        a,b=sorted((a,b))
    if op==8:
        a,b=sorted((a,b))
        u,v=sorted([trans(a),trans(b)])
        if (u,v)<(a,b):return trans(emit(op,u,v))
    row=(op,a,b,c)
    if row in lookup:return lookup[row]
    h=len(defs);lookup[row]=h;defs.append(row)
    k=sum(weight[abs(i)] for i in [a,b,c])
    if op in (3,6,7,9,11):k+=1
    if op==12:k+=1
    weight.append(k)
    if op not in (4,5,6,7,8,11) or op==8 and (a,b)==(u,v):sym.add(h)
    return h
def contract(x,f,y,allow=False):
    # Sum over z of M_x(u,z) f(z) M_y(z,v).
    if x==-y and abs(x)==1:
        return emit(4 if x==1 else 5,emit(3,f,-x))
    if x==y and abs(x)==1 and f==2:
        h=emit(6)
        return h if x>0 else -h
    if abs(y)==1:return emit(7,x,f,y)
    if abs(x)==1:return trans(emit(7,trans(y),f,x*-1))
    if not allow:raise ValueError('dense')
    return emit(11,x,f,y)
def cover(z):
    G={i:{}for i in range(len(z))}
    for j,v in enumerate(z):
        for i in range(len(z)):
            if v>>i&1 and not any(v>>b&1 and z[b]>>i&1 for b in G):
                G[i][j]=1;G[j][i]=-1
    return G
def solve(z,seed,allow,r):
    rnd=Random(seed)
    G=cover(z);F={j:2 for j in G};prod=0
    for j,v in G[r].items():
        F[j]=emit(13,v)
        del G[j][r]
    del G[r]
    while G:
        best=min(len(a) for a in G.values())
        if best>=2 and (seed%3!=2 or best>2):
            eq=[(x,y)for x,y in combinations(G,2)if G[x]==G[y] and len(set(G[x].values()))==1 and abs(next(iter(G[x].values())))==1]
            if eq:
                x,y=rnd.choice(eq)
                F[x]=emit(12,F[x],F[y],next(iter(G[x].values())))
                for i in list(G[y]):del G[i][y]
                del G[y]
                continue
        if best>2:raise ValueError('width')
        cand=[j for j in G if len(G[j])==best]
        if best==0:
            i=cand[0]
            prod=emit(10,prod,emit(9,F[i]))
        elif best==1:
            def cost(i):
                j=next(iter(G[i]))
                return (int((3,F[i],G[i][j],0)not in lookup) if not seed else 0,rnd.random())
            i=min(cand,key=cost)
            j,e=next(iter(G[i].items()))
            F[j]=emit(2,F[j],emit(3,F[i],e))
            del G[j][i]
        else:
            def cost(i):
                j,k=G[i];x,y=G[i].values()
                dense=min(abs(x),abs(y))>1
                easy=x==y or (abs(x)==abs(y)==1 and F[i]==2)
                if seed%5==0:u=int(not easy)
                elif seed%5==1:u=int(abs(x)==abs(y)==1)
                elif seed%5==2:u=int(not(k in G[j]))
                elif seed%5==3:u=weight[abs(x)]+weight[abs(y)]
                else:u=0
                return dense,u,rnd.random()
            i=min(cand,key=cost)
            j,k=G[i]
            x=contract(trans(G[i][j]),F[i],G[i][k],allow)
            if k in G[j]:x=emit(8,G[j][k],x)
            del G[j][i],G[k][i]
            G[j][k]=x;G[k][j]=trans(x)
        del G[i]
    assert weight[prod]==len(z)-1
    return prod
def collect(j,seen):
    if abs(j)in seen or abs(j)<3:return
    seen.add(abs(j))
    op,*rest=defs[abs(j)]
    for k in rest:collect(k,seen)
from functools import lru_cache
@lru_cache(None)
def live(k):
    op,*z=defs[k]
    return op==13 or any(live(abs(t)) for t in z if t)
def build(m,stage,attempts,src):
    selected=[]
    for j,z in src:
        G=cover(z)
        # Start with simpler diagrams; use previous results as available subexpressions.
        selected.append((sum(map(len,G.values())),j,z))
    best=[];used=set();fail=Counter();skip=[]
    pay=[0,0,1,3,40,40,40,400,55,1,0,3000,8,1]
    for e,j,z in sorted(selected):
        alt=[];errors=set()
        for seed in range(attempts):
            try:h=solve(z,seed//10,stage>=2,seed%10)
            except ValueError as err:
                errors.add(str(err));continue
            t=set();collect(h,t)
            if stage==0 and any(defs[k][0]in (4,5,6,7,8,11)for k in t):
                errors.add('matrix');continue
            def expense(k):
                op,a,b,c=defs[k]
                return (75 if op==3 and abs(b)>1 else pay[op])*(40 if live(k) else 1)
            cost=sum(expense(k)for k in t-used)
            alt.append((cost,len(t-used),sum(expense(k)for k in t),h))
        if not alt:
            skip.append(j);fail['/'.join(sorted(errors))]+=1;continue
        h=min(alt)[-1];collect(h,used)
        best.append((j,h))
    print('orders',m,'stage',stage,'values',len(best),'skips',len(skip),fail,'operations',len(used),flush=True)
    final=[0,1,2]+sorted(used,key=lambda k:(live(k),k))
    table={j:i for i,j in enumerate(final)}
    def rename(k):return table[abs(k)]*(-1 if k<0 else 1)
    L=[f'{len(final)} {len(best)} {m}']
    profile=Counter()
    for k in final:
        op,a,b,c=defs[k]
        profile[op if op!=3 or abs(b)==1 else 14]+=1
        L.append(' '.join(map(str,[op,rename(a),rename(b),rename(c),weight[k]])))
    print('ops',sorted(profile.items()),flush=True)
    L.extend(f'{i} {rename(h)}'for i,h in sorted(best))
    path=Path(f'cut19/pin{m}_{stage}.in')
    path.write_text('\n'.join(L)+'\n')
    path.with_suffix('.skip').write_text(''.join(f'{j}\n'for j in sorted(skip)))
def data(m):
    if m==10:
        for d in range(4):
            for s in Path(f'cut19/max{d}.txt').read_text().splitlines():
                j,*z=map(int,s.split());yield j,z
        return
    A=atlas(m)
    for i,h,w,*z in A:
        D=strength(z)
        if i<=h and max(max(x)for x in D)<=(2 if m==8 else 3) and all(a*b<=(0 if m==8 else 1) for a,b in D):
            yield i,z

if __name__=='__main__':
    K={int(s.split()[0]) for s in Path('cut19/twin10_1_9.out').read_text().splitlines()[1:]}
    build(10,1,400,[(j,z)for j,z in data(10)if j not in K])
