"""From all W tables and small downset moments to labelled posets and topologies.
Usage: python3 sum_wheel.py [table_of_order_19.tsv]
Uses the Python standard library, data/moments.json, and data/wheels/low.tsv.
The 22-point calculation also reads data/wheels/W22.tsv unless a path is supplied.
Use --control to check orders 1 through 21 without reading the 22-point table.
Neither proposed answers nor smaller poset counts are used as input.
"""
from collections import Counter
from itertools import combinations_with_replacement
from math import factorial as fac, comb as C, prod
from pathlib import Path
import json,sys
assert __debug__
def divide(x,y):
    q,r=divmod(x,y)
    if r or q<0:raise ArithmeticError((x,y))
    return q
def orbit(b):
    a,z=b[0],b[1:]
    return {(a,)+t[j:]+t[:j] for t in (z,z[::-1])for j in range(6)}
def triple(b):
    c=b.count(0)
    a=[i for i in b if i]
    if c>=2:return 15 if c==3 else 10
    def dist(x,y):return min(abs(x-y),6-abs(x-y))
    if c:return [15,35,0,15][dist(*a)]
    if len(set(a))==1:return 30
    if len(set(a))==2:return [0,-40,80,30][dist(*set(a))]
    e=sum(dist(a[i],a[i-1])==1 for i in range(3))
    return [-315,35,135][e]
patterns=[(triple(b),tuple(Counter(b).items()))for b in combinations_with_replacement(range(7),3)]
def h(z):
    v=0
    for w,parts in patterns:
        r=w
        for i,k in parts:
            r*=C(z[i],k)
            if not r:break
        v+=r
    return v
def antichains(n,W,P):
    a2=a3=a4=base=coverage=0
    # Separate the case of a marked element comparable to every other element.
    j=n*sum(C(n-1,d)*P[d]*P[n-1-d]*(n-1-d)*C(d,3) for d in range(n))
    for k,x in W.items():
        o=orbit(k)
        assert k==min(o) and min(k)>=0 and len(k)==7 and 0<x<=P[n-2]
        coverage+=len(o)
        mult=divide(fac(n),prod(map(fac,k)))
        y=mult*x
        a2+=len(o)*y
        a3+=k[0]*len(o)*y
        base+=h(k)*len(o)*y
        for z in o:
            c,a,b,u,d,e,v=z
            # Double the dual-averaged weight so that no fraction is needed.
            a4+=y*(a*(a-1)+d*(d-1)-(a+d)*c-4*a*d+c*(c-1))
            j+=divide(y*(d+e)*C(a+b,3),c+u+v+1)
    assert coverage==C(n+4,6)
    return [divide(a2,2),divide(a3,6),divide(a4,24),divide(base+180*(j-C(n,5)*P[n]),120)]
def totals(top=None):
    G=json.loads(Path('data/moments.json').read_text())
    W=[{}for _ in range(20)]
    for f in [Path('data/wheels/low.tsv')]+([Path(top)]if top else[]):
        for line in f.read_text().splitlines():
            if line.startswith('G '):continue
            *k,x=map(int,line.replace('W ','').split())
            d=W[sum(k)];k=tuple(k)
            assert k not in d
            d[k]=x
    if top:assert len(W[19])==15497
    P=[1]
    S=[1]
    out=[]
    for N in range(1,23 if top else 22):
        n=N-1
        L=[0]+[None]*N
        if N>=6:
            L[1]=N*P[n]
            L[2]=C(N,2)*P[n]
            for k,x in enumerate(antichains(n,W[N-3],P),3):L[k]=divide(N*x,k)
        for k in range(max(1,N-15),N+1):
            r=sum((-1)**j*C(N-k,j)*G[N-k-j][k+j] for j in range(N-k+1))
            if L[k] is not None:assert L[k]==r*C(N,k),(N,k,L[k],r*C(N,k))
            L[k]=r*C(N,k)
        assert all(v>0 and v%C(N,i)==0 for i,v in enumerate(L) if i)
        P.append(sum(L))
        if N<=15:assert P[N]==G[N][0]
        if N<=18 or (top and N==19):assert W[N][(N,0,0,0,0,0,0)]==P[N]
        # Place the new element into a fresh class or one of the old classes.
        S=[0]+[S[i-1]+i*S[i]for i in range(1,N)]+[1]
        T=sum(x*y for x,y in zip(S,P))
        out.append((N,P[-1],T,L))
    return out
if __name__=='__main__':
    src=sys.argv[1]if len(sys.argv)>1 else 'data/wheels/W22.tsv'
    for n,p,t,counts in totals(None if src=='--control' else src):
        print(n,p,t,*counts[1:])
