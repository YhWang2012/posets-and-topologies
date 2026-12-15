"""Directly enumerate all ways to add a three-vertex arm below a shared sink."""
from itertools import product,combinations
from collections import Counter
def posets(n):
    pairs=list(combinations(range(n),2))
    for ori in product((0,1,-1),repeat=len(pairs)):
        r=[0]*n
        for (a,b),z in zip(pairs,ori):
            if z==1:r[b]|=1<<a
            elif z==-1:r[a]|=1<<b
        if all(not (r[i]>>j&1)or not r[j]&~r[i]for i in range(n)for j in range(n)):
            yield r
def ideals(r):
    return [x for x in range(1<<len(r))if all(not (x>>i&1)or not z&~x for i,z in enumerate(r))]
def direct(q,a):
    # Last 3-a points are the source group. No arrow from the other group into it.
    D=ideals(q);c=Counter()
    for R in posets(3):
        if any(x&((1<<a)-1)for x in R[a:]):continue
        links=[(i,j)for i in range(3)for j in range(3)if R[j]>>i&1]
        options=[z for z in ideals(R)if not z&((1<<a)-1)]
        for x,y,z in product(D,repeat=3):
            vals=x,y,z
            if any(vals[i]&~vals[j]for i,j in links):continue
            for h in options:
                t=0
                if h&1:t|=x
                if h&2:t|=y
                if h&4:t|=z
                c[t]+=1
    return [sum(v for k,v in c.items()if k&~Y==0)for Y in D]
def closed(q):
    D=ideals(q);n=len(D)
    F={x:sum(i&~x==0 for i in D)for x in D}
    H={x:sum(x&~i==0 for i in D)for x in D}
    e=sum(F.values());height=sum((F[x]+H[x])**2 for x in D)
    answer=[[]for _ in range(4)]
    for Y in D:
        v=n+F[Y];E=e;A=B=C=0
        for X in D:
            h=H[X];l=F[X]+h;t=F[X&Y]
            z=l+t
            A+=z*z
            b=n*F[X]+h*z
            C+=(n+h)**2+2*v*F[X]+2*(F[X]+t)*l
            if not X&~Y:
                u=sum(X&~I==0 and I&~Y==0 for I in D)
                E+=l
                A+=(l+u)**2
                b+=(n+h)*l+h*u
                C+=(n+h)**2
            B+=(v+F[X]+t)**2+2*b
        for a,z in enumerate([v**3+6*v*E+3*A,B,C,n**3+6*n*e+3*height]):answer[a].append(z)
    return answer
