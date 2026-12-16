from pathlib import Path
from star_rows import P,G,W
from math import comb,factorial
from array import array
from fractions import Fraction
import os,sys,time,subprocess,struct
assert __debug__
root=Path('cut19')
def ref(R,j):return R[4*j+1]+(R[4*j+2]<<32)+(R[4*j+3]<<64)
def atlas():
    A=array('I')
    with open('atlas10.bin','rb')as f:A.fromfile(f,2567284*13)
    return A
def query(n,d,i,raw,ids,mode,run):
    t=n-10-i;s=9-d+i
    name=root/f'X_{n}_{d}_{i}.txt'
    if not name.exists():
        assert run
        tmp=name.with_suffix('.tmp')
        start=time.perf_counter()
        with open(tmp,'w')as f:
            subprocess.run([mode,'10',str(n),str(d),str(i),str(P[t])],text=True,input=raw,stdout=f,check=True)
        tmp.replace(name)
        print('layer',n,d,i,len(ids),s,t,'seconds',round(time.perf_counter()-start,3),flush=True)
    with open(name)as f:
        *hdr,scale,p,x=map(int,f.readline().split())
        assert hdr==[10,n,d,i,s,t]and scale==(27720 if s==11 else 1)
        assert p==P[s]*scale and x==W(s,0,t,0,0,0,0)*scale
        fac=factorial(i);den=scale*factorial(s)
        ans=[]
        for j in ids:
            a,z=map(int,f.readline().split());assert j==a
            val,b=divmod(z*fac,den);assert val>0 and not b,(j,val,b)
            ans.append(val)
        assert not f.read()
    return ans
