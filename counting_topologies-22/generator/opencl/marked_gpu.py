"""GPU-only weighted counts of marked vertices for the independent two-sided extensions."""
from ocl import *
import json,math
from itertools import combinations_with_replacement
from math import comb
from functools import reduce
from operator import mul
assert __debug__
primes=(1000000007,1000000009,998244353,1004535809,469762049)
M=reduce(mul,primes)
P=json.loads(Path('calc/inputs.json').read_text())[0]
assert M>9*P[20]
crt=[M//p*pow(M//p,-1,p) for p in primes]
src=r"""
inline uint read128(__global const uint* x,uint p){
    ulong v=0;
    for(int i=3;i>=0;i--) v=((v<<32)|x[i])%p;
    return v;
}
inline void add_mod(volatile __local uint *ptr,uint v,uint p){
    uint old=atomic_add(ptr,0U);
    while(1){
        uint sum=old+v;
        uint prev=atomic_cmpxchg(ptr,old,sum>=p?sum-p:sum);
        if(old==prev)return;
        old=prev;
    }
}
__kernel void marked(__global const uint* mod, __global const uint* atlas,
    __global const uint* K, __global const uint* du, __global uint* partial,
    uint m, uint n, uint blocks){
    __local uint bins[100];
    const uint id=get_group_id(0),lane=get_local_id(0),b=id%blocks;
    const uint task=id/blocks, p=mod[task%5],pair=task/5;
    const uint q=b*get_local_size(0)+lane;
    if(lane<m*m)bins[lane]=0;
    barrier(CLK_LOCAL_MEM_FENCE);
    if(q<n){
        __global const uint* row=atlas+q*(m+1);
        uint a=read128(K+4*(du[pair*2]*n+q),p);
        uint u=read128(K+4*(du[pair*2+1]*n+q),p);
        uint weight=((ulong)row[0]*a%p)*u%p;
        for(uint i=0;i<m;i++){
            uint l=popcount(row[i+1]);
            uint r=0;
            for(uint j=0;j<m;j++)r+=(row[j+1]>>i)&1;
            add_mod(&bins[l*m+r],weight,p);
        }
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    if(lane<m*m)partial[id*m*m+lane]=bins[lane];
}
__kernel void totals(__global const uint* mod,__global const uint* partial,
    __global uint* total,uint m,uint blocks){
    uint t=get_group_id(0),i=get_local_id(0);
    if(i>=m*m)return;
    ulong s=0;
    for(uint j=0;j<blocks;j++)s+=partial[(t*blocks+j)*m*m+i];
    total[t*m*m+i]=s%mod[t%5];
}
"""
def task(m):
    start=time.perf_counter()
    atlas,weights,dual=array('I'),[],[]
    for s in Path(f'atlas{m}.tsv').read_text().splitlines():
        i,j,w,*z=map(int,s.split())
        assert i==len(weights) and len(z)==m and 0<w<=math.factorial(m)
        assert all(0<=v<1<<b for b,v in enumerate(z))
        weights.append(w);dual.append(j)
        atlas.extend([w]+z)
    n=len(weights)
    assert sum(weights)==P[m] and all(dual[j]==i and weights[i]==weights[j] for i,j in enumerate(dual))
    H={};packed=array('I')
    for t in range(3,(11,10,8,7)[m-6]+1):
        a=[0]*n
        for line in Path(f'mixed{m}{t}.out').read_text().splitlines():
            k,l,i,w,v=map(int,line.split())
            assert k==m and l==t and weights[i]==w and 0<v<1<<128 and not a[i]
            a[i]=v
        assert all(a) and all(a[j]==a[i] for i,j in enumerate(dual))
        H[t]=a
        for v in a:packed.extend((v&0xffffffff,v>>32&0xffffffff,v>>64&0xffffffff,v>>96))
    pairs=[(d,u) for d,u in combinations_with_replacement(sorted(H),2) if m+d+u<=20]
    du=array('I',(t-3 for pair in pairs for t in pair))
    nmod=len(primes);ntask=len(pairs)*nmod;blocks=(n+127)//128
    out=array('I',[0])*(ntask*m*m);tmp=array('I',[0])*(len(out)*blocks)
    g=GPU('NVIDIA');g.program(src)
    pm=g.buffer(array('I',primes),True)
    a,k,idx=(g.buffer(x,True) for x in (atlas,packed,du))
    y=g.buffer(tmp);z=g.buffer(out)
    g.run(g.kernel('marked'),blocks*ntask,128,pm,a,k,idx,y,m,n,blocks)
    g.run(g.kernel('totals'),ntask,128,pm,y,z,m,blocks)
    seconds=g.timings()
    g.read(z,out);g.close()
    rows=[]
    for t,(d,u) in enumerate(pairs):
        total=0;results={}
        for l in range(m):
            for r in range(m):
                base=t*nmod*m*m+l*m+r
                residues=[out[base+i*m*m] for i in range(nmod)]
                v=sum(a*b for a,b in zip(crt,residues))%M
                if l+r>=m:
                    assert v==0
                    continue
                assert 0<v<=m*P[m+d+u]
                den=comb(m,r)*comb(m-r,l)*(m-l-r)
                assert v%den==0
                results[l,r]=v
                total+=v
                if l<=r:rows.append((m,l,r,d,u,den,v//den,*residues))
        assert all(results[l,r]==results[r,l] for l,r in results)
        assert total==m*sum(w*x*y for w,x,y in zip(weights,H[d],H[u]))
    report=dict(g.log,m=m,classes=n,pairs=len(pairs),rows=len(rows),workgroups=ntask*(blocks+1),
                marked_products=n*m*ntask,seconds_kernels=seconds,seconds_all=time.perf_counter()-start)
    print(json.dumps(report),flush=True)
    return rows,report
if __name__=='__main__':
    logs=[];rows=[]
    for m in range(6,10):
        r,info=task(m)
        rows.extend(r);logs.append(info)
    Path('marks.in').write_text(' '.join(map(str,primes))+'\n'+''.join(' '.join(map(str,row))+'\n' for row in rows))
    Path('GPU-Marked.json').write_text(json.dumps(logs,indent=2))
