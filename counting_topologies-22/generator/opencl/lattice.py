"""Count K_Q(5) and K_Q(6) directly on the GPU via three-point covers of Hasse diagrams."""
from ocl import *
from itertools import permutations
from collections import Counter,defaultdict
from math import comb
import json,struct
assert __debug__ and sys.byteorder=='little'
def formula(t,cover=3):
    # Every omitted vertex is constrained only by the chosen cover.
    groups=defaultdict(Counter)
    for row in Path(f'atlas{t}.tsv').read_text().splitlines():
        i,dual,w,*z=map(int,row.split())
        V=range(t)
        R={(x,y) for y in V for x in V if z[y]>>x&1}
        E={(x,y) for x,y in R if all(not ((x,b) in R and (b,y) in R) for b in V)}
        options=[]
        for S in permutations(V,cover):
            if any(x not in S and y not in S for x,y in E):continue
            rel=tuple((a,b)for a in range(cover)for b in range(cover) if (S[a],S[b]) in R)
            terms=[]
            for v in V:
                if v in S:continue
                lo=sum(1<<i for i,s in enumerate(S) if (s,v) in E)
                hi=sum(1<<i for i,s in enumerate(S) if (v,s) in E)
                terms.append((lo,hi))
            options.append((-len(rel),rel,tuple(sorted(terms))))
        _,rel,terms=min(options)
        groups[rel][terms]+=w
    assert sum(sum(a.values()) for a in groups.values())=={3:19,4:219,5:4231,6:130023}[t]
    return groups
def build(small=False):
    spec={5:formula(3,2),6:formula(4,2)} if small else {t:formula(t) for t in (5,6)}
    vs='xyz'
    body=[]
    for rel in sorted(set(spec[5])|set(spec[6])):
        cond=' && '.join(f'!({vs[i]} & ~{vs[j]})' for i,j in rel)or '1'
        body.append(f'if ({cond}) {{')
        used=set(a for t in spec for term in spec[t][rel] for a in term)
        for lo,hi in sorted(used):
            L='|'.join(vs[i]for i in range(3) if lo>>i&1) or '0U'
            H='&'.join(vs[i]for i in range(3) if hi>>i&1) or 'full'
            body.append(f'  uint f{lo}{hi}=ways[({H}) & ~({L})];')
        for t in spec:
            for term,w in spec[t][rel].items():
                val='*'.join(f'f{l}{h}'for l,h in term)
                body.append(f'  a{t}+=(ulong)({val})*{w}U;')
        body.append('}')
    code=kernel.replace('FORMULA','\n'.join(body))
    if small:
        code=code.replace('NNN=N*NN','NNN=NN').replace('x=ideals[j/NN], y=ideals[(j/N)%N], z=ideals[j%N]','x=ideals[j/N], y=ideals[j%N]')
    Path('lattice-small.cl' if small else 'lattice.cl').write_text(code)
    return code
kernel=r"""
#define SIZE 128
__kernel void extensions(__global const uint *atlas, __global const uint *tasks,
    __global uint *out, uint m, uint first){
    const uint item=first+get_group_id(0), lane=get_local_id(0);
    const uint index=tasks[item];
    __global const uint *pred=atlas+index*(m+3)+3;
    uint full=(1U<<m)-1;
    __local uint ways[1024],ideals[1024],n;
    __local uchar valid[1024];
    if(lane==0){ways[0]=1;valid[0]=1;n=1;ideals[0]=0;}
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint i=0;i<m;i++){
        uint top=1U<<i, below=pred[i];
        for(uint a=lane;a<top;a+=SIZE){
            uint s=a+top;
            ways[s]=ways[a]+ways[a&~below];
            uint yes=valid[a] && !(below & ~a);
            valid[s]=yes;
            if(yes)ideals[atomic_inc(&n)]=s;
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    const uint N=n, NN=N*N, NNN=N*NN;
    ulong sum5=0,sum6=0;uint high=0;
    for(uint j=lane;j<NNN;j+=SIZE){
        uint x=ideals[j/NN], y=ideals[(j/N)%N], z=ideals[j%N];
        ulong a5=0,a6=0;
        FORMULA
        sum5+=a5;
        ulong previous=sum6;
        sum6+=a6;high+=sum6<previous;
    }
    __local ulong red5[SIZE],red6[SIZE];
    __local uint carry[SIZE];
    red5[lane]=sum5;red6[lane]=sum6;carry[lane]=high;
    for(uint s=SIZE/2;s;s/=2){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<s){
            red5[lane]+=red5[lane+s];
            ulong old=red6[lane];red6[lane]+=red6[lane+s];
            carry[lane]+=carry[lane+s]+(red6[lane]<old);
        }
    }
    if(!lane){
        __global uint *r=out+6*item;
        r[0]=N;r[1]=red5[0];r[2]=red5[0]>>32;r[3]=red6[0];r[4]=red6[0]>>32;r[5]=carry[0];
    }
}
"""
def run(m,take=0):
    begin=time.perf_counter()
    if m==10:
        atlas=array('I')
        with open("atlas10.bin","rb")as h:atlas.fromfile(h,2567284*13)
    else:
        atlas=array('I',map(int,Path(f'atlas{m}.tsv').read_text().split()))
    step=m+3;total=len(atlas)//step
    tasks=array('I',(i for i in range(total) if i<=atlas[i*step+1]))
    if take:tasks=tasks[:take]
    n=len(tasks)
    print('classes',total,'GPU representatives',n,flush=True)
    g=GPU('NVIDIA')
    code=build();g.program(code)
    out=array('I',[0])*(6*n)
    table=g.buffer(atlas,True);job=g.buffer(tasks,True);results=g.buffer(out)
    k=g.kernel("extensions")
    dt=0
    for j in range(0,n,32768):
        b=min(32768,n-j)
        g.run(k,b,128,table,job,results,m,j)
        dt+=g.timings()
        print('batch',j+b,n,'kernel seconds',round(dt,6),flush=True)
    g.read(results,out);g.close()
    values=[None]*total
    work=0
    for j,i in enumerate(tasks):
        u,a,b,c,d,e=out[6*j:6*j+6];x=a+(b<<32);y=c+(d<<32)+(e<<64)
        assert 0<x<=4231*u**5 and 0<y<=130023*u**6
        work+=u**3
        values[i]=values[atlas[i*step+1]]=(u,x,y)
    tests=0
    for t in (5,6):
        p=Path(f'mixed{m}{t}.out')
        if not p.exists():continue
        for line in p.read_text().splitlines():
            r,s,i,w,v=map(int,line.split())
            if values[i] is None:continue
            assert r==m and s==t and w==atlas[i*step+2] and v==values[i][t-4],(i,t,values[i],v)
            tests+=1
    if not take:
        assert all(values)
        if m==10:
            from os import replace
            with open('K10.bin.tmp','wb') as f:
                for u,x,y in values:f.write(struct.pack('<IQQI',u,x,y&((1<<64)-1),y>>64))
            replace('K10.bin.tmp','K10.bin')
    data=dict(g.log,m=m,tasks=n,all_classes=total,tests=tests,triples=work,seconds_kernel=dt,seconds_total=time.perf_counter()-begin,antichain=values[0])
    print(json.dumps(data),flush=True)
    Path(f'GPU-K{m}'+('-sample' if take else '')+'.json').write_text(json.dumps(data,indent=2))
if __name__=='__main__':run(*map(int,sys.argv[1:]))
