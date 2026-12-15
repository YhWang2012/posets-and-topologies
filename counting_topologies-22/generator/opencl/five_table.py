"""Evaluation of K3, K4 and K5 at an 11-point core via two-vertex covers and pentagons."""
from ocl import *
import json,hashlib
from itertools import permutations
from collections import Counter,defaultdict
assert __debug__ and sys.byteorder=='little'
total11=48659250
def classify(t):
    data=defaultdict(Counter);cycles=Counter()
    for s in Path(f'atlas{t}.tsv').read_text().splitlines():
        i,j,w,*z=map(int,s.split())
        V=range(t)
        R={(a,b) for b in V for a in V if z[b]>>a&1}
        E={(a,b) for a,b in R if all((a,c)not in R or(c,b)not in R for c in V)}
        options=[]
        for L in permutations(V,2):
            if any(a not in L and b not in L for a,b in E):continue
            if (L[1],L[0])in R:continue
            terms=[]
            for k in V:
                if k not in L:
                    lo=sum(1<<h for h,s in enumerate(L)if(s,k)in E)
                    hi=sum(1<<h for h,s in enumerate(L)if(k,s)in E)
                    terms.append((lo,hi))
            options.append((-int(L in R),tuple(sorted(terms))))
        if options:
            flag,term=min(options);data[-flag][term]+=w
        else:
            assert t==5 and len(E)==5
            types=[{(0,1),(1,2),(2,4),(0,3),(3,4)},{(0,1),(1,2),(0,3),(4,2),(4,3)}]
            choices=[i for i,G in enumerate(types)if any({(p[a],p[b])for a,b in G}==E for p in permutations(V))]
            assert len(choices)==1
            cycles[choices[0]]+=w
    assert sum(sum(v.values()) for v in data.values())+sum(cycles.values())=={3:19,4:219,5:4231}[t]
    return data,cycles
core=r"""
#define SZ 128
__kernel void hom(__global const uint *atlas,__global uint *output,uint m){
    uint lane=get_local_id(0),index=get_group_id(0),full=(1U<<m)-1;
    __global const uint *pred=atlas+(m+3)*index+3;
    __local uint ways[2048],ids[2048],n;
    __local uchar valid[2048];
    if(lane==0){ways[0]=1;ids[0]=0;valid[0]=1;n=1;}
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint i=0;i<m;i++){
        uint bit=1U<<i,d=pred[i];
        for(uint a=lane;a<bit;a+=SZ){
            uint v=a+bit;
            ways[v]=ways[a]+ways[a&~d];
            valid[v]=valid[a]&&!(d&~a);
            if(valid[v])ids[atomic_inc(&n)]=v;
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    uint N=n;
    ulong k3=0,k4=0,k5=0;
    for(uint j=lane;j<N*N;j+=SZ){
        uint x=ids[j/N],y=ids[j%N];
        BODY
        if(!(x&~y)){
            uint r=0,s=0;
            for(uint h=0;h<N;h++){
                uint z=ids[h];
                if(!(z&~y)){
                    if(!(x&~z))r+=ways[z^x];
                    s+=ways[full^(x|z)];
                }
            }
            k5+=(ulong)ways[y^x]*(W0*r+W1*s);
        }
    }
    __local ulong a[SZ],b[SZ],c[SZ];
    a[lane]=k3;b[lane]=k4;c[lane]=k5;
    for(uint d=SZ/2;d;d/=2){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<d){a[lane]+=a[lane+d];b[lane]+=b[lane+d];c[lane]+=c[lane+d];}
    }
    if(!lane){
        __global uint *row=output+7*index;
        row[0]=N;row[1]=a[0];row[2]=a[0]>>32;row[3]=b[0];row[4]=b[0]>>32;
        row[5]=c[0];row[6]=c[0]>>32;
    }
}
"""
def kernel():
    spec={t:classify(t)for t in (3,4,5)}
    lines=[]
    for f in (0,1):
        lines.append('if(!(x&~y)){'if f else '{')
        used=set(v for t in spec for term in spec[t][0][f]for v in term)
        for lo,hi in sorted(used):
            l=['0U','x','y','(x|y)'][lo];h=['full','x','y','(x&y)'][hi]
            lines.append(f'uint s{lo}{hi}=ways[{h}&~{l}];')
        for t in spec:
            for term,w in spec[t][0][f].items():
                lines.append(f'k{t}+={w}UL*'+'*'.join(f's{l}{h}'for l,h in term)+';')
        lines.append('}')
    cyc=spec[5][1]
    print('pentagons',dict(cyc),flush=True)
    return core.replace('BODY','\n'.join(lines)).replace('W0',str(cyc[0])+'UL').replace('W1',str(cyc[1])+'UL')
def release(g):
    for h in g.bufs:ok(fun('ReleaseMemObject',I,P)(h))
    g.bufs=[]
def table(m,g,k):
    limit=total11 if m==11 else 0
    refs=json.loads(Path('calc/moments.json').read_text())
    assert refs[5][m]<1<<64
    controls=0
    if m<11:
        data=array('I',map(int,Path(f'atlas{m}.tsv').read_text().split()))
        limit=len(data)//(m+3)
        known={}
        for t in [3,4,5]:
            vals={}
            for line in Path(f'mixed{m}{t}.out').read_text().splitlines():
                a,u,i,w,x=map(int,line.split());assert a==m and u==t and data[i*(m+3)+2]==w
                vals[i]=x
            known[t]=vals
    else:inp=Path('expanded11.bin').open('rb')
    batch=262144
    out=Path(f'K{m}345.bin');part=out.with_suffix('.part')
    n=0;elapsed=0
    if m==11 and part.exists():
        n=part.stat().st_size//28
        assert part.stat().st_size==n*28 and n<=limit and (n==limit or n%batch==0)
        inp.seek(n*56)
    start=time.perf_counter()
    with part.open('ab'if n else 'wb')as dest:
        while n<limit:
            count=min(batch,limit-n)
            if m==11:
                data=array('I');data.fromfile(inp,count*14)
                assert data[0]==n and data[-14]==n+count-1
            buf=array('I',[0])*(count*7)
            a=g.buffer(data,True);b=g.buffer(buf)
            g.run(k,count,128,a,b,m);elapsed+=g.timings()
            g.read(b,buf);release(g)
            if not n:
                for t in (3,4,5):assert buf[2*t-5]+(buf[2*t-4]<<32)==refs[t][m],(t,buf[:7],refs[t][m])
            if m<11:
                for t in (3,4,5):
                    for i in range(count):
                        j=i*7+2*t-5
                        assert buf[j]+(buf[j+1]<<32)==known[t][n+i],(n+i,t,buf[j]+(buf[j+1]<<32),known[t][n+i])
                        controls+=1
            buf.tofile(dest);dest.flush();n+=count
            if n==count or n%(batch*4)==0 or n==limit:print('m',m,n,limit,'kernel',round(elapsed,4),'wall',round(time.perf_counter()-start,3),flush=True)
    assert part.stat().st_size==limit*28
    os.replace(part,out)
    print('DONE',m,'direct checks',controls,flush=True)
if __name__=='__main__':
    code=kernel()
    Path('five-table.cl').write_text(code)
    g=GPU('NVIDIA');g.program(code);k=g.kernel('hom')
    for m in map(int,sys.argv[1:]):table(m,g,k)
    g.close()
