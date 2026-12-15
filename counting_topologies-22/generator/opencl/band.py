"""All splits of three extra vertices around an opposite block of six."""
from marked_gpu import *
from math import comb
import hashlib
assert __debug__ and sys.byteorder=='little'
bands=[(2,1,0),(1,1,1),(1,2,0),(0,3,0),(1,1,0),(2,0,1),(1,0,1)]
kern=r"""
#pragma OPENCL EXTENSION cl_khr_int64_base_atomics : enable
#define SZ 128
#define CATS 847
__kernel void profiles(__global const uint *atlas, __global const uint *tab, __global const uint *ps,
   __global ulong *tmp,__global uint *wt,uint start,uint m,uint cnt){
    uint pos=get_group_id(0),lane=get_local_id(0);
    __global const uint *core=atlas+(pos+start)*(m+3);
    __global const uint *pred=core+3;
    __local uint ids[1024],f[1024],e[1024],n;
    __local uchar valid[1024];
    __local ulong bins[CATS];
    if(lane==0){f[0]=1;valid[0]=1;ids[0]=0;n=1;}
    if(lane<5){
        uint p=ps[lane]; __global const uint *v=tab+6*(pos+start);
        ulong k=(((ulong)v[5]<<32)|v[4])%p;
        k=((k<<32)|v[3])%p;
        wt[lane*cnt+pos]=k*core[2]%p;
    }
    for(uint j=lane;j<CATS;j+=SZ)bins[j]=0;
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint i=0;i<m;i++){
        uint bit=1U<<i,below=pred[i];
        for(uint a=lane;a<bit;a+=SZ){
            uint s=a+bit;
            f[s]=f[a]+f[a&~below];
            valid[s]=valid[a]&&!(below&~a);
            if(valid[s])ids[atomic_inc(&n)]=s;
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    uint N=n,full=(1U<<m)-1;
    for(uint j=lane;j<N;j+=SZ){
        uint a=ids[j],g=0;
        for(uint k=0;k<N;k++){uint p=ids[k];if(!(p&~a))g+=f[p];}
        e[a]=g;
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint ix=lane;ix<N*N;ix+=SZ){
        uint a=ids[ix/N],v=ids[ix%N];
        if((a|v)!=full)continue;
        uint c=a&v,b=m-popcount(a),d=m-popcount(v);
        uint offset=(b*11+d)*7;
        uint da=f[a],dc=f[c],dv=f[v];
        uint ha=da*da+2*e[a],hc=dc*dc+2*e[c];
        ulong ax=0,axx=0,xy=0,c3=0,ax2=0,sq=0,sub=0;
        for(uint k=0;k<N;k++){
            uint h=ids[k];
            if(h&~a)continue;
            uint t=f[a^h],z=f[h&c];
            sub+=(f[h]+t)*z;
            sq+=z*z;
            if(h&~c)continue;
            uint g=f[h]+f[c^h];
            ax+=t;axx+=t*t;xy+=(da+t)*(dv+f[v^h]);
            c3+=g*g;ax2+=t*g;
        }
        atom_add(&bins[offset],dc*(ulong)ha+2*da*ax+axx+2*sub);
        atom_add(&bins[offset+1],xy);
        atom_add(&bins[offset+2],hc*(ulong)da+2*dc*ax+sq+2*ax2);
        atom_add(&bins[offset+3],(ulong)dc*dc*dc+6UL*dc*e[c]+3*c3);
        atom_add(&bins[offset+4],(ulong)dc*da+ax);
        atom_add(&bins[offset+5],(ulong)ha*dv);
        atom_add(&bins[offset+6],(ulong)da*dv);
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint j=lane;j<CATS;j+=SZ)tmp[j*cnt+pos]=bins[j];
}
__kernel void sumBins(__global const ulong *tmp,__global const uint *wt,
    __global const uint *ps,__global uint *sums,uint cnt){
    uint ix=get_group_id(0),mod=ix/CATS,j=ix%CATS,p=ps[mod],lane=get_local_id(0);
    __local ulong r[SZ];
    ulong v=0;
    for(uint q=lane;q<cnt;q+=SZ){
        ulong x=tmp[j*cnt+q];
        if(x)v+=(x%p)*wt[mod*cnt+q]%p;
    }
    r[lane]=v;
    for(uint d=SZ/2;d;d>>=1){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<d)r[lane]+=r[lane+d];
    }
    if(!lane)sums[ix]=(r[0]+sums[ix])%p;
}
"""
def key(c,*z):return min((c,*u[i:],*u[:i])for u in (z,z[::-1])for i in range(6))
def readW(name):
    out={}
    for s in Path(name).read_text().splitlines():
        if s.startswith('G '):continue
        if s.startswith('W '):s=s[2:]
        *k,x=map(int,s.split());out[tuple(k)]=x
    return out
def load_data(m):
    if m==10:
        db=array('I');ext=array('I')
        with open('atlas10.bin','rb') as f:db.fromfile(f,2567284*13)
        with open('K10.bin','rb') as f:ext.fromfile(f,2567284*6)
    else:
        db=array('I',map(int,Path(f'atlas{m}.tsv').read_text().split()))
        ext=array('I',[0])*(6*(len(db)//(m+3)))
        for s in Path(f'mixed{m}6.out').read_text().splitlines():
            r,t,i,w,x=map(int,s.split())
            assert r==m and t==6 and db[i*(m+3)+2]==w and 0<x<1<<96
            for l in range(3):ext[i*6+l+3]=x>>(32*l)&0xffffffff
    return db,ext
def run(m):
    begin=time.perf_counter()
    db,ext=load_data(m)
    n=len(db)//(m+3)
    assert len(ext)==6*n
    g=GPU('NVIDIA');g.program(kern)
    a=g.buffer(db,True);k=g.buffer(ext,True);ps=g.buffer(array('I',primes),True)
    step=min(32768,n);bins=847;count=bins*5
    tmp=g.reserve(8*step*bins);wt=g.reserve(4*step*5)
    out=array('I',[0])*count;z=g.buffer(out)
    gen=g.kernel('profiles');red=g.kernel('sumBins');elapsed=0
    for start in range(0,n,step):
        length=min(n-start,step)
        g.run(gen,length,128,a,k,ps,tmp,wt,start,m,length)
        g.run(red,count,128,tmp,wt,ps,z,length)
        if not start or start%(step*12)==0 or start+length==n:
            elapsed+=g.timings()
            print('m',m,'cores',start+length,n,'time',round(elapsed,3),flush=True)
    g.read(z,out);g.close()
    known={**readW('calc/low.tsv'),**readW('calc/solved.tsv')}
    P19=646099441937791106493755218560442089979
    assert 3**m*P19<M
    seen={};tests=0;matches=0
    for b in range(m+1):
        for d in range(m-b+1):
            den=comb(m,b)*comb(m-b,d)
            for ix,(x,s,y) in enumerate(bands):
                j=(b*11+d)*7+ix
                mods=[out[t*bins+j]for t in range(5)]
                v=sum(h*w for h,w in zip(mods,crt))%M
                u,r=divmod(v,den)
                k=key(m-b-d,b,6,d,x,s,y)
                assert not r and 0<u<=P19,(k,r,u)
                assert seen.setdefault(k,u)==u
                matches+=1
                if k in known:
                    assert known[k]==u,(k,x,s,y,u,known[k])
                    tests+=1
                else:assert sum(k)==19
    added=len(set(seen)-set(known))
    print('PASS',m,'checks',tests,'of',matches,'distinct',len(seen),'previously unknown',added,'seconds',time.perf_counter()-begin,flush=True)
    if m==10:
        Path('direct-band.tsv').write_text(''.join(' '.join(map(str,(*k,v)))+'\n'for k,v in sorted(seen.items())))
        Path('bands.in').write_text(' '.join(map(str,out))+'\n')
if __name__=='__main__':
    for x in sys.argv[1:]:run(int(x))
