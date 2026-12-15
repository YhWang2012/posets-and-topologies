"""Four extra points with a two-point source. Exact OpenCL counts and CRT."""
from band import *
from collections import Counter
import os,struct
assert __debug__
kit=r"""
#pragma OPENCL EXTENSION cl_khr_int64_base_atomics : enable
#define SZ 128
#define CATS 242
#define TILE 2048
__kernel void four(__global const uint *atlas,__global const uint *tasks,__global const uint *tab,
   __global const uint *ps,__global ulong *tmp,__global uint *wt,uint start,uint m,uint cnt){
    uint pos=get_group_id(0),lane=get_local_id(0),loc=(start+pos)*3;
    uint idx=tasks[loc],first=tasks[loc+1],last=tasks[loc+2];
    __global const uint *core=atlas+(m+3)*idx;
    __global const uint *pred=core+3;
    __local uint ids[1024],f[1024],e[1024],off[SZ],pairs[TILE],num;
    __local uchar valid[1024];
    __local ulong bins[CATS];
    uint full=(1U<<m)-1;
    if(lane==0){f[0]=1;valid[0]=1;}
    if(lane<5){
        uint p=ps[lane];__global const uint *v=tab+6*idx;
        ulong k=(((ulong)v[2]<<32)|v[1])%p;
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
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    // All partitions of the same core must use the same ordered ideal list.
    uint lo=lane*8,hi=min(lo+8,full+1),len=0;
    for(uint j=lo;j<hi;j++)len+=valid[j];
    off[lane]=len;
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint d=1;d<SZ;d<<=1){
        uint x=lane>=d?off[lane-d]:0;
        barrier(CLK_LOCAL_MEM_FENCE);
        off[lane]+=x;
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    uint N=off[SZ-1],r=off[lane]-len;
    for(uint j=lo;j<hi;j++)if(valid[j])ids[r++]=j;
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint j=lane;j<N;j+=SZ){
        uint a=ids[j],g=0;
        for(uint i=0;i<N;i++){uint p=ids[i];if(!(p&~a))g+=f[p];}
        e[a]=g;
    }
    for(uint base=first;base<last;base+=TILE){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(!lane)num=0;
        barrier(CLK_LOCAL_MEM_FENCE);
        for(uint j=base+lane;j<min(last,base+TILE);j+=SZ){
            uint a=ids[j/N],v=ids[j%N];
            if((a|v)==full)pairs[atomic_inc(&num)]=a|(v<<16);
        }
        barrier(CLK_LOCAL_MEM_FENCE);
        uint NN=N*num;
        for(uint j=lane;j<NN;j+=SZ){
            uint packed=pairs[j/N],a=packed&65535,v=packed>>16,c=a&v,q=ids[j%N];
            if(q&~a)continue;
            uint da=f[a],dv=f[v],dc=f[c],beta=q&c,db=f[beta];
            uint ga=f[a^q],gv=f[v&~q],ec=e[c],eb=e[beta],w=f[q]+ga;
            ulong xx=0,xy=0,pairsum=0;
            for(uint i=0;i<N;i++){
                uint p=ids[i];
                uint le=!(p&~q),inc=!(p&~c);
                if(le){
                    uint alpha=p&c,z=f[alpha]+db+dc;
                    pairsum+=z*z+2*(e[alpha]+eb+ec);
                    if(inc)pairsum+=2*(f[c^p]*w+f[q^p]*f[beta^p]);
                }
                if(inc && q==beta){
                    uint u=p|q;
                    uint h=da+f[a^p]+ga, k=dv+f[v^p]+gv;
                    uint ha=h+f[a^u],hv=k+f[v^u];
                    xx+=ha*ha;xy+=ha*hv;
                    if(le){xx+=2*h*h;xy+=2*h*k;}
                }
            }
            uint slot=(m-popcount(a))*11+(m-popcount(v));
            atom_add(&bins[slot],xx+2*pairsum);
            atom_add(&bins[slot+121],xy);
        }
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint j=lane;j<CATS;j+=SZ)tmp[j*cnt+pos]=bins[j];
}
""" + kern[kern.index('__kernel void sumBins'):]
def inputs4(m):
    if m==10:return load_data(10)
    db=array('I',map(int,Path(f'atlas{m}.tsv').read_text().split()))
    n=len(db)//(m+3)
    ext=array('I',[0])*(6*n)
    for s in Path(f'mixed{m}5.out').read_text().splitlines():
        r,t,i,w,x=map(int,s.split())
        assert r==m and t==5 and db[i*(m+3)+2]==w and 0<x<1<<64
        ext[6*i+1]=x&0xffffffff;ext[6*i+2]=x>>32
    from itertools import islice
    for i in range(n):
        pos=i*(m+3)+3;ids=[0]
        for j,v in enumerate(db[pos:pos+m]):ids.extend([h+(1<<j)for h in ids if not v&~h])
        ext[6*i]=len(ids)
    return db,ext
def make_tasks(ext):
    tasks=array('I')
    for i,n in enumerate(ext[::6]):
        assert 0<n<=1024
        nn=n*n
        step=nn if n<=128 else (8192 if n<=192 else 4096 if n<=256 else 2048 if n<=384 else 1024 if n<=512 else 384)
        if step==nn:tasks.extend((i,0,nn))
        else:
            for j in range(0,nn,step):tasks.extend((i,j,min(j+step,nn)))
    return tasks
def gather(m,bins,out,groups,labels,B=11):
    before=readW('calc/low.tsv')
    before.update(readW('calc/solved.tsv'))
    P19=646099441937791106493755218560442089979
    assert M>3**m*P19
    checks=0;seen={};total=0
    for b in range(m+1):
        for d in range(m+1-b):
            den=comb(m,b)*comb(m-b,d)
            for ix,(x,s,y)in enumerate(labels):
                j=b*B+d+ix*B*B
                v=sum(w*out[h*bins+j]for h,w in enumerate(crt))%M
                u,r=divmod(v,den)
                k=key(m-b-d,b,groups,d,x,s,y)
                assert not r and 0<u<=P19,(m,b,d,x,s,y,k,r,u)
                assert seen.setdefault(k,u)==u
                total+=1
                if k in before:
                    assert before[k]==u,(k,b,d,x,s,y,u,before[k])
                    checks+=1
                else:assert sum(k)==19
    print('PASS',m,'checks',checks,'of',total,'distinct',len(seen),'unknown',len(set(seen)-set(before)),flush=True)
    return seen
def run4(m):
    start=time.perf_counter()
    db,ext=inputs4(m);tasks=make_tasks(ext);n=len(tasks)//3
    print('m',m,'tasks',n,'cores',len(ext)//6,flush=True)
    g=GPU('NVIDIA');g.program(kit)
    a=g.buffer(db,True);k=g.buffer(ext,True);ps=g.buffer(array('I',primes),True);t=g.buffer(tasks,True)
    step=min(n,32768);bins=242;count=bins*5
    tmp=g.reserve(8*step*bins);wt=g.reserve(4*step*5)
    out=array('I',[0])*count;z=g.buffer(out)
    gen=g.kernel('four');red=g.kernel('sumBins');elapsed=0
    for j in range(0,n,step):
        length=min(n-j,step)
        g.run(gen,length,128,a,t,k,ps,tmp,wt,j,m,length)
        g.run(red,count,128,tmp,wt,ps,z,length)
        if j%(step*8)==0 or j+length==n:
            elapsed+=g.timings()
            print(j+length,n,'core',tasks[(j+length-1)*3],'seconds',round(elapsed,4),flush=True)
    g.read(z,out);g.close()
    seen=gather(m,bins,out,5,[(2,2,0),(1,2,1)])
    print('time',time.perf_counter()-start,flush=True)
    if m==10:
        Path('four-mods.in').write_text(' '.join(map(str,out))+'\n')
        Path('direct-four.tsv').write_text(''.join(' '.join(map(str,(*k,v)))+'\n'for k,v in sorted(seen.items())))
if __name__=='__main__':
    for arg in sys.argv[1:]:run4(int(arg))
