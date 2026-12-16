"""Recover the transposed 8 x m homomorphism table and the original m x 8 column."""
from eight_code import classify8,chunks,common,inner
from eight import data_for
from seven import length as len10
def length(n):
    return min(len10(n),((1<<64)-1)//(n**6))

from ocl import *
from band import readW
from collections import Counter
import json,hashlib,struct
WIDTH=24
# Each task has L pairs and each fixed pair has at most N^6 completions.
# L*N^6 < 2^64 is checked by the host.
def one(ix,head,T):
    s,E,star=head
    name='vec%d'%ix;nt=len(T)
    c=common[common.index('__kernel'):common.index('    ulong wide=0;')]

    c=c.replace('KNAME',name).replace('__global uint *out','__global ulong *out')
    c=c.replace('uint id=base+get_group_id(0)','uint id=get_group_id(0)')
    c+=r"""
    ulong vsum[LEN]={0};
    BODY
    __local ulong red[LEN*SIZE];
    for(uint h=0;h<LEN;h++)red[h*SIZE+lane]=vsum[h];
    for(uint d=SIZE/2;d;d>>=1){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<d){
            for(uint h=0;h<LEN;h++)red[h*SIZE+lane]+=red[h*SIZE+lane+d];
        }
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    if(lane<LEN)out[lane*base+id]=red[lane*SIZE];
}
""".replace('LEN',str(nt)).replace('BODY',inner(s,E,T,True))
    return name,c
reduction=r"""
#define SIZE 128
__kernel void project(__global const ulong *src,__global const uint *weight,
                      __global ulong *sum, uint count){
    uint h=get_group_id(0),lane=get_local_id(0);
    ulong a=0,b=0;
    for(uint j=lane;j<count;j+=256){
        ulong v=src[h*count+j],w=weight[j],p=v*w;
        a+=p;b+=mul_hi(v,w)+(a<p);
    }
    __local ulong lo[256],hi[256];
    lo[lane]=a;hi[lane]=b;
    for(uint d=128;d;d>>=1){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<d){
            ulong p=lo[lane+d];
            lo[lane]+=p;hi[lane]+=hi[lane+d]+(lo[lane]<p);
        }
    }
    if(!lane){sum[2*h]=lo[0];sum[2*h+1]=hi[0];}
}
__kernel void original(__global const ulong *src,__global const uint *weight,
                       __global ulong *sum, uint count,uint cols){
    uint j=get_global_id(0);
    if(j>=count)return;
    ulong a=sum[2*j],b=sum[2*j+1];
    for(uint k=0;k<cols;k++){
        ulong v=src[k*count+j],w=weight[k],p=v*w;
        a+=p;b+=mul_hi(v,w)+(a<p);
    }
    sum[2*j]=a;sum[2*j+1]=b;
}
"""
def val128(buf,i):return sum(buf[4*i+j]<<(32*j)for j in range(4))
def load_ref(m,t):
    out=[]
    for row in Path(f'mixed{m}{t}.out').read_text().splitlines():
        a,b,i,w,x=map(int,row.split())
        assert a==m and b==t and i==len(out)
        out.append(x)
    return out
def readbin(name,n):
    data=array('I')
    with open(name,'rb')as fp:
        data.fromfile(fp,n*4)
        assert not fp.read(1)
    return [x+(y<<32)+(z<<64)for x,y,z in zip(data[1::4],data[2::4],data[3::4])]
def writebin(name,sz,v):
    assert len(sz)==len(v)
    with open(name+'.tmp','wb')as fp:
        for n,x in zip(sz,v):
            assert 0<x<1<<96
            fp.write(struct.pack('<IIII',n,x&0xffffffff,x>>32&0xffffffff,x>>64))
    os.replace(name+'.tmp',name+'.bin')
class Atlas:
    def __init__(self,g,m):
        a,z=data_for(m);jobs=array('I');ws=array('I')
        self.m=m;self.db=a;self.sz=z;self.time=0.
        for i,n in enumerate(z):
            dual=a[(m+3)*i+1]
            if i>dual:continue
            # Each row is averaged with its dual at the end. A singleton
            # therefore already occurs once, a two-row orbit needs both labels.
            wt=a[i*(m+3)+2]*(1 if i==dual else 2)
            for j in range(0,n*n,length(n)):
                end=min(n*n,j+length(n))
                assert (end-j)*n**6<1<<64
                jobs.extend((i,j,end));ws.append(wt)
        self.n=len(ws);self.jobs=jobs
        assert self.n*WIDTH<1<<32
        assert 2*sum(a[2::m+3])*max(z)**8<1<<128
        self.a=g.buffer(a,True);self.b=g.buffer(jobs,True);self.w=g.buffer(ws,True)
        self.temp=g.reserve(self.n*8*WIDTH)
        self.out=array('I',[0])*(self.n*4);self.org=g.buffer(self.out)
        self.results=[0]*16999
        self.targets=load_ref(8,m)if m<9 else readbin('K89.bin',16999)if m==9 else None
        print('size',m,'tasks',self.n,'max N',max(z),flush=True)
    def apply(self,g,kernel,project,original,weights,idx,dst):
        c=len(idx);n=self.n
        g.run(kernel,n,128,self.a,self.b,self.temp,self.m,n)
        g.run(project,c,256,self.temp,self.w,dst,n)
        g.run(original,(n+127)//128,128,self.temp,weights,self.org,n,c)
        self.time+=g.timings()
        result=array('I',[0])*(4*c);g.read(dst,result)
        for j,(i,d,w)in enumerate(idx):
            assert self.results[i]==0
            x=val128(result,j);assert x>0
            self.results[i]=x
            if self.targets is not None and self.results[d]:
                assert self.results[d]+x==2*self.targets[i],(self.m,i,d,w,self.results[d],x,self.targets[i])
    def save(self,g,path):
        g.read(self.org,self.out)
        path.write_bytes(self.out.tobytes())
        return [self.results,self.time]
    def resume(self,g,state,path):
        self.results,self.time=state
        buf=array('I');buf.frombytes(path.read_bytes())
        assert len(buf)==len(self.out)
        g.write(self.org,buf)
    def verify(self,g,atlas,sz):
        m=self.m
        g.read(self.org,self.out);sums=[0]*len(self.sz)
        for i in range(self.n):sums[self.jobs[3*i]]+=val128(self.out,i)
        old=[sums[min(i,self.db[(m+3)*i+1])]for i in range(len(self.sz))]
        if m<9:assert old==load_ref(m,8)
        if m==9:assert old==readbin('K98.bin',len(old))
        high=json.loads(Path('calc/moments.json').read_text())[8][m]
        assert old[0]==max(old)==high<1<<96 and min(old)>0
        print('PASS original',m,8,'values',len(sums),'antichain',high,flush=True)
        v=[]
        for i,h in enumerate(self.results):
            j=atlas[11*i+1];z,r=divmod(h+self.results[j],2)
            assert r==0 and z>0 and h and self.results[j]
            v.append(z)
        if self.targets:assert self.targets==v
        moment=sum(h*w for h,w in zip(v,atlas[2::11]))
        ref=readW('calc/low.tsv')[8,0,0,0,0,0,m]
        assert moment==ref==sum(w*h for w,h in zip(self.db[2::m+3],old))
        anti=json.loads(Path('calc/moments.json').read_text())[m][8]
        assert v[0]==max(v)==anti<1<<96
        print('PASS transpose',8,m,'values',len(v),'moment',moment,'antichain',anti,'GPU',round(self.time,4),flush=True)
        if m==10:
            writebin('K108',self.sz,old)
            writebin('K810',sz,v)
def run(ms,limit):
    start=time.perf_counter()
    D=json.loads(Path('calc/moments.json').read_text())
    for i,j in [(8,10),(10,8)]:
        print('max',i,j,D[i][j],D[i][j].bit_length(),flush=True)
        assert D[i][j]<1<<96
    back={};tab=classify8(back)
    assert len(back)==16999
    blocks=[]
    for head,T in sorted(tab.items()):
        for p in chunks(T,WIDTH,54):blocks.append((head,p))
    print('blocks',len(blocks),flush=True)
    assert WIDTH <= 24
    g=GPU('NVIDIA');g.program(reduction)
    project=g.kernel('project');original=g.kernel('original')
    ok(fun('ReleaseProgram',I,P)(g.pr))
    a,sz=data_for(8)
    data=[Atlas(g,m)for m in ms]
    weights=g.reserve(WIDTH*4);dst=g.reserve(WIDTH*16)
    dig=hashlib.sha256(str(ms).encode())
    for f in ['eight_groups.py','eight.py','eight_code.py','trans810.py','seven_code.py','atlas8.tsv']+[f'atlas{m}.tsv'for m in ms if m<10]+['atlas10.bin','K10.bin']:dig.update(Path(f).read_bytes())
    ck=Path('transpose810.json');checkpoint=not limit and 10 in ms
    first=0
    if checkpoint and ck.exists():
        state=json.loads(ck.read_text())
        assert state['hash']==dig.hexdigest()
        first=state['first'];tag=state['slot']
        for d,v in zip(data,state['data']):d.resume(g,v,Path('tr810-%d-%d.bin'%(d.m,tag)))
    last=min(limit,len(blocks))if limit else len(blocks)
    slot=state['slot']if first else 0
    if first==last:
        g.program(reduction)
    for i in range(first,last,8):
        vec=blocks[i:min(last,i+8)]
        built=[one(i+j,h,t)for j,(h,t)in enumerate(vec)]
        code='#define SIZE 128\n'+'\n'.join(c for n,c in built)
        try:g.program(code)
        except Exception:
            Path('err810.cl').write_text(code);raise
        for j,(head,T)in enumerate(vec):
            idx=[back[head,key]for key in T]
            assert list(T.values())==[w for q,v,w in idx]
            g.write(weights,array('I',T.values()))
            k=g.kernel(built[j][0])
            for d in data:d.apply(g,k,project,original,weights,idx,dst)
            ok(fun('ReleaseKernel',I,P)(g.kernels.pop()))
        nxt=i+len(vec)
        if nxt<last:ok(fun('ReleaseProgram',I,P)(g.pr))
        done=sum(bool(v)for v in data[0].results)
        print('tr810',nxt,last,'terms',done,'type',head[0],'GPU',[round(d.time,2)for d in data],'wall',round(time.perf_counter()-start,2),flush=True)
        if checkpoint and (nxt%32==0 or nxt==last):
            slot=1-slot
            tables=[d.save(g,Path('tr810-%d-%d.bin'%(d.m,slot)))for d in data]
            tmp=ck.with_suffix('.next')
            tmp.write_text(json.dumps(dict(first=nxt,data=tables,slot=slot,hash=dig.hexdigest())))
            os.replace(tmp,ck)
    if last==len(blocks):
        for d in data:d.verify(g,a,sz)
    g.close()
if __name__=='__main__':
    run(list(map(int,sys.argv[1:])),int(os.environ.get('BLOCKS',0)))
