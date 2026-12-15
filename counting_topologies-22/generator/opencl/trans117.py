"""Compute both ways of the 7 x 11 table. All mapping sums are carried out on OpenCL."""
from seven_vector import classify7,chunks,one
from trans810 import reduction,val128,readbin,load_ref
from seven import data_for
from ocl import *
from band import readW
from collections import Counter
import struct,json,hashlib
assert __debug__
WIDTH=24
CHUNK=32768
SIZE11=46749427
MAXOUT=1<<96
def signature(m,assembly):
    h=hashlib.sha256(assembly.encode())
    ff=['atlas7.tsv','seven_vector.py','trans117.py','trans810.py']
    ff+=['atlas11.bin','atlas11N.bin'] if m==11 else []
    for f in ff:
        with open(f,'rb')as fp:
            for s in iter(lambda:fp.read(4<<20),b''):h.update(s)
    return h.hexdigest()
def setup():
    st=time.perf_counter()
    back={};tab=classify7(back)
    assert len(back)==2045
    parts=[]
    for head,T in sorted(tab.items()):
        for p in chunks(T,WIDTH,48):
            idx=[back[head,t]for t in p]
            assert [w for i,d,w in idx]==list(p.values())
            name,s=one(len(parts),head,p)
            parts.append((head[0],name,s,idx))
    assert sorted(i for a,n,s,idx in parts for i,d,w in idx)==list(range(2045))
    print('parts',len(parts),'by pivots',Counter(a for a,n,s,v in parts),'setup',time.perf_counter()-st,flush=True)
    g=GPU('NVIDIA')
    g.program(reduction)
    project=g.kernel('project');original=g.kernel('original')
    progs=[]
    weights=array('I')
    for first in range(0,len(parts),8):
        ok(fun('ReleaseProgram',I,P)(g.pr))
        pack=parts[first:first+8]
        code='#define SIZE 128\n'+'\n'.join(s for a,n,s,idx in pack)
        try:g.program(code)
        except Exception:
            Path('err-117.cl').write_text(code)
            raise
        for a,n,s,idx in pack:
            progs.append((a,g.kernel(n),idx,g.buffer(array('I',(w for i,d,w in idx)),True)))
    print('compiled',len(parts),'seconds',round(time.perf_counter()-st,3),flush=True)
    return g,progs,project,original,''.join(s for a,n,s,idx in parts)
def length(n):
    t=n*n if n<=128 else 8192 if n<=200 else 4096 if n<=280 else 2048 if n<=400 else 1024 if n<=700 else 512 if n<=1024 else 256
    return min(t,((1<<64)-1)//(n**5))
def write_new(name,text):
    p=Path(name);tmp=p.with_suffix('.next')
    tmp.write_text(text);os.replace(tmp,p)
def limits(m):
    M=json.loads(Path('calc/moments.json').read_text())
    hi=M[7][m];lo=M[m][7]
    assert hi<MAXOUT and 2*lo<1<<128
    return hi,lo
class Run:
    def __init__(self,env,m):
        g,self.progs,self.project,self.original,self.assembly=env
        self.g=g;self.m=m;self.Time=Counter()
        self.ref=load_ref(7,m)if m<11 else None
        self.old=load_ref(m,7) if m<10 else readbin('K107.bin',2567284)if m==10 else None
        self.high,self.upper=limits(m)
        self.H,self.sz=data_for(7)
        assert len(self.sz)==2045 and self.sz[0]==128
        if m==11:
            self.n=SIZE11
            self.data=open('atlas11.bin','rb')
            self.sizes=open('atlas11N.bin','rb')
        else:
            self.db,self.allN=data_for(m);self.n=len(self.allN)
        self.total=[0]*2045
        self.start=time.perf_counter()
        self.jobs=0
        self.buf0=len(g.bufs)
        self.a=g.reserve(CHUNK*4*(m+3))
        self.b=g.reserve(CHUNK*12);self.w=g.reserve(CHUNK*4)
        self.tmp=g.reserve(CHUNK*8*WIDTH);self.dst=g.reserve(16*WIDTH)
        self.org=g.reserve(CHUNK*16)
    def close(self):
        if self.m==11:
            self.data.close();self.sizes.close()
        for h in self.g.bufs[self.buf0:]:ok(fun('ReleaseMemObject',I,P)(h))
        del self.g.bufs[self.buf0:]
    def take(self,i,n):
        r=self.m+3
        if self.m==11:
            self.data.seek(4*r*i);self.sizes.seek(4*i)
            a=array('I');q=array('I')
            a.fromfile(self.data,n*r);q.fromfile(self.sizes,n)
        else:
            a=self.db[r*i:r*(i+n)]
            q=self.allN[i:i+n]
        assert len(q)==n and len(a)==n*r and a[0]==i and a[-r]==i+n-1
        return a,q
    def apply(self,db,J,W,values):
        g=self.g;n=len(W)
        if not n:return
        assert n<=CHUNK and len(J)==3*n
        g.write(self.a,db);g.write(self.b,J);g.write(self.w,W)
        out=array('I',[0])*(n*4);g.write(self.org,out)
        buf=array('I',[0])*(4*WIDTH)
        for typ,k,idx,weights in self.progs:
            c=len(idx)
            g.run(k,n,128,self.a,self.b,self.tmp,self.m,n)
            g.run(self.project,c,256,self.tmp,self.w,self.dst,n)
            g.run(self.original,(n+127)//128,128,self.tmp,weights,self.org,n,c)
            self.Time[typ]+=g.timings()
            g.read(self.dst,buf)
            for j,(i,d,w)in enumerate(idx):
                self.total[i]+=val128(buf,j)
        g.read(self.org,out)
        for i in range(n):values[J[3*i]]+=val128(out,i)
        self.jobs+=n
    def process(self,first,limit,fp):
        m=self.m;r=m+3
        slab=CHUNK if first else 4096
        if m==11:
            slab=8 if first<64 else 64 if first<1024 else 512 if first<16384 else 4096 if first<131072 else CHUNK
        n=min(limit-first,slab)
        db,q=self.take(first,n)
        J=array('I');W=array('I')
        vals=[0]*n
        for t in range(n):
            i=first+t
            assert db[r*t]==i
            d,w=db[r*t+1],db[r*t+2]
            assert 0<=d<self.n and w>0
            if i>d:continue
            N=q[t]
            assert m+1<=N<=1<<m
            if i==0:
                # Q is an antichain. B(H,Q) is the number of independent ideal choices.
                assert N==1<<m and d==0 and w==1
                v=[h**m for h in self.sz]
                assert not any(self.total)
                self.total=v
                vals[t]=sum(z*w for z,w in zip(v,self.H[2::10]))
                assert vals[t]==self.high
                continue
            step=length(N)
            assert step>=1 and step*(N**5)<1<<64
            ct=(N*N+step-1)//step
            assert ct<=CHUNK
            if len(W)+ct>CHUNK:
                self.apply(db,J,W,vals)
                J=array('I');W=array('I')
            for j in range(0,N*N,step):
                J.extend((t,j,min(N*N,j+step)))
                W.append(w if d==i else 2*w)
        self.apply(db,J,W,vals)
        data=bytearray()
        for t,v in enumerate(vals):
            i=first+t;d=db[r*t+1]
            assert (v>0)==(i<=d) and v<=self.high
            if self.old and v:assert v==self.old[i]==self.old[d],(i,v,self.old[i])
            data.extend(struct.pack('<IIII',q[t],v&0xffffffff,v>>32&0xffffffff,v>>64))
        if fp:
            fp.seek(16*first);fp.write(data);fp.flush()
        return first+n
    def verify(self,filename):
        m=self.m
        vals=[]
        for i,x in enumerate(self.total):
            d=self.H[10*i+1];z,h=divmod(x+self.total[d],2)
            assert not h and 0<z<=self.upper
            vals.append(z)
        assert vals[0]==max(vals)==self.upper
        if self.ref:assert vals==self.ref
        target=readW('calc/low.tsv')[m,0,0,0,0,0,7]
        assert sum(v*w for v,w in zip(vals,self.H[2::10]))==target
        print('PASS transpose',7,m,'orders',len(vals),'antichain',vals[0],'total',target,flush=True)
        if m==11:
            import mmap
            with open(filename,'r+b')as fp, mmap.mmap(fp.fileno(),0)as rows:
                assert len(rows)==16*self.n
                s=0
                for pos in range(0,self.n,CHUNK):
                    db,q=self.take(pos,min(CHUNK,self.n-pos))
                    for t,N in enumerate(q):
                        i=pos+t;d=db[14*t+1];w=db[14*t+2]
                        if i>d:rows[16*i:16*i+16]=rows[16*d:16*d+16]
                        z,u,v,w2=struct.unpack_from('<IIII',rows,16*i)
                        h=u+(v<<32)+(w2<<64)
                        assert z==N and 0<h<=self.high
                        s+=h*w
                rows.flush()
            assert s==target
            os.replace(filename,'K117.bin')
            write_new('K711.tsv',''.join(' '.join(map(str,(7,11,i,self.H[10*i+2],z)))+'\n'for i,z in enumerate(vals)))
        else:assert sum(x*w for x,w in zip(self.old,self.db[2::m+3]))==target
        print('PASS original',m,7,'orders',self.n,'moment',target,flush=True)
    def go(self,lo=0,hi=None):
        limit=self.n if hi is None else hi
        full=(lo==0 and limit==self.n)
        assert 0<=lo<limit<=self.n
        m=self.m
        ck=Path('tr117.json');filename=Path('K117.part')
        save=full and m==11
        first=lo;fp=None
        if save:
            digest=signature(m,self.assembly)
            if ck.exists():
                v=json.loads(ck.read_text());assert v['sha']==digest
                first=v['next'];self.total=v['total'];self.Time=Counter({int(k):q for k,q in v['time'].items()});self.jobs=v['jobs']
                assert filename.stat().st_size>=first*16
            fp=open(filename,'r+b'if first else 'w+b')
        while first<limit:
            first=self.process(first,limit,fp)
            if save:
                write_new(ck,json.dumps(dict(sha=digest,next=first,total=self.total,time=dict(self.Time),jobs=self.jobs)))
            print('tr7',m,first,limit,'jobs',self.jobs,'GPU',[round(self.Time[x],4)for x in (2,3,4)],'wall',round(time.perf_counter()-self.start,3),flush=True)
        if fp:fp.close()
        if full:self.verify(filename)
        self.close()
if __name__=='__main__':
    env=setup()
    for arg in sys.argv[1:]:
        m,*r=map(int,arg.split(':'));Run(env,m).go(*r)
    env[0].close()
