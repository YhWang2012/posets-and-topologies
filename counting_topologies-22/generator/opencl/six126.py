"""Six-point extensions on the streamed atlas, with per-record dual folding."""
from use18 import *
from cover126 import improve
from twelve_test import Run,B,small
from five_table import total11,release
from trans810 import load_ref
import os,subprocess,struct
assert __debug__
MAX=1048576
D=json.loads(Path('calc/moments.json').read_text())
names={(12,6):'twelve6',(6,12):'six12'}
N12=1226063686
def saveState(p,data):
    tmp=p.with_suffix('.next')
    tmp.write_text(json.dumps(data));os.replace(tmp,p)
def summarize(m,t,comp,mark,ref,tm,wall,write):
    seen=aggregate(m,t,comp,labels,True,1)
    lower={**readW('calc/low.tsv'),**readW('calc/solved.tsv')}
    rows=[];eqs=[];matrix={};checks=0
    assert M>m*P[m+2+t]
    for l,r in product(range(m),repeat=2):
        mods=[mark[j*m*m+l*m+r] for j in range(5)]
        x=sum(h*v for h,v in zip(crt,mods))%M
        assert (x>0)==(l+r<m) and x<=m*P[m+2+t]
        matrix[l,r]=x
        if l+r>=m or l>r:continue
        den=comb(m,r)*comb(m-r,l)*(m-l-r)
        v,res=divmod(x,den);assert not res
        row=[(key(m-1-l-r,i,2-i,l,j,t-j,r),comb(2,i)*comb(t,j)) for i in range(3)for j in range(t+1)]
        if all(k in lower for k,c in row):
            assert sum(lower[k]*c for k,c in row)==v
            checks+=1
        else:eqs.append(row+[(None,-v)])
        rows.append((m,l,r,2,t,den,v,*mods))
    assert all(matrix[l,r]==matrix[r,l] for l,r in matrix)
    assert sum(matrix.values())==m*ref
    print('PASS F',m,2,t,ref,'rows',len(rows),'known',checks,'new',len(eqs),'GPU',round(tm,3),'wall',round(wall,3),flush=True)
    if write:
        Path(f'marks{m}{t}.new').write_text(''.join(' '.join(map(str,row))+'\n' for row in rows))
        Path(f'equations-{m}{t}.json').write_text(json.dumps(eqs,separators=(',',':')))
        save(names[m,t],comp,seen)
    else:assert not eqs


def ref(m,lo,n):
    if m<10:return load_ref(m,6)[lo:lo+n]
    stride=6 if m==10 else 4
    dat=array('I')
    with open('K10.bin' if m==10 else 'K116.bin','rb')as f:
        f.seek(lo*4*stride);dat.fromfile(f,n*stride)
    return [x+(y<<32)+(z<<64)for x,y,z in zip(dat[stride-3::stride],dat[stride-2::stride],dat[stride-1::stride])]
class Work:
    expand=Run.expand
    def __init__(self,g,m,fold):
        self.g=g;self.m=m;self.fold=fold
        self.a=g.reserve(B*60);self.dual=g.reserve(B*60)
        self.p=g.reserve(B*56);self.w=g.reserve(B*8)
        self.kind=g.reserve(B*4);self.jobs=g.reserve(MAX*12)
        self.raw=g.reserve(B*24);self.count=g.reserve(4)
        self.read,self.pre,self.do,self.post=map(g.kernel,['decode','select6','six','collect6'])
        self.ps=g.buffer(array('I',primes),True)
        self.host=array('I',[0])*(656*5*32*2)
        self.tot=g.buffer(self.host);self.err=g.buffer(array('I',[0]))
        self.offset=[0]*(656*5)
        self.elapsed=[0.,0.,0.]
        self.calls=0;self.n=0;self.start=time.perf_counter()
        self.size=0;self.maxbox=0
    def vals(self):
        self.g.read(self.tot,self.host)
        v=memoryview(self.host).cast('B').cast('Q')
        return [x+sum(v[i*32:i*32+32])for i,x in enumerate(self.offset)]
    def launch(self,n,old=None):
        self.n+=n
        g=self.g;m=self.m
        cnt=array('I',[0]);hi=D[6][m]
        assert hi<1<<96 and n<=B
        g.write(self.count,cnt)
        g.run(self.pre,n,128,self.a,self.dual,self.kind,self.jobs,self.count,self.raw,m,self.fold,hi&0xffffffff,hi>>32&0xffffffff,hi>>64)
        g.read(self.count,cnt);k=cnt[0];self.calls+=k
        assert k<=MAX,(n,k)
        self.maxbox=max(k,self.maxbox);self.elapsed[0]+=g.timings()
        for j in range(0,k,8192):
            g.run(self.do,min(8192,k-j),128,self.a,self.jobs,self.raw,m,j)
        self.elapsed[1]+=g.timings()
        g.run(self.post,2*n,128,self.a,self.dual,self.kind,self.raw,self.ps,self.tot,m,self.err)
        self.elapsed[2]+=g.timings()
        if old is not None:
            kinds=array('I',[0])*n;g.read(self.kind,kinds)
            raw=array('I',[0])*(6*n);g.read(self.raw,raw)
            assert len(old)==n
            for j,((a,b,c),v,h)in enumerate(zip(struct.iter_unpack('<QQQ',raw),old,kinds)):
                val=a+(b<<32)+(c<<64)
                assert 0<=h<=2 and val==(v if h else 0),(m,j,v,h,val)
                self.size+=int(bool(h))
    def progress(self,pos):
        self.check()
        print('six126',self.m,'fold',self.fold,'cursor',pos,'rows',self.n,'jobs',self.calls,'peak',self.maxbox,'checked',self.size,'GPU',[round(t,4) for t in self.elapsed],'wall',round(time.perf_counter()-self.start,3),flush=True)
    def check(self):
        flag=array('I',[0]);self.g.read(self.err,flag);assert not flag[0]
    def finish(self):
        m=self.m;scale=27720**max(0,m-10)
        data=self.vals()
        vals=[[data[5*i+j]*pow(scale,-1,p)%p for j,p in enumerate(primes)]for i in range(656)]
        def exact(i):return sum(w*v for w,v in zip(crt,vals[i]))%M
        low=readW('calc/low.tsv')
        assert exact(651)==P[m] and exact(652)==low[m,0,0,0,0,0,6]
        assert exact(653)==D[m][1] and exact(654)==low[m,0,0,0,0,0,2]
        assert 0<exact(655)<=P[m+8]
        assert all(not any(vals[(b*13+d)*3+j])for b in range(13) for d in range(13) if b+d>m for j in range(3))
        comp=array('I',(vals[(b*13+d)*3+i][j]for j in range(5)for b in range(m+1)for d in range(m+1)for i in range(3)))
        mark=array('I',(vals[507+x*12+y][j]for j in range(5)for x in range(m)for y in range(m)))
        print('PASS masses',m,'order N K2 K6 F2,6',*[exact(j)for j in range(651,656)],flush=True)
        summarize(m,6,comp,mark,exact(655),sum(self.elapsed),time.perf_counter()-self.start,m==12)
        return vals
    def verify(self,lo=0,hi=None):
        m=self.m
        if m==11:
            n=total11;f=open('expanded11.bin','rb')
        elif m==10:
            n=2567284;f=open('atlas10.bin','rb')
        else:
            base=small(m)[0];n=len(base)//(m+3)
        hi=n if hi is None else hi
        assert 0<=lo<hi<=n
        for i in range(lo,hi,B):
            k=m+3;r=min(hi-i,B)
            if m<10:db=base[i*k:(i+r)*k]
            else:
                f.seek(i*k*4);db=array('I');db.fromfile(f,k*r)
                if m==10:db[1::13]=array('I',[0])*r
            assert db[0]==i
            self.g.write(self.a,db)
            self.launch(r,ref(m,i,r))
        self.progress(hi)
        if m>=10:f.close()
        if not lo and hi==n:return self.finish()
    def stream(self,start=0,limit=total11):
        full=start==0 and limit==total11
        assert 0<=start<limit<=total11
        assert ((N12+31)//32)*24*max(primes)<1<<64
        state=Path('six126.json')
        if full:
            assert self.fold==1
            sig=hashlib.sha256(kit.encode()+Path('six126.py').read_bytes()+Path('grow12.cpp').read_bytes()).hexdigest()
            if state.is_file():
                z=json.loads(state.read_text())
                assert z['sig']==sig
                start=z['cursor'];self.n=z['count'];self.elapsed=z['gpu'];self.calls=z['jobs'];self.offset=z['bins']
        with open('expanded11.bin','rb')as f:
            while start<limit:
                step=4 if start<16 else 32 if start<512 else 256 if start<8192 else 2048 if start<131072 else 32768
                stop=min(limit,start+step)
                check=True
                with subprocess.Popen(['./grow12','stream',str(start),str(stop)],stdout=subprocess.PIPE)as p:
                    while True:
                        # The first records have exceptionally large ideal lattices.
                        z=p.stdout.read((256 if start<512 else 2048 if start<8192 else B)*8)
                        if not z:break
                        n=self.expand(z,f,self.n,check)
                        self.launch(n);check=False
                    assert p.wait()==0
                start=stop;self.progress(start)
                if full:
                    saveState(state,dict(sig=sig,cursor=start,count=self.n,gpu=self.elapsed,jobs=self.calls,bins=self.vals()))
            if full:assert self.n==N12;self.finish()
if __name__=='__main__':
    kit=improve();g=GPU('NVIDIA')
    try:g.program(kit)
    except Exception:
        Path('err126.cl').write_text(kit);raise
    for arg in sys.argv[1:]:
        m,f,*span=map(int,arg.split(':'))
        task=Work(g,m,f)
        if m<12:task.verify(*span)
        else:task.stream(*span)
        release(g)
    g.close()
