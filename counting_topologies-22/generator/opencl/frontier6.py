"""Exact rectangular moments from two ways of marking maximal elements."""
from band import GPU,Path,array,readW,M,P,primes,crt,time,sys
from twelve_test import Run,B
from twelve_code import decode
from five_table import total11,release
from itertools import permutations
from functools import lru_cache
from math import comb
import hashlib,json,os,subprocess,struct
assert __debug__
kit=decode+Path('frontier6.cl').read_text()
D=json.loads(Path('calc/moments.json').read_text())
DIR=Path('frontier');DIR.mkdir(exist_ok=True)
N12=1226063686
def inc(f,data):
    with open(f,'rb')as fp:
        for b in iter(lambda:fp.read(1<<20),b''):data.update(b)
def digest():
    h=hashlib.sha256(kit.encode())
    for s in ['grow12.cpp','atlas6.tsv','frontier6.py','twelve_test.py']:inc(s,h)
    return h.hexdigest()
def store(p,text):
    t=p.with_suffix('.next')
    t.write_text(text);os.replace(t,p)
@lru_cache(None)
def small(m):
    db=array('I',map(int,Path(f'atlas{m}.tsv').read_text().split()))
    assert sum(db[2::m+3])==P[m]
    return db
@lru_cache(None)
def lookup():
    # All valid six-element strict predecessor triangles.
    tab=array('I',[0xffffffff])*(1<<15)
    db=small(6)
    for k in range(318):
        v=db[9*k+3:9*k+9]
        for p in permutations(range(6)):
            mask=code=0
            for j,b in enumerate(p):
                h=v[b]
                if h&~mask:break
                mask|=1<<b
                for i in range(j):code|=((h>>p[i])&1)<<(j*(j-1)//2+i)
            else:
                assert tab[code]in(0xffffffff,k)
                tab[code]=k
    hits=0
    for x,i in enumerate(tab):
        row=[(x>>(j*(j-1)//2))&((1<<j)-1)for j in range(6)]
        valid=all(not (a>>j&1)or not (row[j]&~a) for a in row for j in range(6))
        assert valid==(i!=0xffffffff)
        hits+=valid
    print('PASS lookup by transitivity',hits,flush=True)
    bit=[]
    for s in range(64):
        bit.append(sum(1<<t for t in range(64)if s&t==s))
    for r in range(7):bit.append(sum(1<<t for t in range(64)if bin(t).count('1')==r))
    bits=array('I',(v>>b&0xffffffff for v in bit for b in (0,32)))
    pack=bytearray()
    for s in range(64):
        chosen=[j for j in range(6)if s>>j&1]
        for a in range(64):pack.append(sum((a>>j&1)<<i for i,j in enumerate(chosen)))
    e=array('I');e.frombytes(pack)
    return tab,bits,e
def table(q,x):
    binary={(8,9),(9,8),(10,7),(10,8),(8,10),(11,6),(11,7)}
    if (q,x)in binary:return f'K{q}{x}.bin',4
    if (q,x)==(10,6):return 'K10.bin',6
    if (q,x)in ((7,11),(9,9)):return f'K{q}{x}.tsv',0
    return f'mixed{q}{x}.out',0
def word4(x):
    assert 0<x<1<<128
    return tuple(x>>j&0xffffffff for j in (0,32,64,96))
def read_table(q,x):
    s,w=table(q,x)
    assert not w
    db=small(q);v=[]
    for line in Path(s).read_text().splitlines():
        m,t,i,j,y=map(int,line.split())
        assert (m,t,i,j)==(q,x,len(v),db[(q+3)*i+2])
        v.append(y)
    assert len(v)*(q+3)==len(db)
    return v
def direct(name,q,x,count):
    s,w=table(q,x)
    if w:
        T=array('I')
        with open(s,'rb')as f:T.fromfile(f,w*count);assert not f.read(1)
        t=array('I',[0])*(count*4)
        for j in range(3):t[j::4]=T[w-3+j::w]
        return t
    return array('I',(b for v in read_table(q,x) for b in word4(v)))
def source(q,kind,r):
    if q==11:
        if kind and r==7:return 'atlas11.bin',46749427,False
        return 'expanded11.bin',total11,True
    if q==10:return 'atlas10.bin',2567284,False
    return None,len(small(q))//(q+3),False
def tag(q,kind,r):return f'{"min" if kind else "up"}-{q}-{r}'
def path(q,kind,r):return DIR/(tag(q,kind,r)+'.txt')
def weights6():return small(6)[2::9]
class Pass:
    expand=Run.expand
    def __init__(self,g,m,kind,r,copies,scaled):
        self.g=g;self.m=m;self.kind=kind;self.r=r;self.copies=copies;self.scaled=scaled
        self.name=tag(m,kind,r)
        self.scale=27720**(m-10)if scaled else 1
        assert copies in (1,2,3) and (not kind or copies==1)
        self.a=g.reserve(B*60);self.p=g.reserve(B*56);self.w=g.reserve(B*8)
        self.ps=g.buffer(array('I',primes),True)
        self.keys,self.sup,self.ext=[g.buffer(v,True)for v in lookup()]
        self.K=g.reserve(B*16);self.proc=g.kernel('frontier');self.read=g.kernel('decode')
        self.host=array('I',[0])*(320*5*128*2*copies)
        self.acc=g.buffer(self.host)
        self.offset=[0]*(copies*320*5);self.tm=0.;self.start=time.perf_counter()
    def launch(self,count):
        g=self.g
        g.run(self.proc,count,64,self.a,self.ps,self.keys,self.sup,self.ext,self.K,self.acc,self.m,self.kind,self.r,self.copies,int(self.scaled))
        self.tm+=g.timings()
    def bins(self):
        self.g.read(self.acc,self.host)
        v=memoryview(self.host).cast('B').cast('Q')
        return [x+sum(v[i*128:i*128+128])for i,x in enumerate(self.offset)]
    def finish(self):
        m=self.m;data=self.bins()
        assert M>P[18]*comb(12,6)*720
        def decode(j,h):
            residues=[data[(5*j+k)*320+h]*pow(self.scale,-1,p)%p for k,p in enumerate(primes)]
            z=sum(c*y for c,y in zip(residues,crt))%M
            return z,residues
        assert decode(0,318)[0]==P[m] and decode(0,319)[0]==D[m][1],(m,decode(0,318),P[m],decode(0,319),D[m][1])
        for b in range(self.copies):
            r=self.r+b;out=[]
            for i,w in enumerate(weights6()):
                z,mods=decode(b,i)
                x,h=divmod(z,comb(m,6)*w)
                assert h==0 and 0<x<=P[m+r],(self.name,i,b,z,h)
                out.append((i,w,x,*mods))
            name=tag(m,self.kind,r)
            store(path(m,self.kind,r),''.join(' '.join(map(str,a))+'\n'for a in out))
            print('PASS',name,'atlas mass, ideal total, 318 positive divisible sums','GPU',round(self.tm,3),'wall',round(time.perf_counter()-self.start,3),flush=True)
    def sweep(self):
        m=self.m;f,n,scaled=source(m,self.kind,self.r)
        assert self.scaled==scaled and ((n+127)//128)*comb(m,6)*max(primes)<1<<64
        if f:fp=open(f,'rb')
        T=direct(self.name,m,self.r,n)if self.kind else None
        for lo in range(0,n,B):
            l=min(B,n-lo);k=m+3
            if f:db=array('I');db.fromfile(fp,k*l)
            else:db=small(m)[lo*k:(lo+l)*k]
            assert db[0]==lo and db[-k]==lo+l-1
            self.g.write(self.a,db)
            if self.kind:self.g.write(self.K,T[lo*4:(lo+l)*4])
            self.launch(l)
        if f:assert not fp.read(1);fp.close()
        self.finish()
    def stream(self,lo=0,hi=total11,saving=True):
        assert self.m==12 and self.scaled and not self.kind and 0<=lo<hi<=total11
        assert ((N12+127)//128)*comb(12,6)*max(primes)<1<<64
        real=saving and lo==0 and hi==total11
        sig=digest();ck=DIR/'twelve.json';count=0
        if real and ck.exists():
            j=json.loads(ck.read_text())
            assert j['sig']==sig and j['modes']==[self.r,self.copies]
            lo=j['next'];count=j['count'];self.tm=j['gpu'];self.offset=j['bins']
        with open('expanded11.bin','rb')as f:
            while lo<hi:
                stop=min(hi,lo+(128 if not lo else 4096 if lo<32768 else 131072))
                check=True
                with subprocess.Popen(['./grow12','stream',str(lo),str(stop)],stdout=subprocess.PIPE)as p:
                    while True:
                        z=p.stdout.read(B*8)
                        if not z:break
                        n=self.expand(z,f,count,check);count+=n
                        self.launch(n);check=False
                    assert p.wait()==0
                lo=stop
                if real:
                    store(ck,json.dumps(dict(next=lo,count=count,gpu=self.tm,sig=sig,modes=[self.r,self.copies],bins=self.bins())))
                print('frontier12 parents',lo,hi,'records',count,'GPU',round(self.tm,3),'wall',round(time.perf_counter()-self.start,3),flush=True)
        if real:assert count==N12;self.finish()
        return count
def batch(g,m,kind,r,c=1):
    if all(path(m,kind,j).exists()for j in range(r,r+c)):return
    if m==12:
        task=Pass(g,m,kind,r,c,True)
        task.stream()
    else:
        task=Pass(g,m,kind,r,c,source(m,kind,r)[2]);task.sweep()
    release(g)
def get(m,k,r):
    a=[]
    for line in path(m,k,r).read_text().splitlines():
        i,w,x,*mods=map(int,line.split())
        assert i==len(a) and w==weights6()[i]and x>0
        assert [x*comb(m,6)*w%p for p in primes]==mods
        a.append(x)
    assert len(a)==318
    # The power sum is over *ideals* inducing H. The kernel enumerates
    # upsets, so use the H-dual row after dualizing the entire atlas.
    return a if k else [a[d] for d in small(6)[1::9]]
def combine(t,cut):
    assert 1<=cut<=t
    w=weights6();vals=[0]*318
    for j in range(1,t+1):
        a=get(6+j,1,t-j)if j<cut else get(6+t-j,0,j)
        mult=(-1)**(j-1)*comb(t,j)
        for h,x in enumerate(a):vals[h]+=mult*x
    assert vals[0]==D[t][6],(t,cut,vals[0],D[t][6])
    assert all(0<v<=vals[0]and v==vals[d]for v,d in zip(vals,small(6)[1::9]))
    assert sum(v*u for v,u in zip(vals,w))==readW('calc/low.tsv')[6,0,0,0,0,0,t]
    if t<12:
        old=read_table(6,t)
        assert old==vals,next((i,x,y)for i,(x,y)in enumerate(zip(old,vals))if x!=y)
    else:
        store(Path('K612.tsv'),''.join(f'6 12 {i} {w[i]} {x}\n'for i,x in enumerate(vals)))
    print('PASS inclusion-exclusion',6,t,'cut',cut,'matches',318 if t<12 else 'dual, antichain, total',flush=True)
def prove(g,t,cut):
    for j in range(1,t+1):
        if j<cut:batch(g,6+j,1,t-j)
        else:batch(g,6+t-j,0,j)
    combine(t,cut)
def main():
    g=GPU('NVIDIA');g.program(kit)
    for arg in sys.argv[1:]:
        if arg=='trial':
            for i,j in [(6,1),(7,2),(8,3),(9,4),(10,5),(11,6)]:prove(g,i,j)
        elif arg=='slices':
            for i,j in [(0,64),(10000000,10000128),(39000000,39000128)]:
                a=Pass(g,12,0,5,2,True);a.stream(i,j,False);release(g)
        elif arg=='large':
            batch(g,12,0,5,2)
            prove(g,11,5)
            assert get(11,1,6)==get(12,0,5)
            print('PASS two cuts on 318 cells of the streamed twelve-point catalog',flush=True)
        elif arg=='prep':
            for m in range(6,12):batch(g,m,0,18-m)
        elif arg=='final':prove(g,12,6)
        else:raise ValueError(arg)
    g.close()
if __name__=='__main__':main()
