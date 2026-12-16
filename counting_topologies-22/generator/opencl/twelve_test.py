"""Validate the fused kernel using known counts. Exercise streamed decoding on a short interval."""
from twelve_code import kernel
from eleven import *
from five_table import release
import subprocess,struct
B=16384;bins=728
labels=bands+[(3,0,0)]
def small(m):
    if m==10:
        db=array('I');k=array('I')
        with open('atlas10.bin','rb')as f:db.fromfile(f,13*2567284)
        with open('K10small.bin','rb')as f:k.fromfile(f,6*2567284)
        ref=[x+(y<<32)for x,y in zip(k[3::6],k[4::6])]
    else:
        db=array('I',map(int,Path(f'atlas{m}.tsv').read_text().split()))
        ref=[]
        for row in Path(f'mixed{m}4.out').read_text().splitlines():
            mm,t,i,w,x=map(int,row.split())
            assert mm==m and t==4 and i==len(ref)and w==db[(m+3)*i+2]
            ref.append(x)
    n=len(ref);assert n*(m+3)==len(db)
    for i in range(n):db[i*(m+3)+1]=0
    return db,ref
class Run:
    def __init__(self,g):
        self.g=g
        self.read=g.kernel('decode');self.profile=g.kernel('profiles');self.red=g.kernel('sumBins')
        self.a=g.reserve(B*60);self.p=g.reserve(B*56);self.w=g.reserve(B*8);self.kt=g.reserve(8*B)
        self.ps=g.buffer(array('I',primes),True)
        self.temp=g.reserve(B*8*bins);self.wt=g.reserve(B*20)
        self.out=array('I',[0])*(bins*5);self.result=g.buffer(self.out)
        self.gpu=0
    def profiles(self,m,n):
        g=self.g
        g.run(self.profile,n,128,self.a,self.kt,self.ps,self.temp,self.wt,0,m,n)
        g.run(self.red,bins*5,128,self.temp,self.wt,self.ps,self.result,n)
        self.gpu+=g.timings()
    def check_small(self,m):
        db,ref=small(m);n=len(ref)
        for i in range(0,n,B):
            r=min(B,n-i);self.g.write(self.a,db[i*(m+3):(i+r)*(m+3)])
            self.profiles(m,r)
            buf=array('I',[0])*(r*2)
            self.g.read(self.kt,buf)
            for q in range(r):assert buf[2*q]+(buf[2*q+1]<<32)==ref[i+q]
        print('PASS K4',m,n,'GPU',round(self.gpu,4),flush=True)
        self.collect(m,1)
    def expand(self,raw,f,base,check):
        n=len(raw)//8
        assert 1<=n<=B and len(raw)==n*8
        buf=array('I');buf.frombytes(raw)
        start=buf[0]&0x3ffffff;stop=(buf[-2]&0x3ffffff)+1
        assert start<stop<=total11 and stop-start<=n
        f.seek(56*start)
        parent=array('I');parent.fromfile(f,(stop-start)*14)
        assert parent[0]==start and parent[-14]==stop-1
        self.g.write(self.p,parent);self.g.write(self.w,buf)
        self.g.run(self.read,(n+127)//128,128,self.p,self.w,self.a,start,n,base)
        if check:
            rows=array('I',[0])*(15*n);self.g.read(self.a,rows)
            for i,(v,)in enumerate(struct.iter_unpack('<Q',raw)):
                ix=v&0x3ffffff;j=(ix-start)*14
                wt=((parent[j+1]<<32)|parent[j+2])*(v>>37)*12
                child=(v>>26)&2047;z=15*i
                assert (rows[z],rows[z+1]<<32|rows[z+2],rows[z+14])==(base+i,wt,child)
                assert rows[z+3:z+14]==parent[j+3:j+14]
                for a in range(11):assert not(child>>a&1 and rows[z+3+a]&~child)
        return n
    def check12(self,start,stop):
        g=self.g
        count=0;wall=time.perf_counter()
        ideal=json.loads(Path('calc/moments.json').read_text())[4][12]
        assert ideal<1<<64
        with open('expanded11.bin','rb')as f,subprocess.Popen(['./grow12','stream',str(start),str(stop)],stdout=subprocess.PIPE)as process:
            while True:
                raw=process.stdout.read(B*8)
                if not raw:break
                n=self.expand(raw,f,count,True)
                self.profiles(12,n)
                result=array('I',[0])*(2*n);g.read(self.kt,result)
                assert all(0<(u+(v<<32))<=ideal for u,v in zip(result[::2],result[1::2]))
                if not count and not start:assert result[0]+(result[1]<<32)==ideal
                count+=n
            assert process.wait()==0
        print('PASS decode',start,stop,'count',count,'GPU',round(self.gpu,4),'wall',round(time.perf_counter()-wall,3),flush=True)
    def collect(self,m,den):
        self.g.read(self.result,self.out)
        short=array('I')
        for t in range(5):
            for b in range(m+1):
                for d in range(m+1):
                    if b+d<=m:
                        j=t*bins+(b*13-b*(b-1)//2+d)*8
                        short.extend(self.out[j:j+8])
                    else:short.extend([0]*8)
        seen=aggregate(m,4,short,labels,True,den)
        if m==12:save('twelve4',short,seen)
