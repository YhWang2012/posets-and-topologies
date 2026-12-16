"""Compute ten wheel numbers per pass using a one-vertex separating group."""
from twelve_test import Run,B,small
from twelve_code import decode
from band import GPU,Path,array,key,readW,M,P,primes,crt,hashlib,json,time,sys
from five_table import total11,release
from itertools import combinations_with_replacement as pairs
import os,subprocess
assert __debug__
code=decode+Path('path3.cl').read_text()
signature=hashlib.sha256(code.encode()+Path('grow12.cpp').read_bytes()).hexdigest()
def keylist(m):
    return [key(m,0,a,3-a,1,3-b,b) for a,b in pairs(range(4),2)]
def write_new(path,s):
    tmp=path.with_suffix('.next')
    tmp.write_text(s);os.replace(tmp,path)
class PathSum:
    expand=Run.expand
    def __init__(self,g):
        self.g=g
        self.read=g.kernel('decode');self.kernel=g.kernel('path3')
        self.a=g.reserve(60*B);self.p=g.reserve(56*B);self.w=g.reserve(8*B)
        self.ps=g.buffer(array('I',primes),True)
        self.host=array('I',[0])*(12*5*128*2)
        self.res=g.buffer(self.host)
        self.offset=[0]*60
        self.elapsed=0
    def launch(self,m,n):
        self.g.run(self.kernel,n,128,self.a,self.ps,self.res,m)
        self.elapsed+=self.g.timings()
    def bins(self):
        self.g.read(self.res,self.host)
        a=memoryview(self.host).cast('B').cast('Q')
        return [x+sum(a[i*128:(i+1)*128])for i,x in enumerate(self.offset)]
    def examine(self,m):
        scale=27720**max(0,m-10);out=self.bins()
        known={**readW('calc/low.tsv'),**readW('calc/solved.tsv')}
        assert M>P[m+7]
        checks=0;allvals={};log=[]
        for i in range(12):
            mods=[out[5*i+h]*pow(scale,-1,p)%p for h,p in enumerate(primes)]
            v=sum(h*t for h,t in zip(crt,mods))%M
            assert 0<v<=P[m+7] and all(v%p==z for p,z in zip(primes,mods))
            log.append([i,v,*mods])
            if i==10:assert v==P[m],(v,P[m])
            elif i==11:assert v==json.loads(Path('calc/moments.json').read_text())[m][1]
            else:
                k=keylist(m)[i]
                assert allvals.setdefault(k,v)==v
                if k in known:
                    assert known[k]==v,(k,v,known[k])
                    checks+=1
                else:assert m==12
        print('PASS path3',m,'mass and ideals',log[10][1],log[11][1],'known',checks,'of 10 unique orbits',len(allvals),'GPU',round(self.elapsed,3),flush=True)
        if m==12:
            write_new(Path('path3-mods.in'),''.join(' '.join(map(str,z))+'\n'for z in log))
            write_new(Path('direct-path3.tsv'),''.join(' '.join(map(str,(*k,y)))+'\n'for k,y in sorted(allvals.items())))
            print(Path('direct-path3.tsv').read_text(),flush=True)
    def control(self,m):
        if m<=10:
            db,ref=small(m);n=len(ref)
            for i in range(0,n,B):
                j=min(n,i+B)
                self.g.write(self.a,db[i*(m+3):j*(m+3)]);self.launch(m,j-i)
        else:
            assert m==11
            with open('expanded11.bin','rb')as f:
                for i in range(0,total11,B):
                    n=min(total11-i,B);buf=array('I');buf.fromfile(f,n*14)
                    assert buf[0]==i
                    self.g.write(self.a,buf);self.launch(11,n)
        self.examine(m)
    def stream(self,start=0,limit=total11):
        assert 0<=start<limit<=total11 and max(primes)*1226063686<1<<64
        save=start==0 and limit==total11
        state=Path('path3-run.json')
        count=0
        if save and state.is_file():
            saved=json.loads(state.read_text())
            assert saved['hash']==signature and len(saved['bins'])==60
            start=saved['next'];count=saved['count']
            self.offset=saved['bins'];self.elapsed=saved['gpu']
        begin=time.perf_counter()
        with open('expanded11.bin','rb')as f:
            while start<limit:
                stop=min(start+(64 if start==0 else 2048 if start<32768 else 32768),limit)
                check=True
                with subprocess.Popen(['./grow12','stream',str(start),str(stop)],stdout=subprocess.PIPE)as p:
                    while True:
                        raw=p.stdout.read(B*8)
                        if not raw:break
                        n=self.expand(raw,f,count,check)
                        self.launch(12,n);count+=n
                        check=False
                    assert p.wait()==0
                start=stop
                if save:
                    write_new(state,json.dumps(dict(hash=signature,next=start,count=count,bins=self.bins(),gpu=self.elapsed)))
                print('path3 parent',start,limit,'children',count,'GPU',round(self.elapsed,3),'wall',round(time.perf_counter()-begin,3),flush=True)
        if save:
            assert count==1226063686
            self.examine(12)
if __name__=='__main__':
    g=GPU('NVIDIA')
    g.program(code)
    for s in sys.argv[1:]:
        r=PathSum(g)
        m,*part=map(int,s.split(':'))
        if m<12:r.control(m)
        else:
            assert m==12
            r.stream(*part)
        release(g)
    g.close()
