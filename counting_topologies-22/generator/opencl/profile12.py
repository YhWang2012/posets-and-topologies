"""Count selected joint profiles at a marked vertex for the 12-point catalog."""
from twelve_test import Run,B,small
from twelve_code import decode
from band import comb,GPU,Path,array,key,readW,M,P,primes,crt,hashlib,json,time,sys
from five_table import total11,release
from itertools import combinations_with_replacement as pairs
import os,subprocess
assert __debug__

from profile12_code import generate,choices
def marked():
    rows={}
    for f in ('marks12.in','marks125.new'):
        for s in Path(f).read_text().splitlines():
            v=list(map(int,s.split()))
            if len(v)==5:continue
            m,l,r,d,u,den,y,*z=v
            rows[m,l,r,d,u]=rows[m,r,l,d,u]=den*y
    return rows
def configure(t):
    global code,signature,tag
    code=generate(t)
    signature=hashlib.sha256(code.encode()+Path('grow12.cpp').read_bytes()).hexdigest()
    tag=f'prof12{8-t}{t}'
def write_new(path,s):
    tmp=path.with_suffix('.next')
    tmp.write_text(s);os.replace(tmp,path)
class PathSum:
    expand=Run.expand
    def __init__(self,g,t):
        self.t=t
        self.count=(len(choices[t])*(t+1)*(9-t)+1)*5
        self.g=g
        self.read=g.kernel('decode');self.kernel=g.kernel('prof')
        self.a=g.reserve(60*B);self.p=g.reserve(56*B);self.w=g.reserve(8*B)
        self.ps=g.buffer(array('I',primes),True)
        self.host=array('I',[0])*(self.count*32*2)
        self.res=g.buffer(self.host)
        self.offset=[0]*self.count
        self.elapsed=0
    def launch(self,m,n):
        self.g.run(self.kernel,n,128,self.a,self.ps,self.res,m)
        self.elapsed+=self.g.timings()
    def bins(self):
        self.g.read(self.res,self.host)
        a=memoryview(self.host).cast('B').cast('Q')
        return [x+sum(a[i*32:(i+1)*32])for i,x in enumerate(self.offset)]

    def examine(self,m):
        scale=27720**max(0,m-10);out=self.bins()
        known={**readW('calc/low.tsv'),**readW('calc/solved.tsv')}
        assert M>m*P[m+8]
        d,t=8-self.t,self.t
        checks=0;allvals={};log=[];prior=marked()
        def reconstruct(h):
            mods=[out[h*5+j]*pow(scale,-1,p)%p for j,p in enumerate(primes)]
            v=sum(a*b for a,b in zip(crt,mods))%M
            assert 0<v<=m*P[m+8] and all(v%p==z for p,z in zip(primes,mods))
            return v,mods
        for l,r in choices[t]:
            total=0
            c=m-1-l-r
            for i in range(d+1):
                for j in range(t+1):
                    v,mods=reconstruct(len(log))
                    den=comb(m,l)*comb(m-l,r)*(c+1)*comb(d,i)*comb(t,j)
                    y,res=divmod(v,den)
                    assert res==0 and 0<y<=P[m+7]
                    k=key(c,i,d-i,r,j,t-j,l)
                    assert allvals.setdefault(k,y)==y
                    if k in known:
                        assert known[k]==y,(k,y,known[k])
                        checks+=1
                    else:assert m==12
                    log.append([m,d,t,1,4 if t==4 else 3,l,r,i,j,den,y,*mods])
                    total+=v
            if m==12 or (m,l,r,d,t)in prior:
                assert total==prior[m,l,r,d,t],(m,l,r,d,t,total,prior[m,l,r,d,t])
        assert (len(log)+1)*5==len(out)
        assert reconstruct(len(log))[0]==P[m]
        print('PASS',tag,'order',m,'profiles',len(log),'known',checks,'unique orbits',len(allvals),'GPU',round(self.elapsed,3),flush=True)
        if m==12:
            write_new(Path(tag+'-cells.in'),''.join(' '.join(map(str,z))+'\n'for z in log))
            write_new(Path('direct-'+tag+'.tsv'),''.join(' '.join(map(str,(*k,y)))+'\n'for k,y in sorted(allvals.items())))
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
        state=Path(tag+'-run.json')
        count=0
        if save and state.is_file():
            saved=json.loads(state.read_text())
            assert saved['hash']==signature and len(saved['bins'])==self.count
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
                print(tag,'parent',start,limit,'children',count,'GPU',round(self.elapsed,3),'wall',round(time.perf_counter()-begin,3),flush=True)
        if save:
            assert count==1226063686
            self.examine(12)
if __name__=='__main__':
    t=int(sys.argv[1]);configure(t)
    assert json.loads(Path('calc/moments.json').read_text())[t][12]<1<<64
    g=GPU('NVIDIA')
    g.program(code)
    for s in sys.argv[2:]:
        r=PathSum(g,t)
        m,*part=map(int,s.split(':'))
        if m<12:r.control(m)
        else:
            assert m==12
            r.stream(*part)
        release(g)
    g.close()
