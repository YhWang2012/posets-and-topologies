"""Two- and three-point moments of the next atlas by marking a maximal element."""
from twelve_test import Run,B,small
from twelve_code import decode
from band import GPU,Path,array,key,readW,M,P,primes,crt,hashlib,json,time,sys
from five_table import total11,release
from itertools import combinations_with_replacement as pairs
import os,subprocess
assert __debug__
from five_table import classify
from math import comb
def four():
    groups,cyc=classify(4);assert not cyc
    lines=[];mass=[0]*3
    for flag,terms in sorted(groups.items()):
        lines.append('if(sub){' if flag else '{')
        for T,w in sorted(terms.items()):
            edges=[(0,1)]if flag else []
            ways=[]
            for v,(a,b)in enumerate(T,2):
                edges += [(i,v)for i in range(2)if a>>i&1]
                edges += [(v,i)for i in range(2)if b>>i&1]
                ways.append('f['+['full','x','y','(x&y)'][b]+'&~'+['0U','x','y','(x|y)'][a]+']')
            counts=[0]*5
            for m in range(16):
                if all(not (m>>j&1) or m>>i&1 for i,j in edges):counts[bin(m).count('1')]+=1
            lines.append('{ uint prod='+'*'.join(ways)+';')
            for b in range(3):
                q,r=divmod(w*counts[b],comb(4,b));assert not r
                lines.append(f't{b}+=prod*{q}UL;')
                mass[b]+=q
            lines.append('}')
        lines.append('}')
    assert mass[0]==219
    return '\n'.join(lines)
code=decode+Path('lift13.cl').read_text().replace('FOUR',four())
signature=hashlib.sha256(code.encode()+Path('grow12.cpp').read_bytes()+Path(__file__).read_bytes()).hexdigest()
def keylist(m):
    z=[None]*3+[key(m+1,0,2,0,2,0,2),key(m+1,0,1,0,2,0,3)]
    z.extend(key(m+1,0,3-b,b,0,d,3-d)for b,d in pairs(range(3),2))
    z.append(key(m+1,0,0,0,0,0,3))
    z.extend(key(m,1,t,0,6-t-y,0,y)for t,y in pairs(range(1,4),2))
    z.extend(key(m,0,3-b,b,0,d,4-d)for b in range(3)for d in range(3))
    z.extend([key(m,0,2,0,2,0,3),None,None,key(m,0,0,0,0,1,3),key(m,0,0,0,0,1,3)])
    assert len(z)==32
    return z
def write_new(path,s):
    tmp=path.with_suffix('.next')
    tmp.write_text(s);os.replace(tmp,path)
class PathSum:
    expand=Run.expand
    def __init__(self,g):
        self.g=g
        self.read=g.kernel('decode');self.kernel=g.kernel('lift')
        self.a=g.reserve(60*B);self.p=g.reserve(56*B);self.w=g.reserve(8*B)
        self.ps=g.buffer(array('I',primes),True)
        self.host=array('I',[0])*(32*5*128*2)
        self.res=g.buffer(self.host)
        self.offset=[0]*160
        self.elapsed=0
    def launch(self,m,n):
        self.g.run(self.kernel,n,128,self.a,self.ps,self.res,m)
        self.elapsed+=self.g.timings()
    def bins(self):
        self.g.read(self.res,self.host)
        a=memoryview(self.host).cast('B').cast('Q')
        return [x+sum(a[i*128:(i+1)*128])for i,x in enumerate(self.offset)]
    def examine(self,m):
        known={**readW('calc/low.tsv'),**readW('calc/solved.tsv')}
        D=json.loads(Path('calc/moments.json').read_text())
        ref={0:P[m+1],1:D[m+1][1],2:D[m+1][6],28:P[m],29:D[m][1]}
        assert M>P[m+7]
        out=self.bins()
        vals={};log=[];hits=0
        for i,k in enumerate(keylist(m)):
            scale=27720**max(0,m-10)*(360360 if i<12 else 1)
            raw=[out[5*i+h]%p for h,p in enumerate(primes)]
            mods=[r*pow(scale,-1,p)%p for r,p in zip(raw,primes)]
            v=sum(h*t for h,t in zip(crt,mods))%M
            assert 0<v<=P[m+7] and all(v%p==z for p,z in zip(primes,mods)),(m,i,k,v)
            if k is None:assert v==ref[i],(m,i,v,ref[i])
            else:
                assert vals.setdefault(k,v)==v,(i,k,v,vals[k])
                if k in known:
                    assert known[k]==v,(m,i,k,known[k],v)
                    hits+=1
                else:assert m==12,(i,k)
            log.append([i,v,scale,*raw])
        assert log[30][1]==log[31][1]
        print('PASS lift',m,m+1,'known',hits,'of 27','distinct',len(vals),'mass',log[0][1],'N6',log[2][1],'GPU',round(self.elapsed,4),flush=True)
        if m==12:
            write_new(Path('lift13-mods.in'),''.join(' '.join(map(str,z))+'\n'for z in log))
            write_new(Path('direct-lift13.tsv'),''.join(' '.join(map(str,(*k,v)))+'\n'for k,v in sorted(vals.items())))
            print('lift first witness',log[3][1],flush=True)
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
        state=Path('lift13-run.json')
        count=0
        if save and state.is_file():
            saved=json.loads(state.read_text())
            assert saved['hash']==signature and len(saved['bins'])==160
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
                print('lift13 parent',start,limit,'children',count,'GPU',round(self.elapsed,3),'wall',round(time.perf_counter()-begin,3),flush=True)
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
