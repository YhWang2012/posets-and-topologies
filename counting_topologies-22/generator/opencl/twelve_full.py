"""GPU stream over canonical additions to all 11-point parents; no stored 12-point table."""
from twelve_test import *
from collections import Counter
from math import comb
from itertools import combinations_with_replacement
from array import array
import json,hashlib,os
Z4=27720**2
NT=15
def extended():
    code=kernel()
    k=code.index('    for(uint ix=lane;ix<N*N;ix+=SZ)')
    code=code[:k]+r"""
    if(!lane){
        ulong u3=(ulong)N*N*N+6UL*N*e[full];
        for(uint j=0;j<N;j++){
            uint h=ids[j];uint r=f[h]+f[full^h];
            u3+=3UL*r*r;
        }
        tab[2*(cnt+pos)]=u3;
        tab[2*(cnt+pos)+1]=u3>>32;
    }
"""+code[k:]
    c=src.replace('uint bins[100]','uint bins[144]').replace('atlas+q*(m+1)','atlas+q*(m+3)+2')
    c=c.replace('read128(K+4*(du[pair*2]*n+q),p)','load64(K+2*((pair<2?n:0)+q),p)')
    c=c.replace('read128(K+4*(du[pair*2+1]*n+q),p)','load64(K+2*((pair<1?n:0)+q),p)')
    c=c.replace('((ulong)row[0]*a%p)*u%p','(((((ulong)row[-1]<<32)|row[0])%p)*a%p)*u%p')
    c=c.replace('total[t*m*m+i]=s%mod[t%5]','total[t*m*m+i]=(s+total[t*m*m+i])%mod[t%5]')
    code+='\ninline uint load64(__global const uint *a,uint p){return (((ulong)a[1]<<32)|a[0])%p;}\n'+c
    Path('twelve-full.cl').write_text(code)
    return code
class Combined(Run):
    def __init__(self,g):
        super().__init__(g)
        self.kt=g.reserve(B*16)
        self.mark=g.kernel('marked');self.end=g.kernel('totals')
        self.blocks=g.reserve(4*NT*144*(B//256))
        self.marked=array('I',[0])*(144*NT);self.acc=g.buffer(self.marked)
    def profiles(self,m,n):
        g=self.g
        g.run(self.profile,n,128,self.a,self.kt,self.ps,self.temp,self.wt,0,m,n)
        g.run(self.red,bins*5,128,self.temp,self.wt,self.ps,self.result,n)
        blocks=(n+255)//256
        g.run(self.mark,blocks*NT,256,self.ps,self.a,self.kt,self.ps,self.blocks,m,n,blocks)
        g.run(self.end,NT,256,self.ps,self.blocks,self.acc,m,blocks)
        self.gpu+=g.timings()
    def check_marks(self,m,scale):
        self.g.read(self.acc,self.marked)
        db={**readW('calc/low.tsv'),**readW('calc/solved.tsv')}
        eq=[];lines=[];tests=0
        assert M>m*P[20]
        for z,(d,u)in enumerate([(3,3),(3,4),(4,4)]):
            matrix={}
            for l in range(m):
                for r in range(m):
                    mods=[self.marked[(5*z+j)*m*m+l*m+r]*pow(scale,-1,p)%p for j,p in enumerate(primes)]
                    x=sum(h*v for h,v in zip(crt,mods))%M
                    matrix[l,r]=x
                    assert (x>0)==(l+r<m) and x<=m*P[m+d+u]
                    if l+r>=m or l>r:continue
                    den=comb(m,r)*comb(m-r,l)*(m-r-l)
                    a,left=divmod(x,den);assert not left
                    terms=[(key(m-1-l-r,i,d-i,l,j,u-j,r),comb(d,i)*comb(u,j))for i in range(d+1)for j in range(u+1)]
                    if all(k in db for k,v in terms):
                        assert sum(db[k]*v for k,v in terms)==a,(m,l,r,d,u)
                        tests+=1
                    else:
                        assert m+d+u==20
                        eq.append(terms+[(None,-a)])
                    lines.append((m,l,r,d,u,den,a,*mods))
            assert all(matrix[l,r]==matrix[r,l]for l,r in matrix)
            total,rem=divmod(sum(matrix.values()),m);assert not rem
            print('F',m,d,u,total,flush=True)
        print('PASS marks',m,len(lines),'known',tests,'relations',len(eq),flush=True)
        if m==12:
            Path('marks12.new').write_text(''.join(' '.join(map(str,x))+'\n'for x in lines))
            Path('equations-12.json').write_text(json.dumps(eq,separators=(',',':')))
    def run12(self,codehash,limit=total11):
        g=self.g;checkpoint=Path('stream12.json')
        state={'hash':codehash,'next':0,'count':0,'gpu':0.0}
        if limit==total11 and checkpoint.exists():
            state=json.loads(checkpoint.read_text())
            assert state['hash']==codehash and len(state['out'])==len(self.out) and len(state['mark'])==len(self.marked)
            self.gpu=state['gpu']
            g.write(self.result,array('I',state['out']));g.write(self.acc,array('I',state['mark']))
        count=state['count'];start=state['next'];mark=time.perf_counter()
        ceiling=json.loads(Path('calc/moments.json').read_text())
        with open('expanded11.bin','rb')as fp:
            while start<limit:
                step=64 if not start else 2048 if start<32768 else 16384
                stop=min(start+step,limit)
                check=True
                with subprocess.Popen(['./grow12','stream',str(start),str(stop)],stdout=subprocess.PIPE)as proc:
                    while True:
                        raw=proc.stdout.read(B*8)
                        if not raw:break
                        n=self.expand(raw,fp,count,check)
                        self.profiles(12,n)
                        if check:
                            z=array('I',[0])*(4*n);g.read(self.kt,z)
                            for i in range(n):
                                a=z[2*i]+(z[2*i+1]<<32);b=z[2*(n+i)]+(z[2*(n+i)+1]<<32)
                                assert 0<b<a<=ceiling[4][12] and b<=ceiling[3][12]
                                if not count and not i:assert a==ceiling[4][12] and b==ceiling[3][12]
                        check=False;count+=n
                    assert proc.wait()==0
                start=stop
                print('stream12 parent',start,limit,'children',count,'GPU',round(self.gpu,3),'wall',round(time.perf_counter()-mark,2),flush=True)
                if limit==total11:
                    g.read(self.result,self.out);g.read(self.acc,self.marked)
                    tmp=checkpoint.with_suffix('.next')
                    tmp.write_text(json.dumps(dict(hash=codehash,next=start,count=count,out=list(self.out),mark=list(self.marked),gpu=self.gpu)))
                    os.replace(tmp,checkpoint)
        if limit==total11:
            assert count==1226063686
            self.check_marks(12,Z4)
            self.collect(12,Z4)
            print('PASS stream12',count,flush=True)
if __name__=='__main__':
    code=extended()
    g=GPU('NVIDIA');g.program(code)
    for z in sys.argv[1:]:
        run=Combined(g);m,_,cap=z.partition(':');m=int(m)
        if m<12:
            run.check_small(m);run.check_marks(m,1)
        else:
            h=hashlib.sha256(code.encode()+Path('grow12.cpp').read_bytes()).hexdigest()
            run.run12(h,int(cap or total11))
        release(g)
    g.close()
