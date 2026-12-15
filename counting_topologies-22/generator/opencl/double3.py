"""Two common sinks and two arms of size three, with no restriction on the center."""
from band import GPU,Path,array,key,readW,M,P,primes,crt,hashlib,json,time,sys
from twelve_test import small
from five_table import total11,release
import os
assert __debug__
B=1024
def build():return Path('double3.cl').read_text()
def targets(m):return [key(m,0,3-a,a,2,b,3-b)for a in range(4)for b in range(a,4)]
def emit(path,z):
    tmp=Path(path+'.tmp');tmp.write_text(z);os.replace(tmp,path)
def run(g,proc,m,start=0,stop=None):
    full=m==11 and not start and stop is None
    data=g.reserve(56*B)
    ps=g.buffer(array('I',primes),True)
    counts=array('I',[0])*(12*5*128*2);res=g.buffer(counts)
    old=[0]*60;elapsed=0
    ck=Path('double3-fixed-state.json')
    if full and ck.is_file():
        r=json.loads(ck.read_text())
        assert r['signature']==signature
        old=r['bins'];start=r['next'];elapsed=r['elapsed']
    def bins():
        g.read(res,counts)
        z=memoryview(counts).cast('B').cast('Q')
        return [k+sum(z[128*i:128*i+128])for i,k in enumerate(old)]
    if m==11:
        n=total11;f=open('expanded11.bin','rb');f.seek(56*start)
    else:
        db,_=small(m);n=len(db)//(m+3)
        assert not start and stop is None
    t0=time.perf_counter()
    end=n if stop is None else stop
    assert 0<=start<=end<=n and n*max(primes)<1<<64
    i=start
    while i<end:
        t=min(B if m<11 or i>=16384 else 128 if i<1024 else 512,end-i)
        if m==11:
            buf=array('I');buf.fromfile(f,14*t);assert buf[0]==i
        else:buf=db[i*(m+3):(i+t)*(m+3)]
        g.write(data,buf)
        parts=64 if m==11 and i<128 else 8 if m==11 and i<8192 else 1
        g.run(proc,t*parts,128,data,ps,res,m,parts)
        elapsed+=g.timings()
        i+=t
        if i==end or (m==11 and (i<=1024 or i%8192==0 and i<=65536 or i%262144==0)):
            if full:emit(ck.name,json.dumps(dict(signature=signature,bins=bins(),next=i,elapsed=elapsed)))
            print('double3',m,i,end,'GPU',round(elapsed,5),'wall',round(time.perf_counter()-t0,3),flush=True)
    if m==11:f.close()
    if m<11 or full:
        out=bins()
        known={**readW('calc/low.tsv'),**readW('calc/solved.tsv')}
        scale=27720 if m==11 else 1
        assert M>P[m+8]
        V={};hits=0;log=[]
        for i in range(12):
            raw=[out[i*5+j]%p for j,p in enumerate(primes)]
            vals=[a*pow(scale,-1,p)%p for a,p in zip(raw,primes)]
            v=sum(a*b for a,b in zip(vals,crt))%M
            assert 0<v<=P[m+8] and all(v%p==x for p,x in zip(primes,vals)),(m,i,v)
            if i==10:assert v==P[m]
            elif i==11:assert v==json.loads(Path('calc/moments.json').read_text())[m][1]
            else:
                k=targets(m)[i]
                assert V.setdefault(k,v)==v
                if k in known:assert known[k]==v,(m,i,k,v,known[k]);hits+=1
                else:assert m==11
            log.append([i,v,scale,*raw])
        print('PASS double3',m,'checked',hits,'of 10 distinct',len(V),'mass',log[10][1],'ideals',log[11][1],flush=True)
        if full:
            emit('direct-double3.tsv',''.join(' '.join(map(str,(*k,v)))+'\n'for k,v in sorted(V.items())))
            emit('double3-mods.in',''.join(' '.join(map(str,t))+'\n'for t in log))
    release(g)
if __name__=='__main__':
    code=build()
    signature=hashlib.sha256(code.encode()+Path(__file__).read_bytes()).hexdigest()
    g=GPU('NVIDIA')
    try:g.program(code)
    except Exception:
        Path('err-double3.cl').write_text(code); raise
    proc=g.kernel('capped33')
    for t in sys.argv[1:]:run(g,proc,*map(int,t.split(':')))
    g.close()
