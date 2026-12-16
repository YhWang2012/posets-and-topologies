"""Count 20 wheels separated by a single vertex, with 3 and 4 vertices on the arms."""
from band import GPU,Path,array,key,readW,M,P,primes,crt,hashlib,json,time,sys
from twelve_test import small
from five_table import total11,release
from cap_four import spec
import os
assert __debug__
B=2048
def build():
    s=Path('arm34.cl').read_text();p=spec()
    assert p['chain']==[(2,'(!(x&~y)?(4UL*bx*by):0UL)'),(3,'(!(x&~y)?(6UL*bx*by+6UL*by*ax):0UL)'),(4,'(!(x&~y)?(24UL*bx*by+24UL*by*ax+24UL*ax*ay):0UL)')]
    for k in ('none','one','both','star','all'):
        lines=[]
        for b,x in p[k]:
            if k in ('none','one','both'):
                # Even the 4-source case has <= 219*4 singleton choices,
                # and <= 219*6 doubletons (the actual doubleton count is smaller).
                import re
                size=sum(map(int,re.findall(r'([0-9]+)UL',x)))
                if size*2048**2 < 1<<32:x=x.replace('UL','U')
            if k=='both':lines.append(f'UPDATE(t,{b},({x}));')
            else:
                dst=k if k in ('none','one') else 'h'
                lines.append(f'{dst}[{b}]+={x};')
        s=s.replace(k.upper(),'\n'.join(lines))
    return s
def targets(m):return [key(m,0,a,3-a,1,b,4-b)for a in range(4)for b in range(5)]
def emit(path,z):
    tmp=Path(path+'.tmp');tmp.write_text(z);os.replace(tmp,path)
def run(g,proc,m,start=0,stop=None):
    full=m==11 and not start and stop is None
    data=g.reserve(56*B)
    scratch=g.reserve(2048*5*8*B)
    ps=g.buffer(array('I',primes),True)
    counts=array('I',[0])*(22*5*128*2);res=g.buffer(counts)
    old=[0]*110;elapsed=0
    ck=Path('arm34-state.json')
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
        g.run(proc,t,64,data,ps,res,scratch,m)
        elapsed+=g.timings()
        i+=t
        if i==end or (m==11 and (i<=1024 or i%8192==0 and i<=65536 or i%262144==0)):
            if full:emit(ck.name,json.dumps(dict(signature=signature,bins=bins(),next=i,elapsed=elapsed)))
            print('arm34',m,i,end,'GPU',round(elapsed,5),'wall',round(time.perf_counter()-t0,3),flush=True)
    if m==11:f.close()
    if m<11 or full:
        out=bins()
        known={**readW('calc/low.tsv'),**readW('calc/solved.tsv')}
        scale=27720 if m==11 else 1
        assert M>P[m+8]
        V={};hits=0;log=[]
        for i in range(22):
            raw=[out[i*5+j]%p for j,p in enumerate(primes)]
            vals=[a*pow(scale,-1,p)%p for a,p in zip(raw,primes)]
            v=sum(a*b for a,b in zip(vals,crt))%M
            assert 0<v<=P[m+8] and all(v%p==x for p,x in zip(primes,vals)),(m,i,v)
            if i==20:assert v==P[m]
            elif i==21:assert v==json.loads(Path('calc/moments.json').read_text())[m][1]
            else:
                k=targets(m)[i]
                assert V.setdefault(k,v)==v
                if k in known:assert known[k]==v,(m,i,k,v,known[k]);hits+=1
                else:assert m==11
            log.append([i,v,scale,*raw])
        print('PASS arm34',m,'checked',hits,'of 20 distinct',len(V),'mass',log[20][1],'ideals',log[21][1],flush=True)
        if full:
            emit('direct-arm34.tsv',''.join(' '.join(map(str,(*k,v)))+'\n'for k,v in sorted(V.items())))
            emit('arm34-mods.in',''.join(' '.join(map(str,t))+'\n'for t in log))
    release(g)
if __name__=='__main__':
    code=build()
    signature=hashlib.sha256(code.encode()+Path(__file__).read_bytes()).hexdigest()
    g=GPU('NVIDIA')
    try:g.program(code)
    except Exception:
        Path('err-arm34.cl').write_text(code); raise
    proc=g.kernel('arm34')
    for t in sys.argv[1:]:run(g,proc,*map(int,t.split(':')))
    g.close()
