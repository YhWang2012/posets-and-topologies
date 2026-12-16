"""Refine F(m,d,u) by the number of vertices above/below the second pivot."""
from color_code import body
from band import *
from five_table import total11
from contextlib import ExitStack
import os
from pathlib import Path
assert __debug__
batch=131072
def blocks(m,start,stop):
    with ExitStack()as stk:
        def file(name,stride):
            h=stk.enter_context(open(name,'rb'));h.seek(4*stride*start);return h
        if m==11:
            A=file('expanded11.bin',14);D=file('K11345.bin',7);U=file('K116.bin',4)
        elif m==10:
            A=file('atlas10.bin',13);D=file('K10small.bin',6);U=file('K10.bin',6)
        else:
            a0=array('I',map(int,Path(f'atlas{m}.tsv').read_text().split()))
            D=file(f'K{m}345.bin',7)
            u0=array('I')
            for row in Path(f'mixed{m}6.out').read_text().splitlines():
                mm,t,i,w,x=map(int,row.split())
                assert mm==m and t==6 and 3*i==len(u0)and a0[(m+3)*i+2]==w
                u0.extend((x&0xffffffff,x>>32&0xffffffff,x>>64))
        for i in range(start,stop,batch):
            n=min(stop-i,batch)
            def load(ff,k):
                v=array('I');v.fromfile(ff,n*k);return v
            if m>=10:a=load(A,m+3)
            else:a=a0[i*(m+3):(i+n)*(m+3)]
            if m<11:a[1::m+3]=array('I',[0])*n
            assert a[0]==i and a[-(m+3)]==i+n-1
            z=array('I',[0])*(10*n)
            if m==10:
                x=load(D,6);y=load(U,6)
                assert x[::6]==y[::6]
                for j in range(5):
                    z[j::10]=x[j::6];z[5+j::10]=y[1+j::6]
            else:
                x=load(D,7)
                for j in range(7):z[j::10]=x[j::7]
                if m==11:
                    y=load(U,4);assert x[::7]==y[::4]
                    for j in range(3):z[7+j::10]=y[1+j::4]
                else:
                    for j in range(3):z[7+j::10]=u0[3*i+j:3*(i+n):3]
            yield i,n,a,z

def readmarks():
    rows={}
    for s in Path('marks12.in').read_text().splitlines()[1:]:
        m,l,r,d,u,den,y,*z=map(int,s.split())
        rows[m,l,r,d,u]=rows[m,r,l,d,u]=den*y
    return rows
def decode(m,d,u,whole,cap,bins,tag):
    mm=readmarks()
    cols=u+1 if whole else 1
    base={**readW('calc/low.tsv'),**readW('calc/solved.tsv')}
    rows=[];eq=[];known=0;full={};con=0
    assert M>m*P[m+d+u]
    scale=27720 if m==11 else 1
    for l in range(m):
        for r in range(m):
            total=0
            mul=comb(m,l)*comb(m-l,r)*(m-l-r)if l+r<m else 0
            for i in range(d+1):
                for j in range(cols):
                    off=(((l*m+r)*(d+1)+i)*cols+j)*5
                    mods=[bins[off+a]*pow(scale,-1,p)%p for a,p in enumerate(primes)]
                    x=sum(h*v for h,v in zip(crt,mods))%M
                    if l+r>cap:
                        assert not x
                        continue
                    den=mul*comb(d,i)*(comb(u,j)if whole else 1)
                    y,res=divmod(x,den)
                    assert not res and 0<x<=m*P[m+d+u],(m,d,u,l,r,i,j,x,den)
                    total+=x
                    def term(k):return key(m-1-l-r,i,d-i,r,k,u-k,l)
                    items=[(term(j),1)]if whole else [(term(k),comb(u,k))for k in range(u+1)]
                    if whole:assert full.setdefault(term(j),y)==y
                    if all(k in base for k,v in items):
                        z=sum(base[k]*v for k,v in items)
                        assert y==z,('mismatch',tag,l,r,i,j,y,z)
                        known+=1
                    else:
                        assert m+d+u==20
                        eq.append(items+[(None,-y)])
                    rows.append((m,d,u,int(whole),cap,l,r,i,j,den,y,*mods))
            if l+r<=cap:
                assert total==mm[m,l,r,d,u],(m,l,r,d,u,total,mm[m,l,r,d,u])
                con+=1
    print('PASS',tag,'sums',len(rows),'known',known,'new',len(eq),'totals',con,'unique direct',len(full),flush=True)
    if m+d+u==20:
        Path(f'{tag}-cells.in').write_text(''.join(' '.join(map(str,R))+'\n'for R in rows))
        if whole:
            tmp=Path(tag+'.new')
            tmp.write_text(''.join(' '.join(map(str,(*k,h)))+'\n'for k,h in sorted(full.items())))
            os.replace(tmp,f'direct-{tag}.tsv')
        else:
            tmp=Path(tag+'.new')
            tmp.write_text(json.dumps(eq,separators=(',',':')))
            os.replace(tmp,f'equations-{tag}.json')
def run(m,d,u,whole,cap,cut=0):
    assert m in (6,9,10,11) and m+d+u<=20 and cap<m
    assert not whole or u==5
    n={6:318,9:183231,10:2567284,11:total11}[m]
    tag='color%d%d%d%s%d'%(m,d,u,'x'if whole else 's',cap)
    if cut:n=min(n,cut)
    L=(d+1)*(u+1 if whole else 1)
    count=m*m*L*5
    assert n*m*max(primes)<1<<64
    code=body(d,u,whole)
    sha=hashlib.sha256(code.encode()).hexdigest()
    g=GPU('NVIDIA')
    try:g.program(code)
    except Exception:
        Path('err-color.cl').write_text(code)
        raise
    p=g.kernel('color')
    a=g.reserve(batch*4*(m+3));t=g.reserve(batch*40)
    ps=g.buffer(array('I',primes),True);err=g.buffer(array('I',[0]))
    check=array('I',[0])
    state=Path(tag+'.json');checkpoint=not cut and m>=10
    first=elapsed=0;bins=[0]*count
    if checkpoint and state.exists():
        rec=json.loads(state.read_text());assert rec['sha']==sha
        first=rec['next'];bins=rec['bins'];elapsed=rec['gpu']
    buf=array('I',[0])*(count*128*2);out=g.buffer(buf)
    def update(end):
        g.read(err,check)
        assert check[0]==0,('failed per-vertex K check',tag,check[0])
        g.read(out,buf)
        a64=memoryview(buf).cast('B').cast('Q')
        assert len(a64)==count*128
        v=[x+sum(a64[j*128:j*128+128])for j,x in enumerate(bins)]
        if checkpoint:
            tmp=state.with_suffix('.next')
            tmp.write_text(json.dumps(dict(sha=sha,next=end,bins=v,gpu=elapsed)))
            os.replace(tmp,state)
        return v
    start=time.perf_counter();res=bins
    for i,r,x,z in blocks(m,first,n):
        g.write(a,x);g.write(t,z)
        g.run(p,r,128,a,t,ps,out,err,m,cap)
        elapsed+=g.timings()
        if i==first or i+r==n or ((i-first)//batch+1)%8==0:
            res=update(i+r)
            print(tag,i+r,n,'GPU',round(elapsed,3),'wall',round(time.perf_counter()-start,3),flush=True)
    g.close()
    if not cut:decode(m,d,u,whole,cap,res,tag)
if __name__=='__main__':
    for s in sys.argv[1:]:
        m,d,u,x,cap,*k=map(int,s.split(','))
        run(m,d,u,bool(x),cap,*k)
