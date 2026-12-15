"""Turn both extension vectors into marked constraints and direct wheel orbits."""
from use18 import *
import struct
assert __debug__ and sys.byteorder=='little'
count11=46749427
names={(m,18-m):'cutlow'+str(m) for m in (6,7,8,9,10)}
def kernel():
    p=make1().replace('CATS 363','CATS 432').replace('b*11+d','b*12+d')
    p=p.replace('ids[1024],f[1024],e[1024],n','ids[2048],f[2048],n').replace('valid[1024]','valid[2048]')
    a=p.index('        ulong k=')
    b=p.index('        wt[',a)
    p=p[:a]+'        ulong k=read128(v,p);\n'+p[b:]
    # e[full] is the only interval count that is needed.
    a=p.index('    for(uint j=lane;j<N;j+=SZ)')
    b=p.index('    for(uint ix=lane;ix<N*N;ix+=SZ)',a)
    p=p[:a]+r"""
    if(!lane){
        uint e=0;
        for(uint j=0;j<N;j++)e+=f[ids[j]];
        k2[pos+start]=N*N+2*e;
    }
    """+p[b:]
    h=src.replace('atlas+q*(m+1)','atlas+q*(m+3)+2').replace('bins[100]','bins[121]')
    h=h.replace('const uint* K,','const uint* K, __global const uint* S,')
    h=h.replace('read128(K+4*(du[pair*2]*n+q),p)','S[q]%p')
    h=h.replace('read128(K+4*(du[pair*2+1]*n+q),p)','read128(K+4*q,p)')
    h=h.replace('total[t*m*m+i]=s%mod[t%5];','total[t*m*m+i]=(s+total[t*m*m+i])%mod[t%5];')
    assert 'read128(v,p)'in p and 'du[pair'not in h and 'e[full]' not in p and '432'in p
    return h+p

def chunks(m,t,step):
    if m>=10:
        n=count11 if m==11 else 2567284
        fb=open(f'atlas{m}.bin','rb')
        if (m,t) in names:
            base=array('I')
            base.fromfile(fb,n*(m+3))
            assert not fb.read(1)
            fb.seek(0)
    else:
        base=array('I',map(int,Path(f'atlas{m}.tsv').read_text().split()))
        n=len(base)//(m+3)
    binary=(m,t) in [(11,7),(10,7),(9,8),(8,9),(10,8),(8,10)]
    if (m,t)in names:binary=False
    if binary:
        fp=open(f'K{m}{t}.bin','rb')
    else:
        vals=[];V=array('I')
        f=f'cut19/complete{m}_{t}.out'if (m,t)in names else f'mixed{m}{t}.out'
        for s in open(f):
            a,b,i,w,x=map(int,s.split())
            assert (a,b,i,w)==(m,t,len(vals),base[(m+3)*i+2]) and 0<x<1<<128
            vals.append(x)
            V.extend((x>>(32*j))&0xffffffff for j in range(4))
        assert len(vals)==n and all(vals[i]==vals[base[(m+3)*i+1]] for i in range(n))
    for lo in range(0,n,step):
        r=min(step,n-lo)
        if m>=10:
            db=array('I');db.fromfile(fb,r*(m+3))
        else:db=base[(m+3)*lo:(m+3)*(lo+r)]
        assert db[0]==lo and db[-m-3]==lo+r-1
        if binary:
            data=array('I');data.fromfile(fp,r*4)
            T=array('I',[0])*(4*r)
            for h in range(3):T[h::4]=data[h+1::4]
        else:T=V[4*lo:4*(lo+r)]
        yield lo,n,db,T
    if binary:assert not fp.read(1);fp.close()
    if m>=10:assert not fb.read(1);fb.close()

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
        Path(f'cutlow{m}.new').write_text(''.join(' '.join(map(str,row))+'\n' for row in rows))
        Path(f'equations-cutlow{m}.json').write_text(json.dumps(eqs,separators=(',',':')))
        save(names[m,t],comp,seen)
    else:assert not eqs

def run(m,t):
    begin=time.perf_counter()
    step=65536
    bins=432
    g=GPU('NVIDIA');g.program(kernel())
    p,q,e,tot=map(g.kernel,('profiles','sumBins','marked','totals'))
    a=g.reserve(step*(m+3)*4);k=g.reserve(step*16);ps=g.buffer(array('I',primes),True)
    tmp=g.reserve(8*step*bins);wt=g.reserve(4*step*5)
    out=array('I',[0])*(bins*5);z=g.buffer(out)
    S=g.reserve(step*4)
    blocks=g.reserve(4*m*m*5*((step+127)//128))
    mark=array('I',[0])*(m*m*5);zz=g.buffer(mark)
    sumW=sumK=sumS=ref=0
    tm=0
    for lo,n,db,T in chunks(m,t,step):
        r=len(T)//4;b=(r+127)//128
        g.write(a,db);g.write(k,T)
        g.run(p,r,128,a,k,ps,tmp,wt,0,m,r,S)
        g.run(q,5*bins,128,tmp,wt,ps,z,r)
        g.run(e,5*b,128,ps,a,k,S,ps,blocks,m,r,b)
        g.run(tot,5,128,ps,blocks,zz,m,b)
        tm+=g.timings()
        small=array('I',[0])*r;g.read(S,small)
        for (x,y,u,v),h,w in zip(struct.iter_unpack('<IIII',T),small,db[2::m+3]):
            val=x+(y<<32)+(u<<64)+(v<<96)
            sumW+=w;sumK+=w*val;sumS+=w*h;ref+=w*val*h
        if lo==0 or (lo+r)%(step*64)==0 or lo+r==n:
            print('reduce',m,t,lo+r,n,'GPU',round(tm,2),'wall',round(time.perf_counter()-begin,2),flush=True)
    g.read(z,out);g.read(zz,mark);g.close()
    low=readW('calc/low.tsv')
    assert sumW==P[m] and sumS==low[m,0,0,0,0,0,2] and sumK==low[m,0,0,0,0,0,t]
    comp=array('I')
    for h in range(5):
        for x,y in product(range(m+1),repeat=2):
            j=h*bins+3*(x*12+y)
            comp.extend(out[j:j+3])
    summarize(m,t,comp,mark,ref,tm,time.perf_counter()-begin,(m,t)in names)
if __name__=='__main__':
    for s in sys.argv[1:]:run(*map(int,s.split(',')))
