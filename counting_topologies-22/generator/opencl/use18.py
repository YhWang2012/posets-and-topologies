"""One extra label and a marked pair of extensions at total size 20."""
from use7 import *
from math import comb
from itertools import product

labels=[(1,0,0),(0,1,0),(0,0,0)]
def make1():
    code=make2().replace('CATS 847','CATS 363')
    t=code.index('        uint offset=(b*11+d)*7;')
    e=code.index('    }\n    barrier(CLK_LOCAL_MEM_FENCE);\n    for(uint j=lane;j<CATS',t)
    code=code[:t]+r"""
        uint offset=(b*11+d)*3;
        atom_add(&bins[offset],(ulong)f[a]);
        atom_add(&bins[offset+1],(ulong)f[c]);
        atom_add(&bins[offset+2],(ulong)1);
"""+code[e:]
    j=code.index('    for(uint ix=lane;ix<N*N;ix+=SZ)')
    code=code[:j]+r"""
    if(!lane)k2[pos+start]=N*N+2*e[full];
    """+code[j:]
    return code.replace('uint start,uint m,uint cnt){','uint start,uint m,uint cnt,__global uint *k2){')

def consume(m,t,name,saveit):
    begin=time.perf_counter()
    if m==10:
        db=array('I')
        with open('atlas10.bin','rb')as f:db.fromfile(f,13*2567284)
    else:db=array('I',map(int,Path(f'atlas{m}.tsv').read_text().split()))
    n=len(db)//(m+3)
    assert sum(db[2::m+3])==P[m]
    if saveit or (m,t)in [(10,7),(9,8),(8,9)]:
        T=array('I')
        with open(f'K{m}{t}.bin','rb')as f:T.fromfile(f,4*n);assert not f.read(1)
        vals=[x+(y<<32)+(z<<64) for x,y,z in zip(T[1::4],T[2::4],T[3::4])]
    else:
        T=array('I');vals=[]
        for s in Path(f'mixed{m}{t}.out').read_text().splitlines():
            a,u,i,w,x=map(int,s.split())
            assert (a,u,i,w)==(m,t,len(vals),db[i*(m+3)+2])
            T.extend((0,x&0xffffffff,x>>32&0xffffffff,x>>64));vals.append(x)
    assert len(T)==4*n and all(v==vals[db[(m+3)*i+1]]for i,v in enumerate(vals))
    target=readW('calc/low.tsv')[m,0,0,0,0,0,t]
    assert sum(v*w for v,w in zip(vals,db[2::m+3]))==target
    code=src.replace('atlas+q*(m+1)','atlas+q*(m+3)+2')
    code=code.replace('const uint* K,','const uint* K, __global const uint* S,')
    code=code.replace('read128(K+4*(du[pair*2]*n+q),p)','S[q]%p')
    code=code.replace('read128(K+4*(du[pair*2+1]*n+q),p)','read3(K+4*q,p)')
    code='inline uint read3(__global const uint *a,uint p){ulong v=(((ulong)a[3]<<32)|a[2])%p;return ((v<<32)|a[1])%p;}\n'+code
    g=GPU('NVIDIA');g.program(make1()+code)
    p,q=map(g.kernel,('profiles','sumBins'))
    bins=363;step=32768
    a=g.buffer(db,True);k=g.buffer(T,True);ps=g.buffer(array('I',primes),True)
    tmp=g.reserve(8*step*bins);wt=g.reserve(4*step*5)
    out=array('I',[0])*(bins*5);z=g.buffer(out)
    small=array('I',[0])*n;S=g.buffer(small)
    for i in range(0,n,step):
        r=min(n-i,step)
        g.run(p,r,128,a,k,ps,tmp,wt,i,m,r,S)
        g.run(q,5*bins,128,tmp,wt,ps,z,r)
    b=(n+127)//128
    blocks=g.reserve(4*m*m*5*b)
    mark=array('I',[0])*(m*m*5);zz=g.buffer(mark)
    g.run(g.kernel('marked'),5*b,128,ps,a,k,S,ps,blocks,m,n,b)
    g.run(g.kernel('totals'),5,128,ps,blocks,zz,m,b)
    tm=g.timings();g.read(z,out);g.read(zz,mark);g.read(S,small);g.close()
    assert sum(v*w for v,w in zip(small,db[2::m+3]))==readW('calc/low.tsv')[m,0,0,0,0,0,2]
    ref=sum(v*h*w for v,h,w in zip(vals,small,db[2::m+3]))
    comp=array('I')
    for h in range(5):
        for x,y in product(range(m+1),repeat=2):
            j=h*bins+3*(x*11+y)
            comp.extend(out[j:j+3])
    seen=aggregate(m,t,comp,labels,True,1)
    lower={**readW('calc/low.tsv'),**readW('calc/solved.tsv')}
    rows=[];eqs=[];matrix={};checks=0
    for l,r in product(range(m),repeat=2):
        mods=[mark[j*m*m+l*m+r]for j in range(5)]
        x=sum(h*v for h,v in zip(crt,mods))%M
        assert (x>0)==(l+r<m) and x<=m*P[m+2+t]
        matrix[l,r]=x
        if l+r>=m or l>r:continue
        den=comb(m,r)*comb(m-r,l)*(m-l-r)
        v,res=divmod(x,den);assert not res
        row=[(key(m-1-l-r,i,2-i,l,j,t-j,r),comb(2,i)*comb(t,j))for i in range(3)for j in range(t+1)]
        if all(k in lower for k,a0 in row):
            assert sum(lower[k]*a0 for k,a0 in row)==v
            checks+=1
        else:eqs.append(row+[(None,-v)])
        rows.append((m,l,r,2,t,den,v,*mods))
    assert all(matrix[l,r]==matrix[r,l]for l,r in matrix)
    assert sum(matrix.values())==m*ref
    print('PASS F',m,2,t,ref,'rows',len(rows),'known',checks,'new',len(eqs),'GPU',round(tm,3),'wall',round(time.perf_counter()-begin,3),flush=True)
    if saveit:
        Path(f'marks{m}{t}.new').write_text(''.join(' '.join(map(str,row))+'\n'for row in rows))
        Path(f'equations-{m}{t}.json').write_text(json.dumps(eqs,separators=(',',':')))
        save(name,comp,seen)
    else:assert not eqs
if __name__=='__main__':
    for x in sys.argv[1:]:
        m,t=map(int,x.split(','))
        consume(m,t,{(8,10):'eight10',(10,8):'ten8'}.get((m,t),''),m+t==18)
