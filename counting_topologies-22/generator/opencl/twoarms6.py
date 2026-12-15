"""Two independent six-vertex arms. Evaluate seven different source sizes in one pass."""
from seven_origins import classify
from seven_code import form,cond,common
from seven import data_for
from band import key,readW
from collections import Counter
from math import comb
from ocl import GPU,array,Path
from trans810 import load_ref
import time,sys
assert __debug__

def coeff(s,rel,T,w):
    pos=list(rel)
    for h,(L,U) in enumerate(T,s):
        pos.extend((i,h) for i in range(s) if L>>i&1)
        pos.extend((h,i) for i in range(s) if U>>i&1)
    cnt=Counter(bin(u).count('1') for u in range(64) if all(not(u>>j&1)or(u>>i&1)for i,j in pos))
    a=[divmod(w*cnt[b],comb(6,b))for b in range(7)]
    assert all(not r for v,r in a)
    return [v for v,r in a]
def make():
    G=classify(6)
    assert sum(len(t) for t in G.values())==318
    assert 130023*128**6<1<<64
    mass=[0]*7
    lines={2:[],3:[]}
    for (s,k,E),terms in sorted(G.items()):
        assert s in (2,3) and k==0
        text=lines[s];text.append('if('+cond(E)+'){')
        for t,w in sorted(terms.items()):
            co=coeff(s,E,t,w)
            text.append('{ ulong p=1UL*'+'*'.join(form(*a)for a in t)+';')
            for i,z in enumerate(co):
                mass[i]+=z
                if i>0 and i<6:text.append('a[%d]+=p*%dUL;'%(i,z))
            text.append('a[0]+=p*%dUL;}'%w)
        text.append('}')
    assert mass==mass[::-1] and mass[0]==130023
    print('six-point orders with given lower block',mass,flush=True)
    body=r"""
    ulong a[6]={0};
    for(uint j=lane;j<N*N;j+=SIZE) {
        uint x=ids[j/N],y=ids[j%N];
        PAIR
        for(uint k=0;k<N;k++) {
            uint z=ids[k];
            TRIPLE
        }
    }
    __local ulong red[6*SIZE];
    for(uint h=0;h<6;h++)red[h*SIZE+lane]=a[h];
    for(uint d=SIZE/2;d;d>>=1) {
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<d)for(uint h=0;h<6;h++)red[h*SIZE+lane]+=red[h*SIZE+lane+d];
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    if(lane<6)out[id*6+lane]=red[lane*SIZE];
    """
    code=common[:common.index('    ulong wide=0;')].replace('KNAME','arm6').replace('__global uint *out','__global ulong *out')
    return code+body.replace('PAIR','\n'.join(lines[2])).replace('TRIPLE','\n'.join(lines[3]))+'}\n'
def run(c,g,k,dest):
    org,sz=data_for(c);n=len(sz)
    assert max(sz)==(1<<c)<=128
    jobs=array('I',(x for i in range(n) for x in (i,0,sz[i]*sz[i])))
    out=array('I',[0])*(12*n)
    destbuf=g.buffer(out)
    g.run(k,n,128,g.buffer(org,True),g.buffer(jobs,True),destbuf,c,0)
    dt=g.timings()
    g.read(destbuf,out)
    a=memoryview(out).cast('B').cast('Q')
    rows=[list(a[6*i:6*i+6])+[a[6*i]]for i in range(n)]
    weights=org[2::c+3];dual=org[1::c+3]
    assert all(row==rows[dual[i]][::-1]and min(row)>0 and max(row)==row[0]for i,row in enumerate(rows))
    if c>=6:assert [v[0]for v in rows]==load_ref(c,6)
    ref={**readW(str(dest/'low.tsv')),**readW(str(dest/'solved.tsv'))}
    W={};missing={};hits=0
    for b in range(7):
        for d in range(7):
            kk=key(c,0,6-b,b,0,d,6-d)
            t=sum(w*v[b]*v[d]for w,v in zip(weights,rows))
            assert W.setdefault(kk,t)==t
            if kk in ref:
                assert ref[kk]==t,(kk,t,ref[kk])
                hits+=1
            else:missing[kk]=t
    print('PASS center',c,'sources',n,'cells',49,'known',hits,'orbits',len(W),'missing',len(missing),'GPU seconds',round(dt,4),flush=True)
    assert not missing or c==7
    if c==7:
        print('outside prior table',missing,flush=True)
        Path('twoarms6.in').write_text(''.join(' '.join(map(str,[i,dual[i],weights[i],*r]))+'\n'for i,r in enumerate(rows)))
        Path('direct-twoarms6.tsv').write_text(''.join(' '.join(map(str,[*u,v]))+'\n'for u,v in sorted(W.items())))
if __name__=='__main__':
    g=GPU('NVIDIA')
    g.program(make())
    k=g.kernel('arm6')
    for c in [5,6,7]:run(c,g,k,Path(sys.argv[1])/'calc')
    g.close()
