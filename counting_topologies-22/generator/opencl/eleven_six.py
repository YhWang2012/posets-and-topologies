"""K_Q(6) for the weighted eleven-point catalog, with 96-bit GPU accumulation."""
from seven_origins import classify
from seven_code import arg,form,cond,addmon,common
from collections import Counter
from ocl import *
from five_table import total11,release
from band import readW
import hashlib,json,struct
def factor(pol):
    if len(pol)==1:
        (t,v),=pol.items()
        return '*'.join([str(v)+'UL',*t])
    counts=Counter(a for t in pol for a in set(t))
    f=max(counts,key=lambda a:(counts[a],a))
    p=Counter();q=Counter()
    for t,v in pol.items():
        if f in t:
            z=list(t);z.remove(f);p[tuple(z)]+=v
        else:q[t]+=v
    s=f+'*('+factor(p)+')'
    return s+'+'+factor(q) if q else s
def code6():
    groups=classify(6)
    assert sum(sum(t.values())for t in groups.values())==130023
    turns={2:[],3:[]}
    for (k,m,r),terms in sorted(groups.items()):
        pol=Counter()
        for term,w in terms.items():addmon(pol,[form(*a)for a in term],w)
        turns[k].append('if('+cond(r)+') partial+='+factor(pol)+';')
    main=r"""
    for(uint j=first+lane;j<end;j+=SIZE){
        uint x=ids[j/N],y=ids[j%N];
        ulong partial=0;
        HH
        for(uint i=0;i<N;i++){
            uint z=ids[i];
            HHH
        }
        ADD(partial);
    }
"""
    main=main.replace('HHH','\n'.join(turns[3])).replace('HH','\n'.join(turns[2]))
    code=common.replace('KNAME','six').replace('BODY',main).replace('[1024]','[2048]').replace('lane*8,en=min(st+8','lane*16,en=min(st+16')
    Path('eleven-six.cl').write_text(code)
    return code
def invoke(A,S,g,proc,m):
    jobs=array('I')
    for i,n in enumerate(S):
        assert m<n<=2048
        nn=n*n
        d=nn if n<=184 else 32768 if n<=320 else 16384 if n<=480 else 8192 if n<=800 else 4096
        for lo in range(0,nn,d):jobs.extend((i,lo,min(nn,lo+d)))
    a=g.buffer(A,True);b=g.buffer(jobs,True)
    out=array('I',[0])*(4*(len(jobs)//3));r=g.buffer(out);elapsed=0
    for j in range(0,len(jobs)//3,16384):
        q=min(len(jobs)//3-j,16384)
        g.run(proc,q,128,a,b,r,m,j)
        elapsed+=g.timings()
    g.read(r,out);release(g)
    ans=[0]*len(S)
    for t,i in enumerate(jobs[::3]):
        assert out[4*t]==S[i]
        ans[i]+=out[4*t+1]+(out[4*t+2]<<32)+(out[4*t+3]<<64)
    return ans,elapsed
def test(g,proc,m):
    if m==10:
        A=array('I');T=array('I')
        with open('atlas10.bin','rb')as f:A.fromfile(f,13*65536)
        with open('K10.bin','rb')as f:T.fromfile(f,6*65536)
        S=T[::6];expected=[a+(b<<32)+(c<<64)for a,b,c in zip(T[3::6],T[4::6],T[5::6])]
    else:
        A=array('I',map(int,Path(f'atlas{m}.tsv').read_text().split()))
        S=array('I');expected=[]
        for s in Path(f'mixed{m}6.out').read_text().splitlines():
            a,b,i,w,v=map(int,s.split())
            assert m==a and b==6 and i==len(S) and A[i*(m+3)+2]==w
            expected.append(v)
            ideal=[0]
            for h in range(m):ideal.extend([j+(1<<h)for j in ideal if not A[(m+3)*i+3+h]&~j])
            S.append(len(ideal))
        assert len(A)==len(S)*(m+3)
    ans,tm=invoke(A,S,g,proc,m)
    assert ans==expected,next((i,x,y)for i,(x,y)in enumerate(zip(ans,expected))if x!=y)
    print('PASS',m,len(S),'K6 values','GPU',round(tm,4),flush=True)
def run(g,proc,digest,cut=0):
    antichain=json.loads(Path('calc/moments.json').read_text())[6][11]
    expected=readW('calc/low.tsv')[11,0,0,0,0,0,6]
    assert antichain<1<<96
    checkpoint=Path('eleven6-state.json')
    dest=Path('K116.part')
    count=min(total11,cut)if cut else total11
    start=0;mass=0;gpu=0.;wall=time.perf_counter()
    if not cut and checkpoint.exists():
        state=json.loads(checkpoint.read_text())
        assert state['hash']==digest
        start=state['next'];mass=state['sum'];gpu=state['gpu']
        assert dest.stat().st_size>=16*start
    dst=None
    if not cut:
        dst=dest.open('r+b' if start else 'wb')
        dst.seek(start*16)
    with open('expanded11.bin','rb')as atlas,open('K11345.bin','rb')as small:
        atlas.seek(56*start);small.seek(28*start)
        block=65536
        for lo in range(start,count,block):
            n=min(block,count-lo);A=array('I');T=array('I')
            A.fromfile(atlas,14*n);T.fromfile(small,7*n)
            S=T[::7]
            assert A[0]==lo and A[-14]==lo+n-1
            ans,sec=invoke(A,S,g,proc,11);gpu+=sec
            if not lo:assert ans[0]==antichain,(ans[0],antichain)
            buf=array('I')
            for i,x in enumerate(ans):
                assert 0<x<=antichain
                mass+=((A[14*i+1]<<32)|A[14*i+2])*x
                buf.extend((S[i],x&0xffffffff,x>>32&0xffffffff,x>>64))
            if dst:
                buf.tofile(dst);dst.flush()
                q=checkpoint.with_suffix('.next')
                q.write_text(json.dumps({'hash':digest,'next':lo+n,'sum':mass,'gpu':gpu}))
                os.replace(q,checkpoint)
            if (lo-start)%(block*8)==0 or lo+n==count:
                print('m 11',lo+n,count,'GPU',round(gpu,3),'wall',round(time.perf_counter()-wall,2),flush=True)
    if dst:
        dst.close()
        assert mass==expected*27720 and dest.stat().st_size==16*total11,(mass,expected)
        os.replace(dest,'K116.bin')
        print('PASS 11 K6 weighted sum',expected,'antichain',antichain,flush=True)
if __name__=='__main__':
    code=code6()
    g=GPU('NVIDIA');g.program(code);proc=g.kernel('six')
    for arg in sys.argv[1:]:
        m,_,cut=arg.partition(':')
        if int(m)<11:test(g,proc,int(m))
        else:run(g,proc,hashlib.sha256(code.encode()).hexdigest(),int(cut or 0))
    g.close()
