"""Form the 8-extension column by exact 96-bit summation over atlas8."""
from eight_code import make8
from seven import data_for
from ocl import *
from band import readW
from five_table import release
from collections import Counter
import json,hashlib,struct
def prepare():
    st=time.perf_counter()
    parts=make8()
    g=GPU('NVIDIA')
    procs=[]
    dig=hashlib.sha256()
    for ix,(name,code) in enumerate(parts):
        code=code.replace('uint id=base+get_group_id(0)','uint id=get_group_id(0)')
        needle='r[0]=N;r[1]=red[0];r[2]=red[0]>>32;r[3]=high[0];'
        assert needle in code
        code=code.replace(needle,r"""
        ulong value=red[0];uint carry=high[0];
        if(base){
            ulong old=((ulong)r[2]<<32)|r[1];
            value+=old;carry+=r[3]+(value<old);
        }
        r[0]=N;r[1]=value;r[2]=value>>32;r[3]=carry;
        """)
        dig.update(code.encode())
        try:g.program(code)
        except Exception:
            Path('err8.cl').write_text(code)
            raise
        procs.append((name,g.kernel(name)))
        if ix+1<len(parts):ok(fun('ReleaseProgram',I,P)(g.pr))
        if ix%10==0:print('compiled',ix+1,'/',len(parts),'seconds',round(time.perf_counter()-st,2),flush=True)
    print('all compiled',round(time.perf_counter()-st,2),dig.hexdigest(),flush=True)
    return g,procs,dig.hexdigest()
def length(n):
    return n*n if n<=65 else 2048 if n<=100 else 1024 if n<=140 else 512 if n<=200 else 256 if n<=320 else 128
def run(g,procs,digest,m,cut):
    t0=time.perf_counter()
    db,sizes=data_for(m)
    ids=array('I',(i for i in range(len(sizes))if i<=db[(m+3)*i+1]))
    if cut:ids=ids[:cut]
    print('size',m,len(sizes),'dual orbits',len(ids),flush=True)
    assert m<=9
    known={}
    if m<=8:
        for r in Path(f'mixed{m}8.out').read_text().splitlines():
            mm,t,i,w,h=map(int,r.split())
            assert mm==m and t==8 and db[i*(m+3)+2]==w and i not in known
            known[i]=h
        assert len(known)==len(sizes)
    anti=json.loads(Path('calc/moments.json').read_text())[8][m]
    assert anti<1<<96
    values=[0]*len(sizes)
    a=g.buffer(db,True);batch=24576
    k=g.reserve(12*batch);z=g.reserve(16*batch)
    done=cursor=0;tm=Counter()
    state=Path('eight-state.json')
    fp=None;checkpoint=m==9 and not cut
    if checkpoint:
        if state.exists():
            rec=json.loads(state.read_text())
            assert rec['hash']==digest
            cursor=rec['next'];done=rec['jobs'];tm=Counter(rec['time'])
            with open('eight-part.bin','rb')as r:
                for qi in range(cursor):
                    i=ids[qi];j,x,y,v=struct.unpack('<IIII',r.read(16))
                    val=x+(y<<32)+(v<<64)
                    assert j==i and 0<val<=anti
                    values[i]=values[db[(m+3)*i+1]]=val
        fp=open('eight-part.bin','r+b'if cursor else 'wb');fp.seek(16*cursor)
    while cursor<len(ids):
        begin=cursor
        jobs=array('I')
        limit=8 if cursor==0 else 128 if cursor<=136 else 2048
        while cursor<len(ids) and cursor-begin<limit:
            i=ids[cursor];n=sizes[i];step=length(n)
            assert m+1<=n<=1<<m and db[i*(m+3)]==i
            if len(jobs)//3+(n*n+step-1)//step>batch:break
            for lo in range(0,n*n,step):jobs.extend((i,lo,min(n*n,lo+step)))
            cursor+=1
        assert cursor>begin
        ct=len(jobs)//3
        done+=ct
        g.write(k,jobs)
        for ix,(name,proc) in enumerate(procs):
            g.run(proc,ct,128,a,k,z,m,ix)
            tm[name]+=g.timings()
            if not begin and ix%10==9:print('start',m,name,'GPU',round(sum(tm.values()),4),flush=True)
        out=array('I',[0])*(4*ct)
        g.read(z,out)
        for l in range(ct):
            i=jobs[3*l];j=4*l
            assert out[j]==sizes[i]
            values[i]+=out[j+1]+(out[j+2]<<32)+(out[j+3]<<64)
        for qi in range(begin,cursor):
            i=ids[qi];v=values[i];j=db[(m+3)*i+1]
            assert v>0 and v<=anti and sizes[i]==sizes[j] and db[(m+3)*j+1]==i,(i,v,anti)
            if i==0:assert v==anti,(v,anti)
            if known:assert v==known[i]==known[j],(m,i,j,v,known[i])
            values[j]=v
            if fp:fp.write(struct.pack('<IIII',i,v&0xffffffff,(v>>32)&0xffffffff,v>>64))
        if fp:
            fp.flush()
            t=state.with_suffix('.next')
            t.write_text(json.dumps({'hash':digest,'next':cursor,'jobs':done,'time':tm}))
            os.replace(t,state)
        print('size',m,'orbits',cursor,len(ids),'parts',done,'GPU',round(sum(tm.values()),4),'wall',round(time.perf_counter()-t0,2),'costliest',[(k,round(t,3))for k,t in tm.most_common(4)],flush=True)
    release(g)
    if fp:fp.close()
    if cut:return
    assert all(values)
    target=readW('calc/low.tsv')[m,0,0,0,0,0,8]
    total=sum(x*y for x,y in zip(db[2::m+3],values))
    assert total==target,(total,target)
    print('PASS',m,'K8 values',len(values),'controls',len(known),'antichain',anti,'moment',total,flush=True)
    if m==9:
        with open('K98.tmp','wb')as out:
            for n,v in zip(sizes,values):out.write(struct.pack('<IIII',n,v&0xffffffff,v>>32&0xffffffff,v>>64))
        os.replace('K98.tmp','K98.bin')
if __name__=='__main__':
    g,p,digest=prepare()
    for x in sys.argv[1:]:
        m,_,cut=x.partition(':')
        run(g,p,digest,int(m),int(cut or 0))
    g.close()
