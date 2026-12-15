"""Produce the K(10,7) extension vector with dual compression on a remote GPU."""
from ocl import *
from seven_code import make
from band import readW
from five_table import release
import struct,json,hashlib
def data_for(m):
    if m==10:
        db=array('I');key=array('I')
        with Path('atlas10.bin').open('rb')as f:db.fromfile(f,13*2567284)
        with Path('K10.bin').open('rb')as f:key.fromfile(f,6*2567284)
        return db,key[::6]
    db=array('I',map(int,Path(f'atlas{m}.tsv').read_text().split()))
    lengths=array('I')
    for q in range(0,len(db),m+3):
        ids=[0]
        for i,d in enumerate(db[q+3:q+3+m]):ids.extend([a|(1<<i)for a in ids if not d&~a])
        lengths.append(len(ids))
    return db,lengths
def length(N):
    return N*N if N<=100 else 4096 if N<=158 else 2048 if N<=220 else 1024 if N<=300 else 512 if N<=420 else 256 if N<=600 else 128
def run(m,g,gen,red,codehash,cut=0):
    t0=time.perf_counter()
    db,sizes=data_for(m)
    tasks=array('I',(i for i in range(len(sizes))if i<=db[(m+3)*i+1]))
    if cut:tasks=tasks[:cut]
    print('size',m,'original',len(sizes),'orbits',len(tasks),flush=True)
    known={}
    if m<10:
        for row in Path(f'mixed{m}7.out').read_text().splitlines():
            mm,t,i,w,v=map(int,row.split())
            assert mm==m and t==7 and db[i*(m+3)+2]==w and i not in known
            known[i]=v
        assert len(known)==len(sizes)
    antichain=json.loads(Path('calc/moments.json').read_text())[7][m]
    assert antichain<1<<96
    values=[0]*len(sizes)
    a=g.buffer(db,True)
    batch=32768
    k=g.reserve(12*batch);z=g.reserve(16*batch)
    u=v=0.;done=cursor=0
    savename=Path('seven-state.json')
    checkpoint=m==10 and not cut
    fp=None
    if checkpoint:
        if savename.exists():
            info=json.loads(savename.read_text())
            assert info['hash']==codehash
            cursor=info['next'];done=info['jobs'];u,v=info['time']
            with open('seven-part.bin','rb')as r:
                for qi in range(cursor):
                    i=tasks[qi];a0,h,l,p=struct.unpack('<IIII',r.read(16))
                    val=h+(l<<32)+(p<<64)
                    assert a0==i and 0<val<=antichain
                    values[i]=values[db[(m+3)*i+1]]=val
        fp=open('seven-part.bin','r+b'if cursor else 'wb');fp.seek(16*cursor)
    while cursor<len(tasks):
        jobs=array('I');start=cursor
        maxnum=1024 if cursor==0 else 16384
        while cursor<len(tasks) and cursor-start<maxnum:
            i=tasks[cursor];n=sizes[i];d=length(n)
            assert m+1<=n<=1<<m and db[(m+3)*i]==i
            if len(jobs)//3+(n*n+d-1)//d>batch:break
            for lo in range(0,n*n,d):jobs.extend((i,lo,min(n*n,lo+d)))
            cursor+=1
        assert cursor>start
        g.write(k,jobs)
        count=len(jobs)//3;done+=count
        turns=[]
        for proc in (gen,red):
            out=array('I',[0])*(count*4)
            g.run(proc,count,128,a,k,z,m,0)
            turns.append(g.timings())
            g.read(z,out)
            for j in range(count):
                i=jobs[3*j];l=4*j
                assert out[l]==sizes[i]
                values[i]+=out[l+1]+(out[l+2]<<32)+(out[l+3]<<64)
        u+=turns[0];v+=turns[1]
        for qi in range(start,cursor):
            i=tasks[qi];j=db[(m+3)*i+1];val=values[i]
            assert 0<val<=antichain and sizes[j]==sizes[i]
            assert db[(m+3)*j+1]==i
            if not i:assert val==antichain,(i,val,antichain)
            if m<10:assert known[i]==val==known[j],(m,i,j,val,known[i],known[j])
            values[j]=val
            if fp:fp.write(struct.pack('<IIII',i,val&0xffffffff,(val>>32)&0xffffffff,val>>64))
        if fp:
            fp.flush()
            p=savename.with_suffix('.part')
            p.write_text(json.dumps({'next':cursor,'jobs':done,'time':[u,v],'hash':codehash}))
            os.replace(p,savename)
        print('m',m,'orbits',cursor,len(tasks),'parts',done,'time2+3',round(u,4),'time4',round(v,4),'wall',round(time.perf_counter()-t0,3),flush=True)
    if fp:fp.close()
    release(g)
    if cut:return
    assert all(values)
    moment=sum(w*x for w,x in zip(db[2::m+3],values))
    expected=readW('calc/low.tsv')[m,0,0,0,0,0,7]
    assert moment==expected,(moment,expected)
    print('PASS m',m,'controls',len(known),'K7 total',moment,'antichain',antichain,flush=True)
    if m==10:
        with open('K107.tmp','wb')as r:
            for i,h in enumerate(values):r.write(struct.pack('<IIII',sizes[i],h&0xffffffff,h>>32&0xffffffff,h>>64))
        os.replace('K107.tmp','K107.bin')
if __name__=='__main__':
    code=make()
    g=GPU('NVIDIA');g.program(code)
    x,y=map(g.kernel,('pairs','quads'))
    for a in sys.argv[1:]:
        m,_,b=a.partition(':')
        run(int(m),g,x,y,hashlib.sha256(code.encode()).hexdigest(),int(b or 0))
    g.close()
