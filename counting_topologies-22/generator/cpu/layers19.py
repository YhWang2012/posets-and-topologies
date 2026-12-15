"""Direct layers for K_H(9) on ten labelled points, using a maximum with >=4 predecessors."""
from ten_progress import *
import json,subprocess,sys
assert __debug__
def run(d,i,mode,test):
    s=9-d+i
    spec=root/f'max{d}.txt'
    lines=spec.read_text().splitlines()
    raw='\n'.join(lines)+'\n'
    ids=[int(a.split()[0]) for a in lines]
    if test and i<=5:
        batch=lines[::max(1,len(lines)//80)][:80]
        inp='\n'.join(batch)+'\n'
        v=subprocess.check_output([mode,'10','18',str(d),str(i),str(P[8-i])],input=inp,text=True)
        h,*rows=v.splitlines()
        assert len(rows)==len(batch)
        want={int(l.split()[0]):l for l in rows}
        with open(root/f'X_18_{d}_{i}.txt')as f:
            assert f.readline().strip()==h
            for row in f:
                j=int(row.split()[0])
                if j in want:assert want.pop(j)==row.strip()
        assert not want
        print('PASS lower',mode,d,i,len(batch),flush=True)
    if test=='test':return
    f=root/f'X_19_{d}_{i}.txt'
    if not f.exists():
        tmp=f.with_suffix('.staged')
        print('begin',d,i,s,'by',mode,'targets',len(ids),time.ctime(),flush=True)
        start=time.perf_counter()
        with open(tmp,'w')as stream:subprocess.run([mode,'10','19',str(d),str(i),str(P[9-i])],input=raw,text=True,stdout=stream,check=True)
        tmp.replace(f)
        print('made',d,i,'seconds',round(time.perf_counter()-start,2),flush=True)
    a=query(19,d,i,raw,ids,None,False)
    print('PASS layer',d,i,'rows',len(a),'min',min(a),'max',max(a),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='start':
        for i in range(5):
            for d in range(4,10):
                # The small existing worker is fast on the first four layers.
                alg='./cut10cache7' if i==4 and d in (5,6,7) else './cut10wide'
                run(d,i,alg,i>2)
    else:
        for arg in sys.argv[2:]:
            d,i=map(int,arg.split(','))
            run(d,i,sys.argv[1],False)
