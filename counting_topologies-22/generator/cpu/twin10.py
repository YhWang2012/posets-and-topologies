from pathlib import Path
from star_rows import W,G,P,atlas
import sys,os,time,subprocess,struct
assert __debug__
def run(m,t,phase=1,sample=0,check=False):
    from ten_progress import atlas as ten
    assert m==10
    A=ten()
    n=[1,1,2,5,16,63,318,2045,16999,183231,2567284,48659250][t]
    scale=27720 if t==11 else 1
    root=Path('cut19')
    path=root/f'twin{m}_{phase}.in'
    target=root/f'twin{m}_{phase}_{t}.out'
    if not check:
        stamp=time.perf_counter()
        with path.open()as stream:
            ans=subprocess.check_output(['./twin_count',str(t),str(sample)],text=True,stdin=stream)
        print('wall net',m,t,phase,sample,round(time.perf_counter()-stamp,4),flush=True)
    else:ans=target.read_text()
    rows=ans.splitlines()
    a,b,h,s,weight=map(int,rows[0].split())
    assert (a,b,h,s)==(m,t,sample or n,scale)
    if sample:return
    assert weight==P[t]*scale,(weight,P[t]*scale)
    R={}
    if m+t==18:
        ids={j for l in rows[1:]for v in [int(l.split()[0])] for j in (v,A[13*v+1])}
        with (root/f'complete{m}_{t}.out').open()as f:
            R={j:int(l.split()[4])for j,l in enumerate(f)if j in ids}
        assert set(R)==ids
    elif m+t==17:
        R={j:a+(b<<32)+(c<<64)for j,(_,a,b,c)in enumerate(struct.iter_unpack('<IIII',Path(f'K{m}{t}.bin').read_bytes()))}
    elif m+t<17:
        R={int(a[2]):int(a[4])for a in map(str.split,Path(f'mixed{m}{t}.out').read_text().splitlines())}
    K={}
    for line in rows[1:]:
        j,q=map(int,line.split());v,r=divmod(q,scale)
        assert not r and 0<v<=G[t][m]
        for h in (j,A[j*13+1]):
            if R:assert v==R[h],(m,t,h,v,R[h])
            assert K.setdefault(h,v)==v
    assert K[0]==G[t][m]
    if not check:target.write_text(ans)
    print('PASS maps',m,t,phase,len(rows)-1,len(K),'matches',len(K)if R else 0,flush=True)
    return K
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg!='--check':run(*map(int,arg.split(',')),check='--check'in sys.argv)
