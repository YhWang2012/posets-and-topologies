"""Expand three marked upsets over a twelve-element order and one new maximal point."""
from star_rows import P,Path,W,key,readW
from corner12 import sizes
from math import comb
import sys,subprocess,os,time
assert __debug__
params=[(0,b,2,0) for b in range(4,7)]+[(1,b,2,0)for b in range(3,8)]+[(2,b,2,0)for b in range(2,5)]+[(3,b,2,0)for b in range(1,3)]
params+=[(a,0,1,1)for a in range(4,7)]+[(1,b,1,1)for b in range(3,5)]+[(2,b,1,1)for b in range(2,4)]
def targets(m):
    for a,b,j,k in params:
        p=a or b;r=b if a else 0
        unit=1 if p<=2 else 2 if p==3 else 420
        yield key(m+1-a-b,a,4,b,j,0,k),unit*comb(m,p-1)*comb(m-p+1,r)
def check(m,rows,run):
    rec=rows.splitlines()
    h,sc,n,p,q=map(int,rec.pop(0).split())
    assert (h,sc,n)==(m,27720**max(0,m-10),sizes[m])
    assert p==P[m]*sc and q==sc*W(m,3,0,0,0,0,0)
    assert len(rec)==22
    V={};hits=0
    db={**readW('calc/low.tsv'),**readW('calc/solved.tsv')}
    assert list(map(int,rec[20].split()))==[20,sc*W(m,4,0,0,0,0,0)],(rec[20],W(m,4,0,0,0,0,0))
    assert list(map(int,rec[21].split()))==[21,sc*(360360//(m+1))*W(m+1,4,0,0,0,0,0)],(rec[21],W(m+1,4,0,0,0,0,0))
    for j,(k,d) in enumerate(targets(m)):
        a,x=map(int,rec[j].split());assert a==j
        v,r=divmod(x,sc*d)
        assert not r and 0<v<=P[m+7],(m,j,k,d,r)
        assert V.setdefault(k,v)==v
        if k in db:
            assert v==db[k],(m,j,k,v,db[k])
            hits+=1
        else:assert m==12
    if m==12:
        dst=Path('direct-fourcap.tsv')
        msg=''.join(' '.join(map(str,(*k,v)))+'\n'for k,v in sorted(V.items()))
        if run:dst.write_text(msg)
        else:assert dst.read_text()==msg
    print('PASS fourcap',m,'rows',len(rec),'distinct',len(V),'matched',hits,flush=True)
def raw(m,a,b):
    return subprocess.check_output(['./four_avx',str(a),str(b),str(m),'1'],text=True)
def job(m,run):
    f=Path(f'fourcap-src{m}.txt')
    if m<12 and run:
        msg=raw(m,0,48659250)
    elif m==12 and run:
        root=Path('cut19/foursUp')
        root.mkdir(exist_ok=True)
        z=[[0]*5]+[[0,0]for j in range(22)]
        pos=list(range(0,48659250,262144))+[48659250]
        pos.insert(1,65536)
        start=time.perf_counter()
        for a,b in zip(pos,pos[1:]):
            src=root/f'{a}-{b}.txt'
            if not src.exists():
                msg=raw(m,a,b)
                tmp=src.with_suffix('.tmp')
                tmp.write_text(msg);tmp.replace(src)
            p=src.read_text().splitlines()
            assert len(p)==23
            for j,line in enumerate(p):
                v=list(map(int,line.split()))
                assert len(v)==len(z[j])
                if j==0:assert v[:2]==[12,27720**2]
                else:assert v[0]==j-1
                z[j][:-1 if j else -3]=v[:-1 if j else -3]
                for i in range(1 if j else 2,len(v)):z[j][i]+=v[i]
            print('add',a,b,'records',z[0][2],'wall',round(time.perf_counter()-start,2),flush=True)
        msg=''.join(' '.join(map(str,r))+'\n'for r in z)
    else:msg=f.read_text()
    check(m,msg,run)
    if run:f.write_text(msg)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if not arg.startswith('-'):job(int(arg),'--check'not in sys.argv)
