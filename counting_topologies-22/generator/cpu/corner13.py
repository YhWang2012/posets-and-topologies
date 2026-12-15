from star_rows import P,Path,W,G,key,readW
import sys,subprocess,os,time
from math import comb
from corner12 import sizes
assert __debug__
def targets(m):
    top=[None,None,key(m+1,3,0,0,0,0,0),key(m+1,0,3,0,0,0,3)]
    for q in range(5):
        for b in range(2,8):
            top.append([key(m+1-b,0,3,b,3,0,0),key(m+1-b,0,3,b,2,0,1),key(m-b,0,3,b,3,1,0),key(m-b,0,3,b,2,1,1),key(m-b,0,2,b,3,1,1)][q])
    return top
def check(m,rows,run):
    rec=rows.splitlines()
    h,sc,n,p,q=map(int,rec.pop(0).split())
    assert (h,sc,n)==(m,27720**max(0,m-10),sizes[m])
    assert p==P[m]*sc and q==sc*W(m,3,0,0,0,0,0)
    assert len(rec)==34
    V={};hits=0
    db={**readW('calc/low.tsv'),**readW('calc/solved.tsv'),**readW('direct-lift13.tsv')}
    for j,k in enumerate(targets(m)):
        a,x=map(int,rec[j].split())
        assert a==j
        den=sc*(360360//(m+1) if j<16 else 1)
        if j>=4:den*=comb(m+int(j<16),2+(j-4)%6)
        v,r=divmod(x,den)
        assert r==0 and 0<v<=P[m+7],(j,m,k,x,den,r)
        if j==0:assert v==P[m+1]
        elif j==1:assert v==G[m+1][1]
        else:
            assert V.setdefault(k,v)==v,(j,k,v,V[k])
            if k in db:
                hits+=1;assert db[k]==v,(m,j,k,v,db[k])
            else:assert m==12,k
    if m==12:
        dst=Path('direct-corner13.tsv')
        msg=''.join(' '.join(map(str,(*k,v)))+'\n'for k,v in sorted(V.items()))
        if run:dst.write_text(msg)
        else:assert dst.read_text()==msg
    print('PASS lift pair',m,'rows',len(rec),'distinct',len(V),'matched',hits,flush=True)
def raw(m,a,b):
    return subprocess.check_output(['./corner13',str(a),str(b),str(m),'1'],text=True)
def job(m,run):
    f=Path(f'corner13-src{m}.txt')
    if m<12 and run:
        msg=raw(m,0,48659250)
    elif m==12 and run:
        root=Path('cut19/liftpair')
        root.mkdir(exist_ok=True)
        z=[[0]*5]+[[0,0]for j in range(34)]
        pos=list(range(0,48659250,1048576))+[48659250]
        pos.insert(1,65536)
        start=time.perf_counter()
        for a,b in zip(pos,pos[1:]):
            src=root/f'{a}-{b}.txt'
            if not src.exists():
                msg=raw(m,a,b)
                tmp=src.with_suffix('.tmp')
                tmp.write_text(msg);tmp.replace(src)
            p=src.read_text().splitlines()
            assert len(p)==35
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
