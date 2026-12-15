from star_rows import key,W,readW,P,Path
from math import comb
from corner12 import sizes
import json,sys,subprocess,time
assert __debug__
def calc(m,msg,run):
    lines=msg.splitlines()
    v,s,n,p,q=map(int,lines.pop(0).split())
    d={**sizes,6:318,7:2045,11:46749427}
    assert (v,s,n)==(m,1,d[m])
    assert p==s*P[m] and q==s*W(m,7,0,0,0,0,0)
    assert len(lines)==439
    M=[]
    for i,line in enumerate(lines):
        j,x=map(int,line.split())
        assert j==i and x>=0 and x%s==0,(j,x,s)
        M.append(x//s)
    for i in range(6):assert M[i]==W(m,i,0,0,0,0,0)
    if m<=9:assert M[6]==W(m,2,0,7,0,0,0)
    assert sum(M[7:151])==m*M[6]
    old={**readW('calc/low.tsv'),**readW('calc/solved.tsv')}
    eq=[];R={};ok=0
    for l in range(m):
        for r in range(m):
            v=M[7+l*12+r]
            assert v==M[7+r*12+l]and (v>0)==(l+r<m)
            if l>r or v==0:continue
            den=m*comb(m-1,l)*comb(m-1-l,r)
            a,t=divmod(v,den);assert not t
            row=[(key(m-l-r-1,i,2-i,l,j,7-j,r),comb(2,i)*comb(7,j))for i in range(3)for j in range(8)]
            if all(k in old for k,c in row):
                assert a==sum(old[k]*c for k,c in row),(m,l,r)
                ok+=1
            elif m<11:assert False,(l,r)
            eq.append(row+[(None,-a)])
    for b in range(m+1):
        for d in range(m-b+1):
            for x in range(2):
                k=key(m-b-d,b,7,d,1-x,x,0)
                den=comb(m,b)*comb(m-b,d)
                v,r=divmod(M[151+24*b+2*d+x],den)
                assert not r and 0<v<=P[m+8]
                if k in old:assert old[k]==v,(k,v,old[k])
                else:assert m==11
                assert R.setdefault(k,v)==v
    print('PASS core7',m,'count',n,'direct',len(R),'checked',len(set(R)&set(old)),'rows',len(eq),'checked',ok,flush=True)
    if m==11:
        for p,t in [(Path('direct-core7.tsv'),''.join(' '.join(map(str,(*k,v)))+'\n'for k,v in sorted(R.items()))),(Path('equations-core7.json'),json.dumps(eq,separators=(',',':')))]:
            if run:p.write_text(t)
            else:assert p.read_text()==t
def raw(m,a,b):
    return subprocess.check_output(['./stream_seven',str(a),str(b),str(m),'1'],text=True)
def job(m,run):
    f=Path(f'core7-src{m}.txt')
    if m<11 and run:
        msg=raw(m,0,46749427)
    elif m==11 and run:
        root=Path('cut19/core7raw')
        root.mkdir(exist_ok=True)
        z=[[0]*5]+[[0,0]for j in range(439)]
        pos=[0,16384]+list(range(65536,46749427,65536))+[46749427]
        start=time.perf_counter()
        for a,b in zip(pos,pos[1:]):
            src=root/f'{a}-{b}.txt'
            if not src.exists():
                msg=raw(m,a,b)
                tmp=src.with_suffix('.tmp')
                tmp.write_text(msg);tmp.replace(src)
            p=src.read_text().splitlines()
            assert len(p)==440
            for j,line in enumerate(p):
                v=list(map(int,line.split()))
                assert len(v)==len(z[j])
                if j==0:assert v[:2]==[11,1]
                else:assert v[0]==j-1
                z[j][:-1 if j else -3]=v[:-1 if j else -3]
                for i in range(1 if j else 2,len(v)):z[j][i]+=v[i]
            print('add',a,b,'records',z[0][2],'wall',round(time.perf_counter()-start,2),flush=True)
        msg=''.join(' '.join(map(str,r))+'\n'for r in z)
    else:msg=f.read_text()
    calc(m,msg,run)
    if run:f.write_text(msg)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if not arg.startswith('-'):job(int(arg),'--check'not in sys.argv)
