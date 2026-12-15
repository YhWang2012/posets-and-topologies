"""Five partitions of four extra elements with a nonempty source, m<=11."""
from eleven import *
from four import kit
from five_table import release
from itertools import permutations
from math import factorial
from collections import Counter
import hashlib,os
def mixed_three():
    # In a 3-element order choose any ideal I. Vertices in I map into J(beta),
    # the other vertices into J(c). A single point covers the Hasse edges.
    data=[Counter(),Counter()]
    for row in Path('atlas3.tsv').read_text().splitlines():
        i,j,w,*z=map(int,row.split())
        V=range(3)
        R={(a,b)for b in V for a in V if z[b]>>a&1}
        E={(a,b)for a,b in R if all((a,c)not in R or(c,b)not in R for c in V)}
        for I in range(8):
            if any((I>>v&1)and z[v]&~I for v in V):continue
            center=next(u for u in V if all(u in e for e in E))
            term=[]
            for k in V:
                if k==center:continue
                fixed=I>>k&1
                if (k,center)in E:term.append('f[p&beta]'if fixed else 'f[p]')
                elif (center,k)in E:term.append('f[beta^p]'if fixed else 'f[c^p]')
                else:term.append('db' if fixed else 'dc')
            data[I>>center&1][tuple(sorted(term))]+=w
    code=[]
    for cond,table in enumerate(data):
        expr='+'.join('*'.join((*factors,str(w)+'U')) for factors,w in table.items())
        code.append(('if(le)' if cond else '')+' j130+='+expr+';')
    return '\n'.join(code)
def make_kernel():
    code=common(kit)
    code=code.replace('CATS 242','CATS 720').replace('uint lo=lane*8,hi=min(lo+8','uint lo=lane*16,hi=min(lo+16')
    code=code.replace('tab+6*idx','tab+7*idx').replace('((ulong)v[2]<<32)|v[1]','((ulong)v[4]<<32)|v[3]')
    code=code.replace('uint slot=(m-popcount(a))*11','uint slot=(m-popcount(a))*12')
    code=code.replace('slot+121','slot+144')
    code=code.replace('ulong xx=0,xy=0,pairsum=0;',r"""
            ulong xx=0,xy=0,pairsum=0,j310=0,j211=0,j130=0;
            if(q==beta){
                ulong sa=da+ga,sv=dv+gv;
                j211=(sa*sa+2*e[a])*sv;
                j310=sa*(sa*sa+6*e[a]);
            }
            """)
    code=code.replace('if(inc && q==beta){',r"""
                if(inc){
                    uint u0=w+f[a&~(p|q)];
                    j310+=3*u0*u0;
                    if(le){
                        uint u1=w+f[q^p];
                        j310+=3*u1*u1+6*w*(da+f[a^p]);
                        j211+=2*w*(dv+f[v^p]);
                    }
                    MIXEDTHREE
                }
                if(inc && q==beta){""".replace('MIXEDTHREE',mixed_three()))
    code=code.replace('atom_add(&bins[slot+144],xy);',r"""
            atom_add(&bins[slot+144],xy);
            atom_add(&bins[slot+288],j310);
            atom_add(&bins[slot+432],j211);
            atom_add(&bins[slot+576],j130);""")
    return code
def split(data):
    a=array('I')
    for i,n in enumerate(data[::7]):
        nn=n*n
        assert 0<n<=2048
        if n<=152:
            a.extend((i,0,nn))
            continue
        chunk=16384 if n<=208 else 8192 if n<=300 else 4096 if n<=440 else 2048 if n<=640 else 1024 if n<=1024 else 256
        for j in range(0,nn,chunk):a.extend((i,j,min(nn,j+chunk)))
    return a
def run(m,g,gen,red,hashcode):
    if m<=9:n=len(Path(f'atlas{m}.tsv').read_text().splitlines())
    else:n=total11
    start=time.perf_counter()
    step=32768;bins=720;count=5*bins
    out=array('I',[0])*count
    block=65536
    part=Path('extra4-progress.json');first=0;elapsed=0
    if m==11 and part.exists():
        info=json.loads(part.read_text())
        assert info['code']==hashcode and len(info['out'])==count
        first=info['next'];elapsed=info['gpu'];out=array('I',info['out'])
    z=g.buffer(out);a=g.reserve(block*(m+3)*4);k=g.reserve(block*28)
    ps=g.buffer(array('I',primes),True)
    tmp=g.reserve(8*step*bins);wt=g.reserve(4*step*5);t=g.reserve(step*3*4)
    print('begin',m,first,n,flush=True)
    if m==11:
        f1=open('expanded11.bin','rb');f1.seek(first*56)
    f2=open(f'K{m}345.bin','rb');f2.seek(first*28)
    if m<11:
        atlas=array('I',map(int,Path(f'atlas{m}.tsv').read_text().split()))
        for i in range(n):atlas[(m+3)*i+1]=0
    for lo in range(first,n,block):
        b=min(n-lo,block)
        db=array('I');tab=array('I')
        if m==11:db.fromfile(f1,b*14)
        else:db=atlas[(m+3)*lo:(m+3)*(lo+b)]
        tab.fromfile(f2,b*7)
        assert db[0]==lo and db[-(m+3)]==lo+b-1
        g.write(a,db);g.write(k,tab)
        tasks=split(tab)
        for j in range(0,len(tasks),3*step):
            q=tasks[j:j+3*step];length=len(q)//3
            g.write(t,q)
            g.run(gen,length,128,a,t,k,ps,tmp,wt,0,m,length)
            g.run(red,count,128,tmp,wt,ps,z,length)
        elapsed+=g.timings()
        if (lo-first)%(block*4)==0 or lo+b==n:
            print('m',m,lo+b,n,'GPU',round(elapsed,3),'wall',round(time.perf_counter()-start,3),flush=True)
            if m==11:
                g.read(z,out)
                Path('extra4-progress.next').write_text(json.dumps({'next':lo+b,'out':list(out),'code':hashcode,'gpu':elapsed}))
                os.replace('extra4-progress.next',part)
    f2.close()
    if m==11:f1.close()
    g.read(z,out)
    release(g)
    # For smaller controls the grouping still uses stride 12.
    actual=array('I')
    labels=[(2,2,0),(1,2,1),(3,1,0),(2,1,1),(1,3,0)]
    for t in range(5):
        for ix in range(5):
            for b in range(m+1):
                for d in range(m+1):actual.append(out[t*bins+ix*144+12*b+d])
    seen=aggregate(m,4,actual,labels,False,27720 if m==11 else 1)
    if m==11:save('eleven4',actual,seen)
if __name__=='__main__':
    code=make_kernel()
    Path('eleven4.cl').write_text(code)
    hashcode=hashlib.sha256(code.encode()).hexdigest()
    g=GPU('NVIDIA');g.program(code);gen=g.kernel('four');red=g.kernel('sumBins')
    for m in map(int,sys.argv[1:]):run(m,g,gen,red,hashcode)
    g.close()
