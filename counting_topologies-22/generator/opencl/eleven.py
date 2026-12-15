"""Grouped sums on the 11-point extension catalog, for up to three extra elements."""
from band import *
from five_table import total11
from math import factorial
from collections import Counter
import hashlib,os
def common(code):
    code=code.replace('k*core[2]%p','k*((((ulong)core[1]<<32)|core[2])%p)%p')
    return code.replace('ids[1024]','ids[2048]').replace('f[1024]','f[2048]').replace('e[1024]','e[2048]').replace('valid[1024]','valid[2048]')
def kit3():
    s=common(kern).replace('CATS 847','CATS 1152').replace('b*11+d)*7','b*12+d)*8')
    s=s.replace('tab+6*(pos+start)','tab+7*(pos+start)').replace('ulong k=(((ulong)v[5]<<32)|v[4])%p;','ulong k=(((ulong)v[6]<<32)|v[5])%p;').replace('k=((k<<32)|v[3])%p;','')
    s=s.replace('ulong ax=0','ulong a3=0,ax=0').replace('sub+=(f[h]+t)*z;','sub+=(f[h]+t)*z;a3+=(f[h]+t)*(f[h]+t);')
    s=s.replace('atom_add(&bins[offset+6],(ulong)da*dv);','atom_add(&bins[offset+6],(ulong)da*dv);atom_add(&bins[offset+7],(ulong)da*da*da+6UL*da*e[a]+3UL*a3);')
    return s
def aggregate(m,groups,out,labels,sequential,scale=27720):
    size=(m+1)**2;bins=size*len(labels)
    assert len(out)==5*bins
    before=readW('calc/low.tsv')
    before.update(readW('calc/solved.tsv'))
    P19=646099441937791106493755218560442089979
    assert M>3**m*P19
    checks=0;seen={};total=0
    mult=[w*pow(scale,-1,p)%M for p,w in zip(primes,crt)]
    for b in range(m+1):
        for d in range(m+1-b):
            den=comb(m,b)*comb(m-b,d)
            for ix,(x,s,y)in enumerate(labels):
                v=b*(m+1)+d
                j=v*len(labels)+ix if sequential else v+size*ix
                w=sum(a*out[h*bins+j]for h,a in enumerate(mult))%M
                u,r=divmod(w,den)
                k=key(m-b-d,b,groups,d,x,s,y)
                assert not r and 0<u<=P19,(m,b,d,x,s,y,k,r,u)
                assert seen.setdefault(k,u)==u,(k,u,seen[k])
                total+=1
                if k in before:
                    assert before[k]==u,(k,b,d,x,s,y,u,before[k])
                    checks+=1
                else:assert sum(k)==19
    print('PASS',m,groups,'checks',checks,'of',total,'distinct',len(seen),'unknown',len(set(seen)-set(before)),flush=True)
    return seen
def save(name,out,seen):
    Path(name+'-mods.in').write_text(' '.join(map(str,out))+'\n')
    temp=Path(name+'.out.new')
    temp.write_text(''.join(' '.join(map(str,(*k,v)))+'\n'for k,v in sorted(seen.items())))
    os.replace(temp,'direct-'+name+'.tsv')
def run3():
    g=GPU('NVIDIA')
    g.program(kit3());gen,red=map(g.kernel,['profiles','sumBins'])
    batch=262144;step=32768;bins=1152;count=5*bins
    out=array('I',[0])*count;z=g.buffer(out)
    a=g.reserve(batch*56);k=g.reserve(batch*28);ps=g.buffer(array('I',primes),True)
    tmp=g.reserve(8*step*bins);wt=g.reserve(4*step*5)
    start=time.perf_counter();elapsed=0
    with open('expanded11.bin','rb') as db,open('K11345.bin','rb')as tab:
        for lo in range(0,total11,batch):
            size=min(batch,total11-lo)
            u=array('I');v=array('I')
            u.fromfile(db,size*14);v.fromfile(tab,size*7)
            assert u[0]==lo and u[-14]==lo+size-1
            g.write(a,u);g.write(k,v)
            for j in range(0,size,step):
                length=min(size-j,step)
                g.run(gen,length,128,a,k,ps,tmp,wt,j,11,length)
                g.run(red,count,128,tmp,wt,ps,z,length)
            elapsed+=g.timings()
            if lo%(8*batch)==0 or lo+size==total11:
                print('m11',lo+size,total11,'GPU',round(elapsed,3),'wall',round(time.perf_counter()-start,3),flush=True)
    g.read(z,out);g.close()
    seen=aggregate(11,5,out,bands+[(3,0,0)],True)
    save('eleven3',out,seen)
if __name__=='__main__':run3()
