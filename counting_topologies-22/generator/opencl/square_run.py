"""Symmetric block summation for K_Q(m) on a square m x m table."""
from ocl import *
import eight_code as ec
import trans810 as tr
from seven import data_for
from band import readW
from collections import Counter,defaultdict
from seven_code import form
from eight_code import vs,cond,chunks
import json,hashlib,struct,math
assert __debug__
def code(s,T,vector=False):
    assert 2<=s<=5 and vector
    stars=sorted(set(x for iso,sub in T for x in sub))
    names={k:'v'+str(i) for i,k in enumerate(stars)}
    lines=[]
    if stars:
        assert s<=3
        branch=defaultdict(list)
        for (l,h,sub),name in names.items():
            assert 1<=len(sub)<=5
            single=len(sub)<=2
            lines.append(('uint 'if single else 'ulong ')+name+'=0;')
            E=[(j,s)for j in range(s)if l>>j&1]+[(s,j)for j in range(s)if h>>j&1]
            prefix='1UL*' if len(sub)>=4 else '1U*'
            branch[cond(E)].append(name+'+='+prefix+'*'.join(form(*p,vs)for p in sub)+';')
        lines.append('for(uint j0=0;j0<N;j0++){uint '+vs[s]+'=ids[j0];')
        for c,ls in sorted(branch.items()):lines+=['if('+c+'){',*ls,'}']
        lines.append('}')
    for ix,((iso,comp),val)in enumerate(T.items()):
        f=sorted([form(*p,vs)for p in iso])
        factors=[]
        while len(f)>=2:
            a=f.pop();b=f.pop()
            factors.append('('+a+'*'+b+')')
        factors+=f+[names[k] for k in comp]
        lines.append('vsum['+str(ix)+']+=1UL*'+'*'.join(factors)+';')
    return '\n'.join(lines)
def tup(a):return tuple(tup(k)for k in a)if isinstance(a,list)else a

def readplans(m,db,z):
    inp=Path(f'labels{m}.json')
    hh=hashlib.sha256()
    for f in (f'atlas{m}.tsv',f'covers{m}.tsv','square_labels.py'):hh.update(Path(f).read_bytes())
    entries=defaultdict(lambda:defaultdict(Counter));look={};classes=defaultdict(list)
    levels={}
    with inp.open()as fp:
        assert fp.readline().strip()==hh.hexdigest()
        for ix,row in enumerate(fp,1):
            i,d,w,n,l,h,v=tup(json.loads(row))
            assert (i,d,w)==tuple(db[(m+3)*ix:(m+3)*ix+3]) and n==z[ix]
            assert levels.setdefault(min(i,d),l)==l
            assert not entries[l][h][v]
            entries[l][h][v]=w;look[l,h,v]=(i,d,w)
            if i<=d:classes[l].append(i)
    assert len(look)==len(z)-1 and db[0]==db[1]==0 and db[2]==1
    blocks=[]
    for l in sorted(entries):
        for h,t in sorted(entries[l].items()):
            for sub in chunks(t,tr.WIDTH,48):
                ids=[look[l,h,v]for v in sub]
                blocks.append((l,h,sub,ids))
    return blocks,classes
def lim(n,m):
    t=n*n if n<=80 else 4096 if n<=120 else 2048 if n<=180 else 1024 if n<=240 else 512
    return min(t,((1<<64)-1)//(n**(m-2)))
def promote(tmp,p):os.replace(tmp,p)
class Square:
    def __init__(self,m):
        self.m=m;self.a,self.z=data_for(m)
        self.blocks,self.classes=readplans(m,self.a,self.z)
        self.mx=json.loads(Path('calc/moments.json').read_text())[m][m]
        self.weight=self.a[2::m+3];self.dual=self.a[1::m+3]
        assert 2*sum(self.weight)*max(self.z)**m <1<<128
        cap=len(self.z)-1
        reps=sum(map(len,self.classes.values()))
        self.nl=0;self.durations=Counter()
        self.data={};self.parts={}
        self.offset={};self.jobs=array('I');self.W=array('I')
        self.ranks=sorted(self.classes)
        nrows={l:sum(len(ids)for ll,h,b,ids in self.blocks if ll==l)for l in self.ranks}
        self.direct=0
        for l in self.ranks:
            self.offset[l]=len(self.W);self.direct+=nrows[l]*reps
            reps-=len(self.classes[l])
            for i in self.classes[l]:
                n=self.z[i]
                step=lim(n,m);w=self.weight[i]*(1 if i==self.dual[i] else 2)
                assert step>=1 and step*n**(m-2)<1<<64
                for j in range(0,n*n,step):
                    self.jobs.extend((i,j,min(n*n,j+step)))
                    self.W.append(w)
            self.parts[l]=len(self.W)-self.offset[l]
        assert reps==0 and len(self.W)*tr.WIDTH<1<<32
        for l in self.ranks:
            b=[(h,len(v))for ll,h,v,ids in self.blocks if ll==l]
            high=max(self.z[i] for i in self.classes[l])
            print('L',l,'rows',nrows[l],'blocks',len(b),'tasks',len(self.W)-self.offset[l],'max N',high,'degrees',dict(Counter(h[0]+int(h[2])for h,k in b)),flush=True)
        print('PLAN',m,'blocks',len(self.blocks),'jobs',len(self.W),'pairs',self.direct,'rectangle',cap*len([i for i,j in enumerate(self.dual)if i and i<=j]),'max',self.mx,'bits',self.mx.bit_length(),flush=True)
        self.result=[None]*len(self.z);self.base=[0]*len(self.z)
    def init(self):
        ec.body=code
        self.g=g=GPU('NVIDIA')
        g.program(tr.reduction)
        self.p=g.kernel('project');self.o=g.kernel('original')
        ok(fun('ReleaseProgram',I,P)(g.pr))
        n=len(self.W)
        self.db=g.buffer(self.a,True);self.j=g.reserve(n*12);self.w=g.reserve(n*4)
        self.tmp=g.reserve(n*8*tr.WIDTH);self.out=g.reserve(16*tr.WIDTH)
        self.acc=g.reserve(16*n);self.tw=g.reserve(4*tr.WIDTH)
    def layer(self,l):
        g=self.g
        a=self.offset[l];self.cur=l;self.n=len(self.W)-a
        g.write(self.j,self.jobs[3*a:])
        # All same-layer pairs contribute to the target once, never again to the source.
        weights=self.W[a:]
        weights[:self.parts[l]]=array('I',[0])*self.parts[l]
        g.write(self.w,weights)
        g.write(self.acc,array('I',[0])*(4*self.n))
    def finish(self):
        l=self.cur
        v=array('I',[0])*(4*self.n)
        self.g.read(self.acc,v)
        for j in range(self.n):
            i=self.jobs[3*(self.offset[l]+j)]
            self.base[i]+=tr.val128(v,j)
    def block(self,a,b):
        entries=self.blocks[a:b];g=self.g
        pack=[tr.one(a+i,h,v)for i,(l,h,v,ids)in enumerate(entries)]
        source='#define SIZE 128\n'+'\n'.join(s for n,s in pack)
        try:g.program(source)
        except Exception:
            Path('err99.cl').write_text(source)
            raise
        n=self.n
        for (l,h,v,ids),(name,s)in zip(entries,pack):
            assert l==self.cur
            weights=array('I',v.values())
            assert list(weights)==[w for i,d,w in ids]
            g.write(self.tw,weights);k=g.kernel(name);r=len(ids)
            g.run(k,n,128,self.db,self.j,self.tmp,self.m,n)
            g.run(self.p,r,256,self.tmp,self.w,self.out,n)
            g.run(self.o,(n+127)//128,128,self.tmp,self.tw,self.acc,n,r)
            self.durations[l]+=g.timings()
            vout=array('I',[0])*(4*r);g.read(self.out,vout)
            for j,(i,d,w)in enumerate(ids):
                x=tr.val128(vout,j)
                assert self.result[i] is None and (x==0)==(self.n==self.parts[l])
                self.result[i]=x
            ok(fun('ReleaseKernel',I,P)(g.kernels.pop()))
        if b<len(self.blocks):ok(fun('ReleaseProgram',I,P)(g.pr))
    def verify(self):
        m=self.m
        assert self.mx==sum(w*z**m for w,z in zip(self.weight,self.z))
        values=[self.mx]
        for i in range(1,len(self.z)):
            d=self.dual[i]
            v,h=divmod(self.result[i]+self.result[d],2)
            assert not h
            value=self.z[i]**m+self.base[min(i,d)]+v
            assert 0<value<=self.mx
            values.append(value)
        assert all(values[i]==values[j]for i,j in enumerate(self.dual))
        target=readW('calc/low.tsv')[m,0,0,0,0,0,m]
        assert sum(v*w for v,w in zip(values,self.weight))==target
        if m<9:
            ref=tr.load_ref(m,m)
            assert len(values)==len(ref)
            for i,j in enumerate(values):assert j==ref[i],(m,i,j,ref[i])
        if m==9:
            p=Path('K99.next')
            with p.open('w')as fp:
                for i,v in enumerate(values):fp.write(f'9 9 {i} {self.weight[i]} {v}\n')
            promote(p,'K99.tsv')
        print('PASS square',m,'values',len(values),'moment',target,'max',self.mx,flush=True)
    def go(self,cut=0):
        start=time.perf_counter();self.init()
        n=len(self.blocks);a=0
        ck=Path('square9.json')
        digest=hashlib.sha256()
        for file in ['square_run.py','trans810.py','eight_code.py','seven_code.py',f'labels{self.m}.json']:digest.update(Path(file).read_bytes())
        save=self.m==9 and not cut
        if save and ck.is_file():
            j=json.loads(ck.read_text());assert j['sha']==digest.hexdigest()
            a=j['next'];self.result=j['result'];self.base=j['base']
            self.durations=Counter({int(i):v for i,v in j['times'].items()})
        limit=n if not cut else min(n,cut)
        while a<limit:
            l=self.blocks[a][0]
            self.layer(l)
            end=next((j for j in range(a+1,limit)if self.blocks[j][0]!=l),limit)
            while a<end:
                b=min(end,a+8)
                self.block(a,b)
                a=b
                if (a%64<8)or a==end:
                    print('square',self.m,a,n,'layer',l,'GPU',round(sum(self.durations.values()),3),'wall',round(time.perf_counter()-start,3),flush=True)
            self.finish()
            if save:
                tmp=ck.with_suffix('.next')
                tmp.write_text(json.dumps(dict(sha=digest.hexdigest(),next=a,result=self.result,base=self.base,times=dict(self.durations))))
                promote(tmp,ck)
        if a==n:self.verify()
        if limit<n or not hasattr(self,'cur'):self.g.program(tr.reduction)
        self.g.close()
if __name__=='__main__':
    for arg in sys.argv[1:]:
        m,*rest=arg.split(':')
        a=Square(int(m))
        if rest!=['plan']:a.go(*map(int,rest))
