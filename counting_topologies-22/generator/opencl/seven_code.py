from decompose7 import groups7
from collections import Counter,defaultdict
from pathlib import Path
from functools import reduce
from math import gcd
names='xyzw'
def arg(mask,op,vs):
    return '('+op.join(v for i,v in enumerate(vs)if mask>>i&1)+')'
def form(a,b,vs=names):
    if not a and not b:return 'N'
    if not b:return 'f[full^'+arg(a,'|',vs)+']'
    if not a:return 'f['+arg(b,'&',vs)+']'
    return 'f['+arg(b,'&',vs)+'&~'+arg(a,'|',vs)+']'
def cond(rel):
    return '&&'.join('!('+names[i]+'&~'+names[j]+')'for i,j in sorted(rel))or '1'
def addmon(c,key,w):
    c[tuple(sorted(key))]+=w
def expr(pol,bits=64):
    assert pol and all(coef>0 for coef in pol.values())
    suff='UL'if bits==64 else 'U'
    if len(pol)==1:
        (term,w),=pol.items()
        if not term:return str(w)+suff
        if len(term)<=3 and bits==64:return str(w)+'UL*('+'*'.join(term)+')'
        return str(w)+suff+'*'+'*'.join(term)
    freq=Counter(f for term in pol for f in set(term))
    if not freq:return str(sum(pol.values()))+suff
    f=max(freq,key=lambda x:(freq[x],x))
    left=Counter();rem=Counter()
    for term,w in pol.items():
        if f not in term:rem[term]+=w
        else:
            tmp=list(term);tmp.remove(f);left[tuple(tmp)]+=w
    ans=f+'*('+expr(left,bits)+')'
    return ans+'+'+expr(rem,bits) if rem else ans
def chunk(c):
    # A group of degree <= 5 times total coefficient < 2^14 fits in a ulong.
    cx=Counter();s=0
    for k,w in sorted(c.items()):
        assert len(k)<=5 and 0<w<16384
        if s+w>=16384:
            yield cx
            cx=Counter();s=0
        cx[k]+=w;s+=w
    if cx:yield cx
def formulas():
    groups,stars=groups7()
    op2=[];op3=[];op4=[];star_defs=[];star_step=[]
    for (sz,r),table in sorted(groups.items()):
        poly=Counter()
        for term,w in table.items():addmon(poly,[form(*f)for f in term],w)
        if sz==2:
            op2.append('if('+cond(r)+'){')
            for part in chunk(poly):op2.append('ADD('+expr(part)+');')
            op2.append('}')
        if sz==3:
            op3.append('if('+cond(r)+') v+='+expr(poly)+';')
        if sz==4:
            assert (0,1)in r and ((0,3)in r or (3,1)in r)
            op4.append('if('+cond(set(r)-{(0,1)})+') v+='+expr(poly)+';')
    data=sorted(set(a for _,_,items in stars for a in items))
    td=defaultdict(Counter)
    for i,(l,h,sub) in enumerate(data):
        var='S'+str(i)
        star_defs.append('uint '+var+'=0;')
        rr=[(k,2) for k in range(2) if l>>k&1]+[(2,k)for k in range(2)if h>>k&1]
        assert len(sub)<=2
        td[cond(rr)][var]='*'.join(form(*q)for q in sub)
    for c,items in sorted(td.items()):
        star_step.append('if('+c+'){')
        for var,v in items.items():star_step.append(var+'+='+v+';')
        star_step.append('}')
    after=[]
    for f in range(2):
        po=Counter()
        for (free,iso,items),w in stars.items():
            if free!=f:continue
            assert len(iso)+sum(1+len(e)for a,b,e in items)==5
            factors=[form(*a)for a in iso]+['S'+str(data.index(a))for a in items]
            addmon(po,factors,w)
        after.append('if(' + ('1'if f else '!(x&~y)') + '){')
        for block in chunk(po):
            # S_i can have 30 bits. Cast before multiplication.
            after.append('ADD('+'+'.join(str(v)+'UL*'+'*'.join(term) for term,v in block.items())+');')
        after.append('}')
    return {'CASE2':'\n'.join(op2),'CASE3':'\n'.join(op3),'CASE4':'\n'.join(op4),'DEFS':'\n'.join(star_defs),'SSTEP':'\n'.join(star_step),'SAFTER':'\n'.join(after)}
common=r"""
#define SIZE 128
#define ADD(vv) do { ulong prev=wide; wide+=(vv); top+=(wide<prev); } while (0)
__kernel void KNAME(__global const uint *atlas,__global const uint *jobs,__global uint *out,uint m,uint base){
    uint id=base+get_group_id(0),lane=get_local_id(0);
    __global const uint *task=jobs+3*id;
    uint idx=task[0],first=task[1],end=task[2];
    __global const uint *pred=atlas+(m+3)*idx+3;
    __local uint f[1024],ids[1024],off[SIZE];
    __local uchar valid[1024];
    uint full=(1U<<m)-1;
    if(lane==0){f[0]=1;valid[0]=1;}
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint j=0;j<m;j++){
        uint bit=1U<<j,d=pred[j];
        for(uint a=lane;a<bit;a+=SIZE){
            uint h=a+bit;
            f[h]=f[a]+f[a&~d];
            valid[h]=valid[a]&&!(d&~a);
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    uint st=lane*8,en=min(st+8,full+1),k=0;
    for(uint h=st;h<en;h++)k+=valid[h];
    off[lane]=k;
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint w=1;w<SIZE;w<<=1){
        uint a=lane>=w?off[lane-w]:0;
        barrier(CLK_LOCAL_MEM_FENCE);
        off[lane]+=a;
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    uint N=off[SIZE-1],dest=off[lane]-k;
    for(uint h=st;h<en;h++)if(valid[h])ids[dest++]=h;
    barrier(CLK_LOCAL_MEM_FENCE);
    ulong wide=0;uint top=0;
    BODY
    __local ulong red[SIZE];__local uint high[SIZE];
    red[lane]=wide;high[lane]=top;
    for(uint d=SIZE/2;d;d>>=1){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<d){
            ulong prev=red[lane];
            red[lane]+=red[lane+d];high[lane]+=high[lane+d]+(red[lane]<prev);
        }
    }
    if(!lane){
        __global uint *r=out+4*id;
        r[0]=N;r[1]=red[0];r[2]=red[0]>>32;r[3]=high[0];
    }
}
"""
pairs=r"""
    for(uint j=first+lane;j<end;j+=SIZE){
        uint x=ids[j/N],y=ids[j%N];
        CASE2
        DEFS
        for(uint a=0;a<N;a++){
            uint z=ids[a];ulong v=0;
            CASE3
            ADD(v);
            SSTEP
        }
        SAFTER
    }
"""
quads=r"""
    __local uint cand[2048],nc;
    for(uint lo=first;lo<end;lo+=2048){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(!lane)nc=0;
        barrier(CLK_LOCAL_MEM_FENCE);
        for(uint j=lo+lane;j<min(end,lo+2048);j+=SIZE){
            uint x=ids[j/N],y=ids[j%N];
            if(!(x&~y))cand[atomic_inc(&nc)]=x|(y<<16);
        }
        barrier(CLK_LOCAL_MEM_FENCE);
        for(uint j=lane;j<nc*N;j+=SIZE){
            uint pair=cand[j/N],x=pair&65535,y=pair>>16,w=ids[j%N];
            if((x&~w)&&(w&~y))continue;
            ulong v=0;
            for(uint iz=0;iz<N;iz++){
                uint z=ids[iz];
                CASE4
            }
            ADD(v);
        }
    }
"""
def make():
    spec=formulas()
    code=''
    for n,s in [('pairs',pairs),('quads',quads)]:
        for k,v in spec.items():s=s.replace(k,v)
        code+=common.replace('KNAME',n).replace('BODY',s)
    Path('seven.cl').write_text(code)
    return code
if __name__=='__main__':make()
