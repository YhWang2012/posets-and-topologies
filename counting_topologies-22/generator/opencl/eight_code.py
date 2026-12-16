"""Generate OpenCL sums over all 8-point source orders. Targets are J(Q), |Q| <= 9."""
from eight_groups import *
from seven_code import common,form
from eleven_six import factor
from math import gcd
from functools import reduce

vs='xyzwv'
def cond(E):
    return '&&'.join('!('+vs[a]+'&~'+vs[b]+')'for a,b in sorted(E))or '1'
def at(E,i):
    return cond([t for t in E if max(t)==i])

def chunks(T,lim,stars):
    block=Counter();sv=set()
    for term,w in sorted(T.items(),key=lambda it:(it[0][1][::-1],it[0][0])):
        p=set(term[1])
        if len(block)>=lim or len(sv|p)>stars:
            yield block
            block=Counter();sv=set()
        block[term]=w;sv.update(p)
    if block:yield block

def emit(L,degree):
    # Each monomial before its coefficient is <= 512**degree. Factor out
    # the gcd in each block and scale back with both halves of a 64x64 product.
    cap=(1<<(64-9*degree))-1
    subtotal=sum(L.values());factor0=reduce(gcd,L.values())
    if subtotal//factor0<=cap:
        poly=Counter({t:w//factor0 for t,w in L.items()})
        expr=factor(poly)
        if factor0==1:return 'ADD('+expr+');'
        return 'SCALED('+str(factor0)+'UL,'+expr+');'
    part=Counter();tot=0;ans=[]
    for k,w in sorted(L.items(),key=lambda it:(it[1],it[0])):
        if part and (tot+w)//gcd(g,w)>cap:
            ans.append(emit(part,degree));part=Counter();tot=0
        g=gcd(g,w) if tot else w
        part[k]+=w;tot+=w
    if part:ans.append(emit(part,degree))
    return '\n'.join(ans)

def body(s,T,vector=False):
    sv=sorted(set(t for iso,comp in T for t in comp))
    names={a:'S'+str(i)for i,a in enumerate(sv)}
    ans=[]
    if sv:
        branch=defaultdict(list)
        for (l,h,sub),name in names.items():
            assert 1<=len(sub)<=3
            typ='ulong' if len(sub)>=3 else 'uint'
            ans.append(typ+' '+name+'=0;')
            E=[(j,s)for j in range(s)if l>>j&1]+[(s,j)for j in range(s)if h>>j&1]
            # A one-, two- or three-leaf product takes at most 28 bits.
            branch[cond(E)].append(name+'+='+'*'.join(form(*v,vs)for v in sub)+';')
        ans.append('for(uint a=0;a<N;a++){uint '+vs[s]+'=ids[a];')
        for c,ls in sorted(branch.items()):ans+=['if('+c+'){',*ls,'}']
        ans.append('}')
    pol=Counter()
    for ix,((iso,comp),w) in enumerate(T.items()):
        assert len(iso)+sum(1+len(t)for l,h,t in comp)==8-s
        factors=[form(*v,vs)for v in iso]+[names[a]for a in comp]
        pol[tuple(sorted(factors))]+=w
        if vector:ans.append('vsum['+str(ix)+']+=1UL*'+'*'.join(factors)+';')
    if not vector:ans.append(emit(pol,8-s))
    return '\n'.join(ans)

def inner(s,E,T,vector=False):
    lines=[]
    if s==2:
        lines.append('for(uint j=first+lane;j<end;j+=SIZE){uint x=ids[j/N],y=ids[j%N];')
        if E:lines.append('if(x&~y)continue;')
    else:
        lines.append('__local uint cand[1024],nc;')
        lines.append('for(uint lo=first;lo<end;lo+=1024){')
        if E:
            assert (0,1)in E
            lines.append(r"""
            barrier(CLK_LOCAL_MEM_FENCE);
            if(!lane)nc=0;
            barrier(CLK_LOCAL_MEM_FENCE);
            for(uint j=lo+lane;j<min(end,lo+1024);j+=SIZE){
                uint x=ids[j/N],y=ids[j%N];
                if(!(x&~y))cand[atomic_inc(&nc)]=x|(y<<16);
            }
            barrier(CLK_LOCAL_MEM_FENCE);
            for(uint j=lane;j<nc*N;j+=SIZE){
                uint pair=cand[j/N],x=pair&65535,y=pair>>16,z=ids[j%N];
            """)
        else:
            lines.append(r"""
            for(uint j=lane;j<min(end-lo,1024U)*N;j+=SIZE){
                uint pair=lo+j/N,x=ids[pair/N],y=ids[pair%N],z=ids[j%N];
            """)
        for v in range(2,s):
            if v>=3:lines.append('for(uint j'+str(v)+'=0;j'+str(v)+'<N;j'+str(v)+'++){uint '+vs[v]+'=ids[j'+str(v)+'];')
            if at(E,v)!='1':lines.append('if(!('+at(E,v)+'))continue;')
    lines.append(body(s,T,vector))
    lines.append('}'*(s-1))
    return '\n'.join(lines)

def make8():
    groups=classify8()
    boiler=r"""
#define SCALED(a,b) do { ulong unit=(b); ADD(unit*(a)); top+=(uint)mul_hi(unit,(ulong)(a)); } while(0)
""" + common.replace('[1024]','[512]').replace('lane*8,en=min(st+8','lane*4,en=min(st+4')
    bundle=[];weight=0;id=0
    for (s,E,star),T in sorted(groups.items()):
        for part in chunks(T,580 if not star else 500,68):
            assert part
            name='h%d_%03d'%(s,id)
            code=boiler.replace('KNAME',name).replace('BODY',inner(s,E,part))
            weight+=sum(part.values())
            bundle.append((name,code))
            id+=1
    print('kernels',id,'bytes',sum(len(s)for n,s in bundle),'mass',weight,flush=True)
    assert weight==431723379
    return bundle
if __name__=='__main__':
    for name,code in make8():
        print(name,len(code))
