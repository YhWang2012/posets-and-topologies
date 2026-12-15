"""Encode homomorphisms from every seven-element poset using fixed vertices and stars."""
from forest import *
from functools import lru_cache
from math import factorial

def masks(E,k,L):
    return (sum(1<<i for i,x in enumerate(L)if(x,k)in E),
            sum(1<<i for i,x in enumerate(L)if(k,x)in E))
def encode(L,V,R,E,F):
    # For each remaining leaf use Hasse edges; two different components interact
    # solely through fixed vertices. All pivot and centre comparisons are retained.
    rel=tuple((i,j)for i,a in enumerate(L)for j,b in enumerate(L)if(a,b)in R)
    isolated=[];sums=[]
    for c,T in F:
        if c in L: continue
        if not T:
            isolated.append(masks(E,c,L))
            continue
        trial=[(c,T)]
        if len(T)==1:trial.append((T[0],(c,)))
        def part(a,S):
            lo,hi=masks(R,a,L)
            return (-bin(lo|hi).count('1'),lo,hi,tuple(sorted(masks(E,v,L+(a,))for v in S)))
        sums.append(min(part(a,T)for a,T in trial)[1:])
    assert len(isolated)+sum(1+len(T)for l,h,T in sums)==7-len(L)
    return rel,tuple(sorted(isolated)),tuple(sorted(sums))

def classify7(lookup=None):
    V=tuple(range(7));groups=defaultdict(Counter)
    stat=Counter()
    for line in Path('atlas7.tsv').read_text().splitlines():
        q,j,w,*z=map(int,line.split())
        R,E=edge_sets(z)
        # Prefer a cover of size <=3. Otherwise fix two vertices with
        # a residual star forest, then try covers of size 4 and so on.
        for s,allowed in ((2,0),(3,0),(2,2),(4,0)):
            cand=[]
            for L in combinations(V,s):
                edges=[(a,b)for a,b in E if a not in L and b not in L]
                if not allowed and edges:continue
                F=star(V,edges)
                if F is None:continue
                p=sum(bool(T)for c,T in F)
                if p>allowed:continue
                nr=sum((a,b)in R for a in L for b in L)
                cand.append((p,-nr,L,F))
            if not cand:continue
            n,h,*_=min(cand)
            trials=[]
            for a,b,H,F in cand:
                if (a,b)!=(n,h):continue
                for L in permutations(H):
                    if h<0 and (L[0],L[1])not in R:continue
                    rel,iso,sums=encode(L,V,R,E,F)
                    # Prefer dense prefixes, then a canonical ordering.
                    pref=tuple(-sum(i<k and j<k for i,j in rel)for k in range(3,s))
                    trials.append((pref,rel,iso,sums))
            pref,rel,iso,sums=min(trials)
            groups[s,rel,bool(n)][iso,sums]+=w
            if lookup is not None:
                key=((s,rel,bool(n)),(iso,sums))
                assert key not in lookup
                lookup[key]=(q,j,w)
            stat[s,n,-h]+=1
            break
        else:raise AssertionError(q)
    assert sum(stat.values())==2045
    assert sum(sum(t.values())for t in groups.values())==6129859
    print('cases',stat,flush=True)
    for k,T in sorted(groups.items()):
        print(k,len(T),sum(T.values()),'star types',len(set(v for a,b in T for v in b)),flush=True)
    return groups

from seven_code import form,common
from eight_code import chunks,cond,at,vs
def body(s,T,vector=False):
    sv=sorted(set(t for iso,comp in T for t in comp))
    names={a:'S'+str(i)for i,a in enumerate(sv)}
    ans=[]
    if sv:
        branch=defaultdict(list)
        for (l,h,sub),name in names.items():
            assert 1<=len(sub)<=2
            typ='ulong'
            ans.append(typ+' '+name+'=0;')
            E=[(j,s)for j in range(s)if l>>j&1]+[(s,j)for j in range(s)if h>>j&1]
            # The degree can reach three, requiring 33 bits.
            branch[cond(E)].append(name+'+=1UL*'+'*'.join(form(*v,vs)for v in sub)+';')
        ans.append('for(uint a=0;a<N;a++){uint '+vs[s]+'=ids[a];')
        for c,ls in sorted(branch.items()):ans+=['if('+c+'){',*ls,'}']
        ans.append('}')
    pol=Counter()
    for ix,((iso,comp),w) in enumerate(T.items()):
        assert len(iso)+sum(1+len(t)for l,h,t in comp)==7-s
        factors=[form(*v,vs)for v in iso]+[names[a]for a in comp]
        pol[tuple(sorted(factors))]+=w
        if vector:ans.append('vsum['+str(ix)+']+=1UL*'+'*'.join(factors)+';')
    assert vector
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

def one(ix,head,T):
    s,E,star=head
    name='vec%d'%ix;nt=len(T)
    c=common[common.index('__kernel'):common.index('    ulong wide=0;')]
    c=c.replace('uint f[1024],ids[1024],off[SIZE]', 'ushort f[2048],ids[2048]; __local uint off[SIZE]').replace('valid[1024]','valid[2048]').replace('st=lane*8,en=min(st+8','st=lane*16,en=min(st+16')
    assert '1024'not in c

    c=c.replace('KNAME',name).replace('__global uint *out','__global ulong *out')
    c=c.replace('uint id=base+get_group_id(0)','uint id=get_group_id(0)')
    c+=r"""
    ulong vsum[LEN]={0};
    BODY
    __local ulong red[LEN*SIZE];
    for(uint h=0;h<LEN;h++)red[h*SIZE+lane]=vsum[h];
    for(uint d=SIZE/2;d;d>>=1){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<d){
            for(uint h=0;h<LEN;h++)red[h*SIZE+lane]+=red[h*SIZE+lane+d];
        }
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    if(lane<LEN)out[lane*base+id]=red[lane*SIZE];
}
""".replace('LEN',str(nt)).replace('BODY',inner(s,E,T,True))
    return name,c
if __name__=='__main__':classify7()
