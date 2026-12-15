"""Coefficient kernels for upper extensions with a marked vertex in the core."""
from five_table import classify
from collections import Counter
from seven_code import form
from itertools import product
def poly(t):
    assert t in (4,5)
    spec,cyc=classify(t)
    lines=[]
    tag=lambda lo,hi:f'v{lo}{hi}'
    for lo,hi in sorted(set(p for T in spec.values()for term in T for p in term)):
        l=['0U','x','y','(x|y)'][lo];u=['full','x','y','(x&y)'][hi]
        name=tag(lo,hi)
        lines.append(f'uint {name}a=({l}&bit)?0U:f[({u}&gamma)&~{l}];')
        lines.append(f'uint {name}b=f[{u}&~{l}]-{name}a;')
    typ='uint' if t==4 else 'ulong'
    suf='U'if t==4 else 'UL'
    for k in range(t-1):lines.append(f'{typ} r{k}=0;')
    for flag in (0,1):
        if flag:lines.append('if(!(x&~y)){')
        for k in range(t-1):
            pol=Counter()
            for term,w in sorted(spec[flag].items()):
                for pat in product(range(2),repeat=t-2):
                    if sum(pat)==k:
                        pol[tuple(sorted(tag(*p)+'ab'[q]for p,q in zip(term,pat)))]+=w
            lines.append('r'+str(k)+'+='+'+'.join(str(w)+suf+'*('+'*'.join(term)+')' if t==4 else str(w)+suf+'*'+'*'.join(term)for term,w in sorted(pol.items()))+';')
    if t==5:
        assert sum(cyc.values())*2048**2<1<<32
        lines.append(r"""
        uint c0=0,c1=0,c2=0;
        for(uint h=0;h<N;h++){
            uint z=ids[h];
            if(z&~y)continue;
            uint l=x|z;
            uint a=(l&bit)?0U:f[gamma&~l];
            uint b=f[full^l]-a;
            a*=PB;b*=PB;
            if(!(x&~z)){
                uint u=(x&bit)?0U:f[z&gamma&~x];
                a+=PA*u;b+=PA*(f[z^x]-u);
            }
            if(z&bit){c1+=a;c2+=b;}else{c0+=a;c1+=b;}
        }
        uint a=(x&bit)?0U:f[y&gamma&~x],b=f[y^x]-a;
        r0+=(ulong)a*c0;
        r1+=(ulong)b*c0+(ulong)a*c1;
        r2+=(ulong)b*c1+(ulong)a*c2;
        r3+=(ulong)b*c2;
        """.replace('PA',str(cyc[0])+'U').replace('PB',str(cyc[1])+'U'))
    lines.append('}')
    lines.append('uint shift=((x&bit)!=0)+((y&bit)!=0);')
    for j in range(t+1):
        vals=['r'+str(j-b)if 0<=j-b<=t-2 else '0'for b in range(3)]
        lines.append(f'z{t}[{j}]+=shift==0?{vals[0]}:shift==1?{vals[1]}:{vals[2]};')
    return '{\n'+'\n'.join(lines)+'\n}'
def p3():
    return r"""
    ulong A=f[gamma],D=N-A,h0=0,h1=0,h2=0,j0=0,j1=0,j2=0,j3=0;
    for(uint i=0;i<N;i++){
        uint z=ids[i];uint a=f[z&gamma],b=f[z]-a;
        uint c=(z&bit)?0U:f[gamma&~z],d=f[full^z]-c;
        uint p=a+c,q=b+d;
        if(z&bit){h1+=a;h2+=b;j1+=p*p;j2+=2*p*q;j3+=q*q;}
        else{h0+=a;h1+=b;j0+=p*p;j1+=2*p*q;j2+=q*q;}
    }
    ulong z3[4]={A*A*A+6*A*h0+3*j0,3*A*A*D+6*(A*h1+D*h0)+3*j1,
      3*A*D*D+6*(A*h2+D*h1)+3*j2,D*D*D+6*D*h2+3*j3};
    """
def body(d,u,whole):
    assert d in (3,4,5) and u in (5,6)
    assert not whole or u==5
    L=(d+1)*(u+1 if whole else 1)
    terms=[]
    if d==3:terms.append(p3())
    else:
        ds=sorted({d,u}if whole else {d})
        for t in ds:terms.append(f'ulong z{t}[{t+1}]={{0}};')
        terms.append('for(uint k=lane;k<N*N;k+=SZ){uint x=ids[k/N],y=ids[k%N];')
        for t in ds:terms.append(poly(t))
        terms.append('}')
        for t in ds:
            terms.append(f"""
            for(uint k=0;k<={t};k++)red[k*SZ+lane]=z{t}[k];
            for(uint span=SZ/2;span;span>>=1){{
                barrier(CLK_LOCAL_MEM_FENCE);
                if(lane<span)for(uint k=0;k<={t};k++)red[k*SZ+lane]+=red[k*SZ+lane+span];
            }}
            barrier(CLK_LOCAL_MEM_FENCE);
            for(uint k=0;k<={t};k++)z{t}[k]=red[k*SZ];
            barrier(CLK_LOCAL_MEM_FENCE);
            """)
    for t in sorted({d,u}if whole else {d}):
        terms.append(f"""
        if(CHECK){{
            ulong sum=0;
            for(uint k=0;k<={t};k++)sum+=z{t}[k];
            if(sum!=read64(tab+{2*t-5}))atomic_inc(err);
        }}
        """.replace('CHECK','1'if d==3 else 'lane==0'))
    left='z'+str(d)+'['+str(d)+'-i]'
    right='z5[j]%p' if whole else 'read64(tab+5)%p'if u==5 else 'read96(tab+7,p)'
    cols=u+1 if whole else 1
    terms.append(r"""
    LOOP{
        uint h=k%5,g=k/5,i=g/COLS,j=g%COLS,p=primes[h];
        ulong val=((w%p)*(LEFT%p)%p)*(RIGHT)%p;
        uint off=(((l*m+r)*LEN)*5+k)*STRIPES+(idx&(STRIPES-1));
        atom_add(total+off,val);
    }
    """.replace('LOOP','for(uint k=0;k<LEN*5;k++)'if d==3 else 'for(uint k=lane;k<LEN*5;k+=SZ)').replace('LEFT',left).replace('RIGHT',right).replace('COLS',str(cols)))
    template=r"""
#pragma OPENCL EXTENSION cl_khr_int64_base_atomics : enable
#define SZ 128
#define STRIPES 128
#define LEN LENGTH
inline ulong read64(__global const uint* x){return ((ulong)x[1]<<32)|x[0];}
inline ulong read96(__global const uint* x,uint p){return ((((read64(x+1)%p)<<32)|x[0])%p);}
__kernel void color(__global const uint* atlas,__global const uint* table,
    __global const uint* primes,__global ulong* total,__global uint* err,uint m,uint cap){
    uint lane=get_local_id(0),idx=get_group_id(0),full=(1U<<m)-1;
    __global const uint *row=atlas+idx*(m+3),*pred=row+3,*tab=table+idx*10;
    ulong w=((ulong)row[1]<<32)|row[2];
    __local uint f[2048],ids[2048],cnt;
    __local uchar valid[2048];
    __local ulong red[6*SZ];
    if(!lane){f[0]=1;valid[0]=1;ids[0]=0;cnt=1;}
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint i=0;i<m;i++){
        uint bit=1U<<i,below=pred[i];
        for(uint a=lane;a<bit;a+=SZ){
            uint s=a+bit;
            f[s]=f[a]+f[a&~below];
            valid[s]=valid[a]&&!(below&~a);
            if(valid[s])ids[atomic_inc(&cnt)]=s;
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    uint N=cnt;
    if(!lane && tab[0]!=N)atomic_inc(err);
    MARKLOOP{
        uint bit=1U<<v,up=0;
        for(uint j=0;j<m;j++)if(pred[j]&bit)up|=1U<<j;
        uint l=popcount(pred[v]),r=popcount(up);
        if(l+r>cap)continue;
        uint gamma=full^(bit|up);
        BODY
    }
}
"""
    return template.replace('LENGTH',str(L)).replace('MARKLOOP','for(uint v=lane;v<m;v+=SZ)'if d==3 else 'for(uint v=0;v<m;v++)').replace('BODY','\n'.join(terms))
