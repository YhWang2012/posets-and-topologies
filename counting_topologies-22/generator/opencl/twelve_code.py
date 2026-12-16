"""GPU decoding of a streamed 12-point catalog and a fused K4 / 3-extra kernel."""
from eleven import kit3
from five_table import classify
from seven_code import form,cond
from pathlib import Path
decode=r"""
__kernel void decode(__global const uint* parents,__global const ulong* words,__global uint* output,
                    uint start,uint count,uint base){
    uint t=get_global_id(0);if(t>=count)return;
    ulong word=words[t];uint id=word&0x3ffffffUL;
    __global const uint *r=parents+(id-start)*14;
    __global uint *o=output+t*15;
    ulong g=(((ulong)r[1]<<32)|r[2])*(12UL*(word>>37));
    o[0]=base+t;o[1]=g>>32;o[2]=g;
    for(uint j=0;j<11;j++)o[3+j]=r[3+j];
    o[14]=(word>>26)&2047;
}
"""
def kernel():
    code=kit3()
    code=code.replace('CATS 1152','CATS 728')
    code=code.replace('b*12+d)*8','b*13-b*(b-1)/2+d)*8')
    code=code.replace('__local uint ids[2048],f[2048],e[2048],n;','__local ushort ids[4096],f[4096];__local uint e[4096],n;')
    code=code.replace('valid[2048]','valid[4096]')
    code=code.replace('__global const uint *tab','__global uint *tab')
    lo=code.index('    if(lane<5){')
    hi=code.index('    for(uint j=lane;j<CATS',lo)
    code=code[:lo]+code[hi:]
    insertion=code.index('    for(uint j=lane;j<N;j+=SZ)')
    g,cycles=classify(4)
    assert not cycles
    terms=[]
    for h,z in sorted(g.items()):
        terms.append('if(!(x&~y)){' if h else '{')
        for term,w in z.items():
            terms.append('u+='+str(w)+'UL*'+'*'.join(form(*f) for f in term)+';')
        terms.append('}')
    block=r"""
    __local ulong reduced[SZ];
    ulong u=0;
    for(uint j=lane;j<N*N;j+=SZ){
        uint x=ids[j/N],y=ids[j%N];
        TERMS
    }
    reduced[lane]=u;
    for(uint i=SZ/2;i;i>>=1){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<i)reduced[lane]+=reduced[lane+i];
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    if(lane<5){
        uint p=ps[lane];
        ulong w=(((ulong)core[1]<<32)|core[2])%p;
        wt[lane*cnt+pos]=(reduced[0]%p)*w%p;
    }
    if(!lane){
        tab[2*(pos+start)]=reduced[0];
        tab[2*(pos+start)+1]=reduced[0]>>32;
    }
""".replace('TERMS','\n'.join(terms))
    code=decode+code[:insertion]+block+code[insertion:]
    assert 'b*13-b*(b-1)/2+d' in code and 'ushort ids[4096]'in code
    assert '2048' not in code
    Path('twelve.cl').write_text(code)
    return code
