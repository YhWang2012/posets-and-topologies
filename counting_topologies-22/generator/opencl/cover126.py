"""Separate the three unrestricted ideals from terms that require a nested pair."""
from eleven_six import *
from twelve_code import decode
from pathlib import Path
def improve():
    groups=classify(6)
    assert sum(sum(t.values())for t in groups.values())==130023
    free=groups.pop((3,0,()))
    assert free=={((0,3),(0,5),(0,7)):360,((0,1),(0,6),(0,6)):180,((0,3),(0,7),(0,7)):180,((0,1),(0,2),(0,4)):120,((0,3),(0,5),(0,6)):120,((0,7),(0,7),(0,7)):20}
    twos=[];threes=[]
    for (k,m,r),terms in sorted(groups.items()):
        pol=Counter()
        for term,w in terms.items():addmon(pol,[form(*a)for a in term],w)
        if k==2:
            twos.append('if('+cond(r)+') partial+='+factor(pol)+';')
        else:
            assert k==3 and (0,1)in r
            threes.append('if('+cond(set(r)-{(0,1)})+') partial+='+factor(pol)+';')
    main=r"""
    __local uint pairs[2048],num;
    for(uint low=first;low<end;low+=2048){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(!lane)num=0;
        barrier(CLK_LOCAL_MEM_FENCE);
        for(uint j=low+lane;j<min(end,low+2048);j+=SIZE){
            uint ix=j/N,iy=j%N,x=ids[ix],y=ids[iy];
            ulong partial=0;
            TWO
            if(!(x&~y))pairs[atomic_inc(&num)]=x|(y<<16);
            if(ix<=iy){
                uint i=f[x&y],a=f[x],b=f[y];ulong ii=i*i,ab=a*b;
                for(uint iz=iy;iz<N;iz++){
                    uint z=ids[iz],h=f[x&z],k=f[y&z],ell=f[x&y&z],c=f[z];
                    ulong t=720UL*(ell*(ulong)(i*(h+k)+h*k)+ab*c+(ulong)i*h*k)
                        +360UL*((ulong)a*k*k+(ulong)b*h*h+ii*c+(ulong)(i+h+k)*ell*ell)
                        +120UL*ell*ell*ell;
                    if(ix==iy)t/=iz==iy?6UL:2UL;
                    else if(iy==iz)t>>=1;
                    partial+=t;
                }
            }
            ADD(partial);
        }
        barrier(CLK_LOCAL_MEM_FENCE);
        for(uint j=lane;j<num*N;j+=SIZE){
            uint t=pairs[j/N],x=t&65535,y=t>>16,z=ids[j%N];ulong partial=0;
            THREE
            ADD(partial);
        }
    }
"""
    body=main.replace('TWO','\n'.join(twos)).replace('THREE','\n'.join(threes))
    code=common.replace('KNAME','six').replace('BODY',body).replace('[1024]','[2048]').replace('lane*8,en=min(st+8','lane*16,en=min(st+16')

    assert (130023+5*sum(free.values()))*3072**4<1<<64
    assert 130023*4096**6<1<<96 and 4096*3**12<1<<32
    code=code.replace('uint f[2048],ids[2048],off[SIZE]','ushort f[4096],ids[4096]; __local uint off[SIZE]').replace('valid[2048]','valid[4096]')
    code=code.replace('st=lane*16,en=min(st+16','st=lane*32,en=min(st+32')
    assert 'ushort f[4096]' in code and 'lane*32' in code
    code=code.replace('__global uint *out','__global ulong *out')
    code=code[:code.index('        __global uint *r=out+4*id;')]+r"""
        __global ulong *r=out+3*idx;
        atom_add(&r[0],red[0]&0xffffffffUL);
        atom_add(&r[1],red[0]>>32);
        atom_add(&r[2],(ulong)high[0]);
    }
}
"""
    return decode+Path('six126.cl').read_text()+code
