"""Use the existing four/five-vertex cover identities on selected marked degrees."""
from color_code import poly,p3
from five_table import classify
from twelve_code import decode
choices={4:[(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(2,2)],5:[(0,0),(1,0),(1,1),(2,0),(2,1),(3,0)]}
def generate(t):
    assert t in choices
    d=8-t;L=(d+1)*(t+1)
    if t==4:assert 219*4096**2<1<<32
    else:
        assert sum(classify(5)[1].values())*4096**2<1<<32
    choice=''.join(f'if(l=={l} && r=={r})which={i};'for i,(l,r)in enumerate(choices[t]))
    small=''
    if t==5:
        small='if(lane==0){'+p3()+'''
            for(uint k=0;k<4;k++)shortside[k]=z3[k];
        }
        barrier(CLK_LOCAL_MEM_FENCE);
        '''
    kernel=r"""
#pragma OPENCL EXTENSION cl_khr_int64_base_atomics : enable
#define SZ 128
#define STRIPES 32
#define ARM ARM_SIZE
#define LEN LENGTH
__kernel void prof(__global const uint* atlas,__global const uint* primes,
                     __global ulong* total,uint m){
    uint lane=get_local_id(0),idx=get_group_id(0),full=(1U<<m)-1;
    __global const uint* row=atlas+(m+3)*idx,*pred=row+3;
    ulong w=((ulong)row[1]<<32)|row[2];
    __local ushort f[4096],ids[4096];
    __local uchar ok[4096];
    __local uint cnt;
    __local ulong red[(ARM+1)*SZ],shortside[4];
    if(lane==0){f[0]=1;ok[0]=1;ids[0]=0;cnt=1;}
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint k=0;k<m;k++){
        uint bit=1U<<k,below=pred[k];
        for(uint a=lane;a<bit;a+=SZ){
            uint s=a+bit;
            f[s]=f[a]+f[a&~below];
            ok[s]=ok[a]&&!(below&~a);
            if(ok[s])ids[atomic_inc(&cnt)]=s;
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    uint N=cnt;
    if(lane<5){
        uint p=primes[lane];
        atom_add(total+(RECORDS*LEN*5+lane)*STRIPES+(idx&(STRIPES-1)),w%p);
    }
    for(uint v=0;v<m;v++){
        uint bit=1U<<v,up=0;
        for(uint j=0;j<m;j++)if(pred[j]&bit)up|=1U<<j;
        uint l=popcount(pred[v]),r=popcount(up),which=100;
        CHOICE
        if(which==100)continue;
        uint gamma=full^(bit|up);
        SMALL
        ulong zARM[ARM+1]={0};
        for(uint k=lane;k<N*N;k+=SZ){
            uint x=ids[k/N],y=ids[k%N];
            EXPRESSION
        }
        for(uint k=0;k<=ARM;k++)red[k*SZ+lane]=zARM[k];
        for(uint step=SZ/2;step;step>>=1){
            barrier(CLK_LOCAL_MEM_FENCE);
            if(lane<step)for(uint k=0;k<=ARM;k++)red[k*SZ+lane]+=red[k*SZ+lane+step];
        }
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<LEN*5){
            uint col=lane/5,i=col/(ARM+1),j=col%(ARM+1),p=primes[lane%5];
            ulong a=LEFT,b=red[j*SZ];
            ulong z=((w%p)*(a%p)%p)*(b%p)%p;
            atom_add(total+(which*LEN*5+lane)*STRIPES+(idx&(STRIPES-1)),z);
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
}
"""
    assert L*5<=128
    return decode+kernel.replace('ARM_SIZE',str(t)).replace('LENGTH',str(L)).replace('RECORDS',str(len(choices[t]))).replace('CHOICE',choice).replace('SMALL',small).replace('zARM','z'+str(t)).replace('EXPRESSION',poly(t)).replace('LEFT','red[(4-i)*SZ]'if t==4 else 'shortside[3-i]')
