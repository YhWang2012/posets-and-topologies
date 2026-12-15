#pragma OPENCL EXTENSION cl_khr_int64_base_atomics : enable
// Each 64-thread group deals with one partial order, already topologically sorted.
// An ideal is the union of a low six-bit mask and a remaining high mask.
#define STRIPES 128
#define VALUES 320
#define BUCKETS (VALUES*STRIPES)
#define MODS 5
inline uint maskindex(uint s){return 31-clz(s&-s);}
inline uint shape6(uint U,__global const uint *p,__constant const uchar *extract){
    uint v=U&(U-1),lo=(U&63)<<6,hi=U&~63u,k=popcount(U&63),x=0;
    #pragma unroll
    for(uint i=1;i<6;i++){
        uint pred=p[maskindex(v)];
        uint code=extract[lo+(pred&63)]|((uint)extract[hi+(pred>>6)]<<k);
        x|=code<<((i*(i-1))>>1);
        v&=v-1;
    }
    return x;
}
inline uint powmod(uint a,uint n,uint p){
    ulong v=a,w=1;
    while(n){
        if(n&1)w=w*v%p;
        n>>=1;
        if(n)v=v*v%p;
    }
    return w;
}
__kernel void frontier(
     __global const uint *atlas, __global const uint *primes, __global const uint *keys,
     __constant const uint *sup, __constant const uchar *extract, __global const uint *K,
     __global ulong *sum, uint m, uint kind, uint r, uint copies, uint scaled){
    uint id=get_group_id(0),q=get_local_id(0);
    __global const uint* row=atlas+id*(m+3);
    __global const uint* p=row+3;
    uint tail=m-6,full=(1U<<m)-1,top=q<<6;
    __local uint ok[64],nc[64],weight[15];
    uint d=0,g=0,zero=0;
    for(uint a=q;a;a&=a-1)d|=p[maskindex(a)];
    for(uint a=top&full;a;a&=a-1)g|=p[maskindex(a)];
    uint valid=q<(1U<<tail)&&!(g&~(top|63U));
    ok[q]=!(d&~q)?1U<<(q&31):0;
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint h=16;h;h>>=1){
        if((q&31)<h)ok[q]|=ok[q+h];
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    uint a=(g&63)*2,lo=valid?(ok[0]&sup[a]):0,hi=valid?(ok[32]&sup[a+1]):0;
    nc[q]=popcount(lo)+popcount(hi);
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint h=32;h;h>>=1){
        if(q<h)nc[q]+=nc[q+h];
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    uint N=nc[0],tag=row[0]&(STRIPES-1);
    if(q<5){
        uint mod=primes[q];
        ulong W=scaled?(((ulong)row[1]<<32)|row[2]):row[2];
        W%=mod;
        atom_add(&sum[(q*VALUES+318)*STRIPES+tag],W);
        atom_add(&sum[(q*VALUES+319)*STRIPES+tag],W*N%mod);
        ulong x=0;
        if(kind==0){
            x=powmod(N,r,mod);
        }else{
            for(int j=3;j>=0;j--)x=((x<<32)|K[4*id+j])%mod;
        }
        x=x*W%mod;
        for(uint n=0;n<copies;n++){
            weight[5*n+q]=x;
            if(n+1<copies)x=x*N%mod;
        }
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    if(!valid|| (kind && g))return;
    uint cut=tail-popcount(q);
    // sup[128..141] are cardinality masks for subsets of a six-element set.
    lo&=sup[128+2*cut];hi&=sup[129+2*cut];
    for(uint h=0;h<2;h++){
        for(uint x=h?hi:lo;x;x&=x-1){
            uint b=32*h+maskindex(x);
            if(kind){
                for(uint y=b;y;y&=y-1)zero|=p[maskindex(y)];
                if(zero){zero=0;continue;}
            }
            uint U=full^(top|b);
            uint k=keys[shape6(U,p,extract)];
            if(k>=318)k=318; // Invalid triangles alter the independently checked mass.
            for(uint j=0;j<5*copies;j++)
                atom_add(&sum[(j*VALUES+k)*STRIPES+tag],(ulong)weight[j]);
        }
    }
}
