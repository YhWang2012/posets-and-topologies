#pragma OPENCL EXTENSION cl_khr_int64_base_atomics : enable
#define SZ 128
#define STRIPES 128
#define PAIRS 10
inline ulong2 add128(ulong2 a,ulong2 b){
    ulong lo=a.x+b.x;
    return (ulong2)(lo,a.y+b.y+(lo<a.x));
}
inline ulong residue(ulong2 a,uint p){
    ulong r=a.y%p;
    r=((r<<32)|(a.x>>32))%p;
    return ((r<<32)|(uint)a.x)%p;
}
__kernel void path3(__global const uint* atlas,__global const uint* primes,
                    __global ulong* total,uint m){
    uint lane=get_local_id(0),idx=get_group_id(0),full=(1U<<m)-1;
    __global const uint* row=atlas+(m+3)*idx;
    ulong w=((ulong)row[1]<<32)|row[2];
    __local ushort f[4096],ids[4096];
    __local uchar ok[4096];
    __local uint cnt;
    __local ulong2 red[PAIRS*SZ];
    if(lane==0){f[0]=1;ok[0]=1;ids[0]=0;cnt=1;}
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint k=0;k<m;k++){
        uint bit=1U<<k,below=row[3+k];
        for(uint a=lane;a<bit;a+=SZ){
            uint s=a+bit;
            f[s]=f[a]+f[a&~below];
            ok[s]=ok[a]&&!(below&~a);
            if(ok[s])ids[atomic_inc(&cnt)]=s;
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    uint N=cnt;
    ulong2 acc[PAIRS]={0};
    for(uint i=lane;i<N;i+=SZ){
        uint Y=ids[i],v=f[Y],D=N+v;
        ulong j=0,A=0,B=0,C=0,e=0,w2=0;
        for(uint q=0;q<N;q++){
            uint X=ids[q],F=f[X],H=f[full^X],t=f[X&Y],L=F+H;
            uint sub=!(X&~Y),U=f[Y&~X];
            uint r=D+F+t;
            uint chain=N*F+H*(L+t)+sub*((N+H)*L+H*U);
            e+=F;w2+=L*L;
            j+=F+sub*L;
            A+=(L+t)*(L+t)+sub*(L+U)*(L+U);
            B+=r*r+2U*chain;
            C+=(1+sub)*(N+H)*(N+H)+2U*(D*F+(F+t)*L);
        }
        ulong g[4]={(ulong)D*D*D+6UL*D*j+3UL*A,B,C,(ulong)N*N*N+6UL*N*e+3UL*w2};
        uint k=0;
        #pragma unroll
        for(uint a=0;a<4;a++){
            #pragma unroll
            for(uint b=a;b<4;b++){
                ulong2 prod=(ulong2)(g[a]*g[b],mul_hi(g[a],g[b]));
                acc[k]=add128(acc[k],prod);k++;
            }
        }
    }
    for(uint k=0;k<PAIRS;k++)red[k*SZ+lane]=acc[k];
    for(uint step=SZ/2;step;step>>=1){
        barrier(CLK_LOCAL_MEM_FENCE);
        for(uint z=lane;z<PAIRS*step;z+=SZ){
            uint off=z%step+(z/step)*SZ;
            red[off]=add128(red[off],red[off+step]);
        }
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    if(lane<(PAIRS+2)*5){
        uint k=lane/5,p=primes[lane%5];
        ulong value=(k<PAIRS)?residue(red[k*SZ],p):k==PAIRS?1UL:N;
        atom_add(total+lane*STRIPES+(idx%STRIPES),((w%p)*value)%p);
    }
}
