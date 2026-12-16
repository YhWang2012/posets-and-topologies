#pragma OPENCL EXTENSION cl_khr_int64_base_atomics : enable
#define SIZE 128
#define CATS 507
#define MARK 144
#define ALL 656
#define STRIPES 32
#define CAP 1048576
// One pass elects a dual orientation by the multiset of strict predecessor counts.
// The scale factors belong to the generator records and need not agree under duality.
__kernel void select6(__global const uint *a, __global uint *dual, __global uint *kind,
           __global uint *jobs,__global uint *count,__global ulong *raw,
           uint m,uint fold,uint bottom,uint middle,uint top){
    const uint i=get_group_id(0),lane=get_local_id(0),full=(1u<<m)-1;
    __global const uint *row=a+i*(m+3);
    __global const uint *p=row+3;
    __global uint *out=dual+i*(m+3);
    __local uint sizes[12],take;
    __local uchar valid[4096];
    __local uint number[SIZE],start;
    if(lane<m){
        uint U=0;
        for(uint j=0;j<m;j++)U|=((p[j]>>lane)&1)<<(m-1-j);
        out[3+m-1-lane]=U;
        sizes[lane]=popcount(U);
    }
    if(lane<3)out[lane]=row[lane];
    if(lane<3)raw[i*3+lane]=0;
    barrier(CLK_LOCAL_MEM_FENCE);
    if(!lane){
        ulong f=0,r=0;
        for(uint j=0;j<m;j++){
            f+=1UL<<(4U*popcount(p[j]));r+=1UL<<(4U*sizes[j]);
        }
        take=!fold||f==r?1U:f>r?2U:0U;
        kind[i]=take;
        valid[0]=1;
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    if(!take)return;
    uint total=!lane;
    for(uint h=0;h<m;h++){
        uint w=1u<<h,d=p[h];
        for(uint j=lane;j<w;j+=SIZE){
            uint ok=valid[j]&&!(d&~j);
            valid[w|j]=ok;total+=ok;
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    number[lane]=total;
    for(uint k=SIZE/2;k;k>>=1){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<k)number[lane]+=number[lane+k];
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    const uint n=number[0];
    if(n==full+1){
        if(!lane){raw[i*3]=bottom;raw[i*3+1]=middle;raw[i*3+2]=top;}
        return;
    }
    uint step=n<=144?n*n:n<=212?16384:n<=320?8192:n<=480?4096:n<=760?2048:1024;
    // Keep even a batch consisting entirely of wide lattices inside the job arena.
    uint limit=CAP/(uint)get_num_groups(0);
    step=max(step,(n*n+limit-1)/limit);
    uint part=(n*n+step-1)/step;
    if(!lane)start=atomic_add(count,part);
    barrier(CLK_LOCAL_MEM_FENCE);
    if(start+part>CAP)return;
    for(uint j=lane;j<part;j+=SIZE){
        uint k=(start+j)*3;
        jobs[k]=i;jobs[k+1]=j*step;jobs[k+2]=min(n*n,j*step+step);
    }
}

inline void record6(__global ulong *tot,uint at,uint mod,uint stripe,ulong val){
    atom_add(&tot[(5*at+mod)*STRIPES+stripe],val);
}

__kernel void collect6(__global const uint *a,__global const uint *dual,
       __global uint *kind,__global const ulong *raw,__global const uint *ps,
       __global ulong *tot,uint m,__global uint *err){
    uint ix=get_group_id(0),i=ix>>1,back=ix&1,lane=get_local_id(0);
    if(back>=kind[i])return;
    __global const uint *row=(back?dual:a)+i*(m+3);
    __global const uint *p=row+3;
    uint full=(1u<<m)-1,stripe=row[0]&(STRIPES-1);
    __local ushort f[4096],ids[4096];
    __local uchar ok[4096];
    __local uint n,bin[CATS],k2,val[5],wk[5];
    if(!lane){n=1;ids[0]=0;ok[0]=1;f[0]=1;}
    for(uint j=lane;j<CATS;j+=SIZE)bin[j]=0;
    if(lane<5){
        uint mod=ps[lane];
        ulong w=(((ulong)row[1]<<32)|row[2])%mod;
        ulong x=0;
        for(int j=2;j>=0;j--)x=(x*4294967296UL+raw[i*3+j])%mod;
        val[lane]=w;wk[lane]=x*w%mod;
        record6(tot,651,lane,stripe,w);
        record6(tot,652,lane,stripe,wk[lane]);
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint k=0;k<m;k++){
        uint bit=1u<<k,h=p[k];
        for(uint j=lane;j<bit;j+=SIZE){
            uint d=j+bit;
            f[d]=f[j]+f[j&~h];
            ok[d]=ok[j]&&!(h&~j);
            if(ok[d])ids[atomic_inc(&n)]=d;
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    uint N=n;
    if(!lane){
        if(N!=f[full]||!(raw[i*3]|raw[i*3+1]|raw[i*3+2]))atomic_or(err,1U);
        uint e=0;
        for(uint j=0;j<N;j++)e+=f[ids[j]];
        k2=N*N+2*e;
    }
    for(uint j=lane;j<N*N;j+=SIZE){
        uint A=ids[j/N],V=ids[j%N];
        if((A|V)!=full)continue;
        uint b=m-popcount(A),d=m-popcount(V);
        uint h=(b*13+d)*3;
        atomic_add(&bin[h],(uint)f[A]);
        atomic_add(&bin[h+1],(uint)f[A&V]);
        atomic_inc(&bin[h+2]);
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint j=lane;j<CATS;j+=SIZE){
        uint x=bin[j];
        if(x){
            for(uint z=0;z<5;z++)record6(tot,j,z,stripe,((ulong)x*wk[z])%ps[z]);
        }
    }
    if(lane<m){
        uint l=popcount(p[lane]),r=0;
        for(uint j=0;j<m;j++)r+=(p[j]>>lane)&1;
        for(uint z=0;z<5;z++)record6(tot,CATS+l*12+r,z,stripe,(ulong)wk[z]*k2%ps[z]);
    }
    if(lane<5){
        uint mod=ps[lane];
        record6(tot,653,lane,stripe,(ulong)val[lane]*N%mod);
        record6(tot,654,lane,stripe,(ulong)val[lane]*k2%mod);
        record6(tot,655,lane,stripe,(ulong)wk[lane]*k2%mod);
    }
}
