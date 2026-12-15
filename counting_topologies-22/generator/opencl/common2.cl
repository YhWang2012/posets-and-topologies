#pragma OPENCL EXTENSION cl_khr_int64_base_atomics : enable
#define SZ 128
#define STRIPES 128
#define PER 32
inline ulong2 pluswide(ulong2 a,ulong2 b){
    ulong z=a.x+b.x;
    return (ulong2)(z,a.y+b.y+(z<a.x));
}
inline ulong2 mulwide(ulong a,ulong b){
    return (ulong2)(a*b,mul_hi(a,b));
}
inline ulong2 enlarge(ulong2 x,ulong a){
    return (ulong2)(x.x*a,x.y*a+mul_hi(x.x,a));
}
inline ulong residue(ulong2 a,uint p){
    ulong r=a.y%p;
    r=((r<<32)|(a.x>>32))%p;
    return ((r<<32)|(uint)a.x)%p;
}
__kernel void paircentral(__global const uint* atlas,__global const uint* primes,__global ulong* total,uint m,uint parts){
    uint lane=get_local_id(0),idx=get_group_id(0)/parts,full=(1U<<m)-1;
    __global const uint* row=atlas+(m+3)*idx;
    ulong w=((ulong)row[1]<<32)|row[2];
    __local ushort f[2048],ids[2048];
    __local uchar ok[2048];
    __local uint cnt,FH[2048];
    __local ulong2 red[2*SZ];
    if(!lane){f[0]=1;ok[0]=1;ids[0]=0;cnt=1;}
    barrier(CLK_LOCAL_MEM_FENCE);
    uint maximal=full;
    for(uint j=0;j<m;j++){
        uint bit=1U<<j,d=row[3+j];
        maximal&=~d;
        for(uint a=lane;a<bit;a+=SZ){
            uint h=a+bit;
            f[h]=f[a]+f[a&~d];
            ok[h]=ok[a]&&!(d&~a);
            if(ok[h])ids[atomic_inc(&cnt)]=h;
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    // All groups sharing a center must have exactly the same triangular indexing.
    // The order returned by local atomic_inc can vary across workgroups.
    if(parts>1 && !lane){
        uint h=0;
        for(uint a=0;a<=full;a++)if(ok[a])ids[h++]=a;
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    uint N=cnt;


    // FH(Y) = sum_{X subset Y} (f(X)+f(Q-X)).
    ulong e0=0;
    for(uint i=lane;i<N;i+=SZ){
        uint Y=ids[i],v=0;
        e0+=f[Y];
        for(uint j=0;j<N;j++){
            uint X=ids[j];
            if(!(X&~Y))v+=f[X]+f[full^X];
        }
        FH[Y]=v;
    }
    red[lane]=(ulong2)(e0,0);
    for(uint step=SZ/2;step;step>>=1){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<step)red[lane]+=red[lane+step];
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    uint e=red[0].x,k2=N*N+2U*e;
    ulong2 acc[6]={0};
    uint part=get_group_id(0)%parts;
    for(uint pair=part*SZ+lane;pair<N*(N+1)/2;pair+=SZ*parts){
        uint j=(uint)((sqrt(8.0f*pair+1.0f)-1.0f)*0.5f);
        if(j*(j+1)/2>pair)j--;
        if((j+1)*(j+2)/2<=pair)j++;
        uint i=pair-j*(j+1)/2,Y=ids[i],Z=ids[j],W=Y&Z;
        if(Z==W){uint tmp=Z;Z=Y;Y=tmp;}
        uint cy=0,cz=0;
        if((1U<<popcount(W))<=N){
            uint X=W;
            for(;;){
                if(ok[X]){cy+=f[Y&~X];cz+=f[Z&~X];}
                if(!X)break;
                X=(X-1)&W;
            }
        }else{
            for(uint k=0;k<N;k++){
                uint X=ids[k];
                if(!(X&~W)){cy+=f[Y&~X];cz+=f[Z&~X];}
            }
        }
        for(uint chain=0;chain<=((uint)(Y==W));chain++){
            uint D=N+(1-chain)*f[Y]+f[Z]+f[W];
            uint E=e+(1-chain)*(FH[Y]+cy)+FH[Z]+cz+FH[W];
            uint v[3]={1U,D,D*D+2U*E};
            uint factor=chain||i!=j?2U:1U;
            uint row0=0;
            #pragma unroll
            for(uint a=0;a<3;a++){
                #pragma unroll
                for(uint b=a;b<3;b++){
                    acc[row0]=pluswide(acc[row0],(ulong2)((ulong)(v[a]*factor)*v[b],0));row0++;
                }
            }
        }
    }
    for(int j=0;j<6;j++)acc[j]=enlarge(acc[j],k2);
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint base=0;base<6;base+=2){
        for(uint j=0;j<2;j++)red[j*SZ+lane]=acc[base+j];
        for(uint step=SZ/2;step;step>>=1){
            barrier(CLK_LOCAL_MEM_FENCE);
            for(uint z=lane;z<2*step;z+=SZ){
                uint t=z%step+z/step*SZ;
                red[t]=pluswide(red[t],red[t+step]);
            }
        }
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<10){
            uint p=primes[lane%5];
            atom_add(&total[(base*5+lane)*STRIPES+(idx%STRIPES)],(w%p)*residue(red[(lane/5)*SZ],p)%p);
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    if(lane<10 && !part){
        uint p=primes[lane%5];
        atom_add(&total[(30+lane)*STRIPES+(idx%STRIPES)],(w%p)*(lane<5?1UL:N)%p);
    }
}
