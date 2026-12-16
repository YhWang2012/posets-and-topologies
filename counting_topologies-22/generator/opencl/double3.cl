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
__kernel void capped33(__global const uint* atlas,__global const uint* primes,__global ulong* total,uint m,uint parts){
    uint lane=get_local_id(0),idx=get_group_id(0)/parts,full=(1U<<m)-1;
    __global const uint* row=atlas+(m+3)*idx;
    ulong w=((ulong)row[1]<<32)|row[2];
    __local ushort f[2048],ids[2048];
    __local uchar ok[2048];
    __local uint cnt;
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

    ulong e0=0,h0=0;
    for(uint i=lane;i<N;i+=SZ){
        uint x=ids[i],F=f[x],H=f[full^x],g=F+H;
        e0+=F;h0+=g*g;
    }
    red[lane]=(ulong2)(e0,h0);
    for(uint step=SZ/2;step;step>>=1){
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<step)red[lane]+=red[lane+step];
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    ulong e=red[0].x,k3=(ulong)N*N*N+6UL*N*e+3UL*red[0].y;
    ulong2 acc[10]={0};
    uint part=get_group_id(0)%parts;
    for(uint pair=part*SZ+lane;pair<N*(N+1)/2;pair+=SZ*parts){
        uint j=(uint)((sqrt(8.0f*pair+1.0f)-1.0f)*0.5f);
        if(j*(j+1)/2>pair)j--;
        if((j+1)*(j+2)/2<=pair)j++;
        uint i=pair-j*(j+1)/2,Y=ids[i],Z=ids[j],W=Y&Z;
        // Triangular enumeration. For a comparable pair the smaller image must come first.
        if(Z==W){uint tmp=Z;Z=Y;Y=tmp;}
        for(uint chain=0;chain<=((uint)(Y==W));chain++){
            uint D=N+(1-chain)*f[Y]+f[Z]+f[W];
            ulong ss=0,rr=0,m1=0,m2=0;
            for(uint k=0;k<N;k++){
                uint X=ids[k],F=f[X],H=f[full^X],g=F+H;
                uint a=!(X&~Y),b=!(X&~Z),c=a&b;
                a*=1-chain;
                uint V=f[X&W],top=F+V+(1-chain)*f[X&Y]+f[X&Z];
                uint ay=f[Y&~X],az=f[Z&~X];
                uint p=top+H,r=a*(g+V+ay),s=b*(g+V+az),t=c*(g+(1-chain)*ay+az+f[W&~X]);
                uint L=p+r+s+t;
                ss+=L;
                rr+=p*p+r*r+s*s+t*t;
                m1+=(1+a+b+c)*(N+H)*(N+H)+2U*g*top;
                m2+=(D+top)*(D+top)+2U*H*L;
            }
            ulong v[4]={k3,m1+2UL*D*e,m2+N*ss,(ulong)D*D*D+3UL*(D*ss+rr)};
            uint factor=chain||i!=j?2U:1U;
            uint row0=0;
            #pragma unroll
            for(uint a=0;a<4;a++){
                #pragma unroll
                for(uint b=a;b<4;b++){
                    acc[row0]=pluswide(acc[row0],mulwide(v[a]*factor,v[b]));row0++;
                }
            }
        }
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint base=0;base<10;base+=2){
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
        atom_add(&total[(50+lane)*STRIPES+(idx%STRIPES)],(w%p)*(lane<5?1UL:N)%p);
    }
}
