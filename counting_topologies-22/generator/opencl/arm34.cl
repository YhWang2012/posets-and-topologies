#pragma OPENCL EXTENSION cl_khr_int64_base_atomics : enable
#define SZ 64
#define CAP 256
#define PAIR 4096
#define STRIPES 128
inline ulong2 pluswide(ulong2 a,ulong2 b){
    ulong z=a.x+b.x;
    return (ulong2)(z,a.y+b.y+(z<a.x));
}
inline ulong residue(ulong2 a,uint p){
    ulong r=a.y%p;
    r=((r<<32)|(a.x>>32))%p;
    return ((r<<32)|(uint)a.x)%p;
}
#define UPDATE(ix,k,v) do{uint pos=5U*(ix)+(k); if(N<=CAP)atom_add(&hist[pos],(ulong)(v));else atom_add(&big[pos],(ulong)(v));}while(0)
__kernel void arm34(__global const uint *db,__global const uint *primes,
    __global ulong *total, __global ulong *scratch, uint m){
    uint id=get_group_id(0),lane=get_local_id(0);
    __global const uint *row=db+id*(m+3);
    __global ulong *big=scratch+id*(2048*5);
    ulong wt=((ulong)row[1]<<32)|row[2];
    uint full=(1U<<m)-1;
    __local ushort f[2048],ids[2048],index[2048];
    __local uchar valid[2048];
    __local uint cnt,npr,end,pairs[PAIR];
    __local ulong hist[CAP*5];
    __local ulong2 red[4*SZ];
    if(!lane){cnt=1;ids[0]=0;f[0]=1;valid[0]=1;index[0]=0;}
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint j=0;j<m;j++){
        uint bit=1U<<j,d=row[3+j];
        for(uint a=lane;a<bit;a+=SZ){
            uint z=a+bit;
            f[z]=f[a]+f[a&~d];
            valid[z]=valid[a]&&!(d&~a);
            if(valid[z]){
                uint ix=atomic_inc(&cnt);
                ids[ix]=z;index[z]=ix;
            }
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    uint N=cnt;
    for(uint ix=lane;ix<5*N;ix+=SZ){
        if(N<=CAP)hist[ix]=0;else big[ix]=0;
    }
    barrier(CLK_LOCAL_MEM_FENCE|CLK_GLOBAL_MEM_FENCE);
    ulong none[5]={0};
    for(uint i=lane;i<N;i+=SZ){
        uint x=ids[i],F=f[x],H=f[full^x];
        ulong one[5]={0};
        for(uint j=0;j<N;j++){
            uint y=ids[j],G=f[y],J=f[full^y],I=f[x&y],U=f[full^(x|y)];
            uint L=f[y&~x],R=f[x&~y];
            NONE
            ONE
            uint t=index[x|y];
            BOTH
        }
        for(uint b=1;b<5;b++)UPDATE(i,b,one[b]);
    }
    for(uint b=0;b<5;b++)UPDATE(0,b,none[b]);
    barrier(CLK_LOCAL_MEM_FENCE|CLK_GLOBAL_MEM_FENCE);
    ulong2 result[20]={0};
    uint fits=0;
    for(uint begin=0;begin<N;begin+=SZ){
        uint active=begin+lane<N,Y=active?ids[begin+lane]:0,V=f[Y],D=N+V;
        ulong e=0,w2=0,a0=0,a1=0,a2=0,s0=0,h[5]={0};
        if(active){
            for(uint ix=0;ix<N;ix++){
                uint x=ids[ix],F=f[x],H=f[full^x],L=F+H;
                uint bx=f[x&Y],sub=!(x&~Y),ax=sub*f[Y&~x];
                uint v=D+F+bx;
                e+=F;w2+=L*L;
                s0+=F+sub*L;
                a0+=(L+bx)*(L+bx)+sub*(L+ax)*(L+ax);
                a1+=v*v+2U*(N*F+H*(L+bx)+sub*((N+H)*L+H*ax));
                a2+=(1+sub)*(N+H)*(N+H)+2U*(D*F+(F+bx)*L);
                if(sub){
                    for(uint b=0;b<5;b++)h[b]+=N<=CAP?hist[5*ix+b]:big[5*ix+b];
                }
                STAR
            }
            ALL
        }
        uint lo=0;
        do{
            if(!fits){
                barrier(CLK_LOCAL_MEM_FENCE);
                if(!lane){
                    uint r=lo,k=0;
                    while(r<N && k+f[full^ids[r]]<=PAIR){k+=f[full^ids[r]];r++;}
                    end=r;npr=0;
                }
                barrier(CLK_LOCAL_MEM_FENCE);
                for(uint j=N*lo+lane;j<N*end;j+=SZ){
                    uint x=ids[j/N],y=ids[j%N];
                    if(!(x&~y))pairs[atomic_inc(&npr)]=x|(y<<16);
                }
                barrier(CLK_LOCAL_MEM_FENCE);
                if(!lo&&end==N)fits=1;
            }
            if(active){
                ulong BB=0,BA=0,AA=0;
                for(uint i=0;i<npr;i++){
                    uint z=pairs[i],x=z&65535,y=z>>16;
                    uint bx=f[x&Y],by=f[y&Y];
                    uint ax=(x&~Y)?0:f[Y&~x],ay=(y&~Y)?0:f[Y&~y];
                    BB+=bx*by;BA+=ax*by;AA+=ax*ay;
                }
                h[2]+=4UL*BB;
                h[3]+=6UL*(BB+BA);
                h[4]+=24UL*(BB+BA+AA);
            }
            lo=end;
        }while(lo<N);
        if(active){
            ulong g[4]={(ulong)D*D*D+6UL*D*s0+3UL*a0,a1,a2,(ulong)N*N*N+6UL*N*e+3UL*w2};
            for(uint a=0;a<4;a++)for(uint b=0;b<5;b++){
                ulong x=g[a],y=h[b];
                result[5*a+b]=pluswide(result[5*a+b],(ulong2)(x*y,mul_hi(x,y)));
            }
        }
    }
    for(uint base=0;base<20;base+=4){
        for(uint j=0;j<4;j++)red[j*SZ+lane]=result[base+j];
        for(uint step=SZ/2;step;step>>=1){
            barrier(CLK_LOCAL_MEM_FENCE);
            for(uint z=lane;z<4*step;z+=SZ){
                uint t=z%step+z/step*SZ;
                red[t]=pluswide(red[t],red[t+step]);
            }
        }
        barrier(CLK_LOCAL_MEM_FENCE);
        if(lane<20){
            uint p=primes[lane%5];
            atom_add(&total[(base*5+lane)*STRIPES+(id%STRIPES)],(wt%p)*residue(red[(lane/5)*SZ],p)%p);
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    if(lane<10){
        uint p=primes[lane%5];
        atom_add(&total[(100+lane)*STRIPES+(id%STRIPES)],(wt%p)*(lane<5?1UL:N)%p);
    }
}
