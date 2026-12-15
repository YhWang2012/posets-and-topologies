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
inline void fold(__local ulong2 *red,__local ulong2 *val,uint lane,uint offset){
    for(uint step=SZ/2;step;step>>=1){
        barrier(CLK_LOCAL_MEM_FENCE);
        for(uint z=lane;z<8*step;z+=SZ){
            uint k=z%step+(z/step)*SZ;
            red[k]=pluswide(red[k],red[k+step]);
        }
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    if(lane<8)val[offset+lane]=red[SZ*lane];
    barrier(CLK_LOCAL_MEM_FENCE);
}
__kernel void lift(__global const uint* atlas,__global const uint* primes,__global ulong* total,uint m){
    uint lane=get_local_id(0),idx=get_group_id(0),full=(1U<<m)-1;
    __global const uint* row=atlas+(m+3)*idx;
    ulong w=((ulong)row[1]<<32)|row[2];
    __local ushort f[4096],ids[4096];
    __local uchar ok[4096];
    __local uint cnt;
    __local ulong2 red[8*SZ],val[32];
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
    uint N=cnt;
    ulong2 acc[24]={0};
    for(uint i=lane;i<N;i+=SZ){
        uint x=ids[i],fx=f[x],hx=f[full^x],D=N+hx;
        uint k=1U+popcount(maximal&~x);
        uint multi=(360360U/k)*(m+1U);
        ulong e=0,ss=0,hh=0,sh=0;
        ulong t0=0,t1=0,t2=0;
        for(uint j=0;j<N;j++){
            uint y=ids[j],F=f[y],H=f[full^y],h=f[full^(x|y)],b=H+h;
            uint sub=!(x&~y),g=sub?(F+f[y&~x]):0;
            e+=F+g;
            ss+=F*F+g*g;
            hh+=b*b+sub*H*H;
            sh+=F*b+g*H;
            FOUR
        }
        ulong sq=D*D,k2=sq+2UL*e;
        ulong g0=sq*D+6UL*D*e+3UL*(ss+hh+2UL*sh);
        ulong g1=sq*D+4UL*D*e+ss+hh+2UL*sh;
        ulong u[3]={g0,g1+ss,g1+hh};
        acc[0].x+=multi;
        acc[1].x+=(ulong)multi*D;
        acc[2]=pluswide(acc[2],enlarge(mulwide(sq*D,sq*D),multi));
        acc[3]=pluswide(acc[3],enlarge(mulwide(k2*k2,k2),multi));
        acc[4]=pluswide(acc[4],enlarge(mulwide(D*k2,g0),multi));
        uint z=5;
        #pragma unroll
        for(uint a=0;a<3;a++){
            #pragma unroll
            for(uint b0=a;b0<3;b0++){
                acc[z]=pluswide(acc[z],enlarge(mulwide(u[a],u[b0]),multi));z++;
            }
        }
        acc[11]=pluswide(acc[11],mulwide(multi,g0));
        ulong l[3]={D,k2,g0};
        z=12;
        #pragma unroll
        for(uint a=0;a<3;a++){
            #pragma unroll
            for(uint b0=a;b0<3;b0++){
                acc[z]=pluswide(acc[z],mulwide(l[a],l[b0]));z++;
            }
        }
        acc[18].x+=fx;acc[18].y+=fx*fx;
        acc[19].x+=hx*hx;acc[19].y+=fx*hx;
        acc[20].x+=t0;acc[20].y+=t1;
        acc[21].x+=t2;acc[21].y+=g0;

    }
    for(uint a=0;a<24;a+=8){
        for(uint j=0;j<8;j++)red[j*SZ+lane]=acc[a+j];
        fold(red,val,lane,a);
    }
    ulong e=val[18].x,S=val[18].y,H=val[19].x,T=val[19].y;
    ulong base=N*N*(ulong)N,mid=base+4UL*N*e+S+H+2UL*T;
    ulong A[3]={base+6UL*N*e+3UL*(S+H+2UL*T),mid+S,mid+H};
    ulong B[3]={val[20].x,val[20].y,val[21].x};
    ulong E[5]={1UL,N,N*N+2UL*e,A[0],B[0]};
    ulong mark=val[21].y;
    barrier(CLK_LOCAL_MEM_FENCE);
    if(lane<6){
        uint t=lane==0?4:lane==1?3:lane<=3?2:lane==4?1:0;
        val[12+lane]=enlarge(val[12+lane],E[t]);
    }
    if(lane<9)val[18+lane]=mulwide(A[lane/3],B[lane%3]);
    if(lane==9)val[27]=mulwide(E[2]*E[2],A[0]);
    if(lane==10)val[28]=(ulong2)(1UL,0UL);
    if(lane==11)val[29]=(ulong2)(N,0UL);
    if(lane==12)val[30]=(ulong2)(B[1],0UL);
    if(lane==13)val[31]=(ulong2)(mark,0UL);
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint a=lane;a<5*PER;a+=SZ){
        uint j=a/5,p=primes[a%5];
        ulong term=residue(val[j],p)*(w%p)%p;
        atom_add(&total[a*STRIPES+(idx%STRIPES)],term);
    }
}
