#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>
#include <string>
#include <numeric>
#include <gmpxx.h>
#include <omp.h>
#include <immintrin.h>
using namespace std;
using U=unsigned long long;
using W=__uint128_t;
using B=uint32_t;
using A=array<int,12>;
const int UN[]={1,1,2,5,16,63,318,2045,16999,183231,2567284,48659250};
inline int bit(int x){return __builtin_ctz(x);}
inline int pop(int x){return __builtin_popcount(x);}
inline int pos(int i){return i*(i-1)/2;}
W number(string a){
    W v=0;
    for(char c:a){
        assert(c>='0'&&c<='9' && v<=(~W(0)-9)/10);
        v=v*10+c-'0';
    }
    return v;
}
struct Acc{
    U z[4]={};
    inline void add(W k,U w,U x){
        W y=(W)w*x;
        
        W t=(W)(U)k*(U)y+z[0];
        z[0]=t;
        t=(t>>64)+(k>>64)*(U)y+z[1];
        z[1]=t;
        t=(t>>64)+z[2]; z[2]=t;z[3]+=t>>64;
        if(y>>64){
            const U top=y>>64;
            t=(W)(U)k*top+z[1];z[1]=t;
            t=(t>>64)+(k>>64)*top+z[2];z[2]=t;
            assert(~z[3]>=(t>>64));z[3]+=t>>64;
        }
    }
    mpz_class val()const{mpz_class r;mpz_import(r.get_mpz_t(),4,-1,sizeof(U),0,0,z);return r;}
};
using u64=U;
constexpr int unit=27720;
constexpr int m0=11;
constexpr int base=2047,all=4095,mark=2048;
unsigned choose[12][12]={};u64 pow12[11]={1};
struct Ideal {unsigned set, mult; u64 score;};

constexpr int NST=439;
int mode;

struct Tile{
    Acc bins[NST],weight,mass;
    U count=0,hit=0;
    int F[4096],L[4096],len;
    int ids[4096],ff[4096],pc[4096],n;

    int vis[4096],sl[24576],sh[24576],ne;
    int h[4096],s[4096],mm[4096],fls[4096],fus[4096],ee[4096],eu[4096];
    int pa[4096],pb[4096],qc[4096];
    U l2[4096],u2[4096],l3[4096],hLo[4096],hHi[4096];
    U A[4096],B1[4096],B2[4096],B3[4096];
    vector<U> oi; vector<unsigned> mo32;
    template<class T> inline void low(T* x) const {
        for(int q=0;q<ne;q++)x[sh[q]]+=x[sl[q]];
    }
    template<class T> inline void up(T* x) const {
        for(int q=ne-1;q>=0;q--)x[sl[q]]+=x[sh[q]];
    }
    template<class T> inline void ilow(T* x) const {
        for(int q=ne-1;q>=0;q--)x[sh[q]]-=x[sl[q]];
    }
    template<class T> inline void iup(T* x) const {
        for(int q=0;q<ne;q++)x[sl[q]]-=x[sh[q]];
    }
    template<class T> inline void adj(T* dst,T* src) const {
        copy(src,src+n,dst);low(dst);up(src);
        for(int j=0;j<n;j++)dst[j]+=src[j];
    }
    static inline int bc(int n,int k){
        constexpr int ch[7][7]={{1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1},{1,5,10,10,5,1},{1,6,15,20,15,6,1}};
        return ch[n][k];
    }
    template<class T> void trees(T* c,int limit){
        T RT[8][2048],MV[8][2048];
        for(int i=0;i<n;i++)RT[1][i]=1;
        c[1]=n;
        for(int a=2;a<=limit;a++){
            adj(MV[a-1],RT[a-1]);
            // adj modifies its input. Restore r_{a-1}.
            iup(RT[a-1]);
            fill(RT[a],RT[a]+n,T(0));
            for(int b=1;b<a;b++){
                int k=bc(a-2,b-1)*b;
                for(int i=0;i<n;i++)RT[a][i]+=k*MV[b][i]*RT[a-b][i];
            }
            c[a]=accumulate(RT[a],RT[a]+n,T(0));
        }
    }

    template<class T> void rows(T* x,bool dir){
        for(int j=0;j<n;j++){if(dir)low(x+j*n);else up(x+j*n);}
    }
    template<class T> void cols(T* x,bool dir){
        for(int j=0;j<ne;j++){
            int k=dir?j:ne-1-j;
            T* __restrict a=x+sl[k]*n;
            T* __restrict b=x+sh[k]*n;
            if(dir)for(int i=0;i<n;i++)b[i]+=a[i];
            else for(int i=0;i<n;i++)a[i]+=b[i];
        }
    }
    template<class T> void unrows(T* x,bool dir){
        for(int j=0;j<n;j++){if(dir)ilow(x+j*n);else iup(x+j*n);}
    }
    template<class T> void uncols(T* x,bool dir){
        for(int j=0;j<ne;j++){
            int k=dir?ne-1-j:j;
            T* __restrict a=x+sl[k]*n;
            T* __restrict b=x+sh[k]*n;
            if(dir)for(int i=0;i<n;i++)b[i]-=a[i];
            else for(int i=0;i<n;i++)a[i]-=b[i];
        }
    }
    static constexpr int N=2048;
    U qs[N],ls[N],us[N],el[N],eh[N],de[N],du[N],hr[N],aux[N];
    U df2[N],dh2[N],df3[N];
    vector<unsigned> iv,bb,m3,iv3;
    vector<U> m4,iv4,dmi,ds3;
    vector<U> dense[6];
    vector<unsigned> flat[2];
    W total[25]={};
    // trace corrections for cycles.  Coefficients scaled by (7-length)!.
    void removeBad7(){
        W z[4][N];
        for(int i=0;i<n;i++){
            W a=s[i],b=qs[i],c=hr[i];
            z[0][i]=1;z[1][i]=a;z[2][i]=b;z[3][i]=c;
            total[18]-=720+5040*a+504*(5*b+20*a*a)+210*(4*c+36*a*b+24*a*a*a);
        }
        for(int j=2;j<=7;j++){
            for(int h=0;h<=min(3,7-j);h++)low(z[h]);
            W r=0;
            for(int i=0;i<n;i++){
                W a=s[i],b=qs[i],c=hr[i];
                if(j<=4)z[3][i]+=3*a*z[2][i]+3*b*z[1][i]+c*z[0][i];
                if(j<=5)z[2][i]+=2*a*z[1][i]+b*z[0][i];
                if(j<=6)z[1][i]+=a*z[0][i];
                if(j>=4)r+=z[7-j][i];
            }
            if(j>=4)total[18]-=r*(j==4?840:j==5?2520:5040);
        }
    }
    int full;
    inline int meet(int a,int b)const{return vis[ids[a]&ids[b]];}
    inline int join(int a,int b)const{return vis[ids[a]|ids[b]];}
    void setup(int m){
        full=(1<<m)-1;
        fill(vis,vis+full+1,-1);
        for(int i=0;i<n;i++){
            int x=ids[i];vis[x]=i;
            U a=ff[i],b=F[x^full];
            h[i]=b;s[i]=a+b;
            fls[i]=fus[i]=s[i];ee[i]=a;eu[i]=b;
            l2[i]=a*a;u2[i]=b*b;l3[i]=a*a*a;
            hLo[i]=hHi[i]=0;
        }
        ne=0;
        for(int b=1;b<=full;b+=b)for(int i=0;i<n;i++){
            int j=vis[ids[i]^b];
            if(j>=0&&(ids[i]&b)){sl[ne]=j;sh[ne++]=i;}
        }
        low(fls);up(fus);low(ee);up(eu);
        ilow(l2);iup(u2);ilow(l3);
        for(int i=0;i<n;i++){
            U a=ff[i],b=h[i],t=s[i];mm[i]=fls[i]+fus[i];
            ls[i]=us[i]=qs[i]=t*t+2*mm[i];
            el[i]=ee[i];eh[i]=eu[i];
            de[i]=fls[i]+t*a;du[i]=fus[i]+t*b;
            df2[i]=2*a*fls[i];dh2[i]=2*b*fus[i];df3[i]=3*a*a*fls[i];
        }
        ilow(df2);iup(dh2);ilow(df3);
        low(ls);up(us);low(de);up(du);low(el);up(eh);
        for(int i=0;i<n;i++){
            U a=s[i];hr[i]=a*a*a+6*a*mm[i]+3*(ls[i]+us[i]);
        }
        int N2=n*n;
        iv.resize(N2);bb.resize(N2);m3.resize(N2);iv3.resize(N2);
        m4.resize(N2);iv4.resize(N2);dmi.resize(N2);ds3.resize(N2);
        for(auto& a:dense)a.resize(N2);
        for(auto& a:flat)a.resize(N2);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int x=ids[i],y=ids[j],k=i*n+j;
            unsigned v=F[x^y];
            iv[k]=!(x&~y)?v:0;
            bb[k]=F[x&y]+F[full^(x|y)];
            m3[k]=bb[k]+iv[k]+(!(y&~x)?v:0u);
            dmi[k]=iv[k]?s[j]:0;
        }
        rows(dmi.data(),true);
        for(int i=0;i<n;i++){
            int off=i*n;
            for(int j=0;j<n;j++){
                int k=j+off;
                U t=s[j];A[j]=m3[k];
                B1[j]=iv[k];
                B2[j]=dmi[k]+dmi[j*n+i]+fls[meet(i,j)]+fus[join(i,j)]+A[j]*t;
                B3[j]=dmi[k]+iv[k]*t;
            }
            adj(ds3.data()+off,B2);
            low(B3);
            copy(B3,B3+n,dense[5].data()+off);
            low(B1);copy(B1,B1+n,iv3.data()+off);
            low(B1);copy(B1,B1+n,iv4.data()+off);
            copy(A,A+n,B1);
            low(A);up(B1);
            for(int j=0;j<n;j++)m3[j+off]=A[j]+B1[j];
            for(int j=0;j<n;j++)A[j]=m3[j+off];
            adj(m4.data()+off,A);
        }
    }
    inline U fwd3(int i,int j)const{
        return m3[i*n+j]-ee[i]-eu[j]-ff[i]*h[j]-(i==j);
    }
    inline U fwd4(int i,int j)const{
        return m4[i*n+j]-el[i]-eh[j]-U(ee[i])*h[j]-U(eu[j])*ff[i]-(i==j);
    }


    // All cycles and theta graphs, the pair of squares meeting in one
    // vertex, and the leaf terms for the complete 3-by-3 core.
    void paths(){
        W c4=0,c5=0,c6=0,c7=0,k23=0,k33=0,r=0;
        W v[25]={};
        for(int i=0;i<n;i++){
            W u=s[i],q=qs[i],a=h[i],d=fus[i];
            k33+=2*(df3[i]*a*a*a+3*l3[i]*a*a*d);
            W root=0;
            for(int j=0;j<n;j++)A[j]=iv[i*n+j]?qs[j]:0;
            low(A);
            for(int j=0;j<n;j++){
                int p=i*n+j,t=j*n+i;
                int x=meet(i,j),y=join(i,j);
                W b=bb[p],b2=b*b,db=fls[x]+fus[y],ddb=ls[x]+us[y];
                W l=iv[p],m=iv[t],z=l*l;
                W w=s[j],d2=u+w,d3=q+qs[j]+2*u*w;
                W e=bool(l)+bool(m),f=b+l+m,g=m3[p],h4=m4[p];
                W di=dmi[p],dj=dmi[t];
                W mix=g-iv3[p]-iv3[t],dmix=ds3[p]-dense[5][p]-dense[5][t];
                W gcoef=0;
                // opposite and adjacent placements of the remaining leaves
                c4+=420*hr[i]*f*f+1260*q*w*(2*e*g+f*f)+2520*u*w*(db+di+dj)*f;
                c5+=1260*q*f*g+2520*u*w*(e*h4+f*g);
                c6+=2520*u*g*g;c7+=360*g*h4;
                root+=b2+z+m*m;
                k23+=d3*b2*b+6*d2*b2*db+6*b*db*db+3*b2*ddb;
                v[0]+=b2*b2*b;
                v[1]+=b2*b*mix;
                v[3]+=b2*(h4-iv4[p]-iv4[t]);
                v[11]+=b*mix*mix;
                v[20]+=d2*b2*b2+4*db*b2*b;
                v[24]+=(d2*b2+2*b*db)*mix+b2*dmix;
                if(!l)continue;
                W g3=fwd3(i,j),dP=ds3[p]-de[i]-du[j]-W(fls[i])*h[j]-W(ff[i])*fus[j]-2*(i==j)*u;
                W g4=fwd4(i,j),two=g3-iv3[p],dtwo=dP-dense[5][p];
                W l3=z*l;
                k23+=2*(d3*l3+6*d2*z*di+6*l*di*di+3*z*A[j]);
                v[0]+=2*z*l3;
                v[1]+=2*l3*g3;
                v[3]+=2*z*g4;
                v[11]+=2*l*g3*g3;
                v[13]+=2*two*(g4-iv4[p]);
                v[20]+=2*(d2*z*z+4*di*l3);
                v[23]+=2*(d2*two*two+2*two*dtwo);
                v[24]+=2*((d2*z+2*l*di)*g3+z*dP);
                W k0=l2[i]+u2[j],dk=df2[i]+dh2[j]+w*l2[i]+u*u2[j];
                k33+=6*(dk*l3+3*k0*z*di);
            }
            r+=root*root;
        }
        total[18]+=c4+c5+c6+c7;removeBad7();
        total[2]+=630*r;
        total[19]+=210*k23;
        total[21]+=70*k33;
        int code[25]={21,420,0,1260,0,0,0,0,0,0,0,1260,0,2520,0,0,0,0,0,0,105,0,0,1260,1260};
        // C7 is kept in slot 12 so the atlas checks each 7-point type.
        for(int j=0;j<25;j++)total[j]+=code[j]*v[j];
        W bc=0;
        fill(aux,aux+n,1);
        for(int i=0;i<6;i++)low(aux);
        for(int i=0;i<n;i++)bc+=720+5040*W(aux[i]);
        total[12]=c7-bc;total[18]-=total[12];
    }

    // Three long paths with one direct edge, or two pairs of parallel
    // paths connected by a single edge.
    void shape46(){
        W a4=0,a6=0;
        for(int i=0;i<n;i++){
            int row=i*n;
            for(int j=0;j<n;j++){
                U v=bb[j+row],a=iv[j+row],b=iv[i+n*j];
                A[j]=v*v;B1[j]=a*a;B2[j]=b*b;B3[j]=A[j];
            }
            low(A);up(B1);low(B2);up(B3);
            for(int j=0;j<n;j++){
                int p=row+j,t=j*n+i;
                if(iv[p])a4+=W(fwd3(i,j)-iv3[p])*(A[j]+B1[j]);
                if(iv[t])a4+=W(fwd3(j,i)-iv3[t])*(B3[j]+B2[j]);
                W b=bb[p],z=iv[p],y=iv[t];
                a6+=b*b*(A[j]+B2[j])+z*z*A[j]+z*z*B1[j]+y*y*B2[j];
            }
        }
        total[4]=2520*a4;total[6]=1260*a6;
    }


    // Square with two opposite vertex pairs receiving a 2-path each
    // (at first order in the leaf weight), or paths 2 and 3.
    void opposed(){
        W a=0,b=0;
        U *r=dense[0].data(),*d=dense[1].data(),*p=dense[2].data();
        U h1[N]={},h2[N]={},h3[N]={},h4[N]={};
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int x=meet(i,j),y=join(i,j),t=i*n+j;
            U z=bb[t],w=z*(s[i]+s[j])+fls[x]+fus[y];
            U sm=m3[t]-iv3[t]-iv3[j*n+i];
            h1[y]+=z;h2[x]+=z;h3[y]+=w;h4[x]+=w;hLo[y]+=sm;hHi[x]+=sm;
            r[t]=iv[t];d[t]=dmi[t]+U(iv[t])*(s[i]+s[j]);
            p[t]=iv[t]?fwd3(i,j):0;
        }
        low(h1);low(h3);low(hLo);
        for(int i=0;i<n;i++){
            a+=2*(W(h3[i])*h2[i]+W(h1[i])*h4[i]);
            b+=W(hLo[i])*h2[i]+W(h1[i])*hHi[i];
        }
        for(auto t:{r,d,p}){rows(t,false);cols(t,true);}
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int x=meet(i,j),y=join(i,j),t=i*n+j,k=x*n+y;
            W z=bb[t],w=z*(s[i]+s[j])+fls[x]+fus[y];
            W sm=m3[t]-iv3[t]-iv3[j*n+i];
            a+=4*(w*r[k]+z*d[k]);
            b+=2*(sm*r[k]+z*p[k]);
        }
        total[22]=630*a;total[15]=1260*b;
    }
    // The five bipartite cores with a 3-vertex side and at least one
    // common neighbour of all three. Averaging over permutations of the
    // three endpoints saves repeated products.
    template<class V> void three(){
        V a5=0,a7=0,a8=0,a9=0,a10=0;
        auto add=[&](U t,U k,U l,U p,U q){
            U p0=k+l+p,q0=k*l+(k+l)*p;
            U w=t*t*q;
            a5+=w*(p0*p0-2*q0);
            a7+=t*q*k*l*p;
            a8+=w*q0;
            a9+=w*t*p0;
            a10+=w*t*t;
        };
        for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
            int a=ids[i],b=ids[j];
            int both=a&b,either=a|b;
            U g=bb[i*n+j];
            for(int k=0;k<=j;k++){
                int c=ids[k];
                int w=i==j?(j==k?1:3):(j==k?3:6);
                U t=F[both&c]+F[full^(either|c)];
                add(t,g,bb[j*n+k],bb[i*n+k],w);
            }
            // Here k is distinguished (the unique high or low endpoint).
            int w=i==j?3:6;
            int high=vis[either],below=vis[both];
            for(int k=high;k<n;k++)if(iv[high*n+k])add(iv[high*n+k],g,iv[j*n+k],iv[i*n+k],w);
            for(int k=0;k<=below;k++)if(iv[k*n+below])add(iv[k*n+below],g,iv[k*n+j],iv[k*n+i],w);
        }
        total[5]=210*W(a5);total[7]=840*W(a7);total[8]=420*W(a8);
        total[9]=140*W(a9);total[10]=35*W(a10);
    }
    // Vertex order x-a-b-y on the three unsubdivided edges. The
    // three chords have length two. Check the 4-cycles first.
    template<class V> void shape14(){
        U* tail=dense[0].data(),*back=dense[1].data(),*lb=dense[2].data();
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int k=i*n+j;
            tail[k]=back[k]=iv[k];lb[k]=bb[k];
        }
        rows(tail,false);cols(back,true);rows(lb,true);
        V z=0;
        for(int i=0;i<n;i++)for(int a=i;a<n;a++)if(iv[i*n+a]){
            // k=3, and k=2 with the reverse step in any of 3 positions
            int x=ids[i],y=ids[a];
            for(int j=0;j<n;j++)A[j]=iv[a*n+j]?iv[i*n+j]:0;
            low(A);
            for(int j=0;j<n;j++){
                U o=iv[i*n+j],p=bb[i*n+j],b=bb[a*n+j];
                U v=tail[i*n+join(a,j)],w=lb[i*n+meet(a,j)];
                z+=o*iv[a*n+j]*A[j]+(o+p)*(v*b+w*b);
                // The reverse step at the beginning, using the order dual.
                z+=U(iv[j*n+a]+bb[a*n+j])*bb[i*n+j]*back[meet(i,j)*n+a];
            }
        }
        total[14]=5040*W(z);
    }


    // A single edge of K3,3 is replaced by two edges.  The square
    // avoiding the two endpoints determines the remaining choices.
    void split33(){
        U *a=dense[0].data(),*b=dense[1].data(),*c=dense[2].data();
        U *d=dense[3].data(),*e=dense[4].data(),*f=dense[5].data();
        W mono=0,turn=0;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int k=i*n+j,r=j*n+i;
            a[k]=b[k]=c[k]=U(iv[k])*iv[k];
            d[r]=a[k];
            e[k]=bb[k]+iv[k];f[k]=bb[k]+iv[r];
        }
        unrows(a,true);uncols(b,false);
        // all four edges go from X to Y
        rows(d,true);rows(d,true);
        for(int k=0;k<n*n;k++)mono+=W(b[k])*d[k];
        copy(e,e+n*n,d);rows(e,true);cols(d,false);cols(f,false);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int k=i*n+j;
            mono+=W(c[k])*(e[k]*u2[j]+d[k]*l2[i]);
        }
        // e was summed over z<=V; we need the opposite directed
        // interval term in the remaining configuration.
        rows(f,true);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(iv[i*n+j])
            mono+=W(l2[i])*u2[j]*f[i*n+j];
        // Two opposite vertices of the square are the source and sink.
        cols(a,true);rows(b,false);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int k=i*n+j;
            a[k]*=h[join(i,j)];b[k]*=ff[meet(i,j)];
        }
        rows(a,true);cols(b,false);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int k=i*n+j;
            turn+=W(a[k]+b[k])*(bb[k]+iv[k]);
        }
        total[16]=630*(2*mono+4*turn);
    }


    void solve7(int m){
        assert(m<=11&&n<=N);
        setup(m);fill(total,total+25,0);
        W c[8]={};
        trees(c,7);total[17]=c[7];
        paths();opposed();shape46();split33();
        if(n<=150)three<U>();else three<W>();
        if(n<=150)shape14<U>();else shape14<W>();
    }
    template<class T> void removeBad(T* v){
        // A cyclic orientation, or all but one arc in the same direction.
        T z[3][4096];
        for(int i=0;i<n;i++){
            U a=s[i],b=mm[i];
            z[0][i]=1;z[1][i]=a;z[2][i]=a*a+2*b;
            v[0]-=2;v[1]-=8*a;v[2]-=2*(8*a*a+4*b);
            v[3]-=2;v[4]-=10*a;v[5]-=2;
        }
        for(int l=2;l<=6;l++){
            low(z[0]);if(l<=5)low(z[1]);if(l<=4)low(z[2]);
            for(int i=0;i<n;i++){
                U a=s[i],b=mm[i];
                if(l<=4)z[2][i]+=2*a*z[1][i]+(a*a+2*b)*z[0][i];
                if(l<=5)z[1][i]+=a*z[0][i];
                if(l==4)v[0]-=8*z[0][i],v[1]-=8*z[1][i],v[2]-=4*z[2][i];
                if(l==5)v[3]-=10*z[0][i],v[4]-=10*z[1][i];
                if(l==6)v[5]-=12*z[0][i];
            }
        }
    }
    template<class T> array<T,7> eval(int m){
        int full=(1<<m)-1;
        fill(vis,vis+full+1,-1);
        for(int i=0;i<n;i++){
            int x=ids[i];vis[x]=i;
            U a=ff[i],b=F[x^full];
            h[i]=b;s[i]=a+b;
            fls[i]=fus[i]=s[i];ee[i]=a;eu[i]=b;
            l2[i]=a*a;u2[i]=b*b;l3[i]=a*a*a;
            hLo[i]=hHi[i]=0;
        }
        ne=0;
        for(int b=1;b<=full;b+=b)for(int i=0;i<n;i++){
            int j=vis[ids[i]^b];
            if(j>=0&&(ids[i]&b)){sl[ne]=j;sh[ne++]=i;}
        }
        low(fls);up(fus);low(ee);up(eu);
        ilow(l2);iup(u2);ilow(l3);
        for(int i=0;i<n;i++)mm[i]=fls[i]+fus[i];
        T conn[8]={},cy[6]={};
        trees(conn,6);removeBad(cy);
        // O(x,y) counts the choices of the two outer endpoints, then
        // an element that lies between them. Pack the row transforms.
        using MCell=typename conditional<sizeof(T)==8,unsigned,U>::type;
        auto& mat=[&]() -> vector<MCell>& {if constexpr(sizeof(T)==8)return mo32;else return oi;}();
        if(mat.size()<size_t(n)*n)mat.resize(size_t(n)*n);
        for(int i=0;i<n;i++){
            MCell* q=mat.data()+i*n;int x=ids[i];
            fill(q,q+i,MCell(0));
            for(int j=i;j<n;j++)q[j]=(x&~ids[j])?0:F[x^ids[j]];
            up(q);
        }
        for(int k=0;k<ne;k++){
            MCell* a=mat.data()+sl[k]*n;MCell* b=mat.data()+sh[k]*n;
            for(int j=sh[k];j<n;j++)b[j]+=a[j];
        }
        T theta5=0,theta5root=0,theta133=0,theta223=0,theta4=0,km=0,kb=0;
        // Combine symmetric entries. Each interval appears once.
        int t3[4096];
        for(int j=0;j<n;j++)t3[j]=s[j]*s[j]+2*mm[j];
        for(int i=0;i<n;i++){
            int x=ids[i];T t=s[i];
            using Word=typename conditional<sizeof(T)==8,U,W>::type;
            constexpr int half=sizeof(Word)==8?16:32;
            constexpr Word ones=(Word(1)<<half)-1;
            // zeta over weights on the two interval paths.
            Word tmp[4096];
            for(int j=0;j<n;j++){
                int y=ids[j];
                int v=F[x&y]+F[full^(x|y)];
                int p=(x&~y)?0:F[x^y],q=(y&~x)?0:F[x^y];
                pa[j]=v+p+q;
                A[j]=B1[j]=pa[j];
                tmp[j]=p+(Word(p?s[j]:0)<<half);
            }
            for(int k=0;k<ne;k++){
                int a=sl[k],b=sh[k];
                B1[b]+=B1[a];tmp[b]+=tmp[a];
            }
            up(A);
            kb+=2*T(l3[i])*h[i]*h[i]*h[i];
            for(int j=i;j<n;j++){
                int y=ids[j],a=vis[x&y],b=vis[x|y];
                U v0=ff[a]+h[b];
                T tau=i==j?1:2,other=s[j],v=v0,v2=v*v,n2=pa[j],n3=A[j]+B1[j],nn=tau*n2*n2;
                cy[0]+=nn;cy[1]+=2*(t+other)*nn;
                cy[2]+=(t3[i]+t3[j]+2*t*other)*nn;
                cy[3]+=tau*n2*n3;cy[4]+=5*n2*n3*(t+other);cy[5]+=tau*n3*n3;
                if(i==j)cy[4]-=5*n2*n3*t;
                theta5+=tau*v2*v;
                theta5root+=tau*((t+other)*v2*v+3*v2*(fls[a]+fus[b]));
                theta4+=tau*v2*v2;
                theta223+=tau*v2*n3;
                hLo[b]+=tau*v0;hHi[a]+=tau*v0;
                km+=4*tau*v*T(mat[a*n+b]);
                if(x&~y)continue;
                T r=F[x^y],u=r*r,u3=u*r;
                T g3=tmp[j]&ones,gs=tmp[j]>>half;
                T fwd=n3-ee[i]-eu[j]-ff[i]*h[j]-(x==y);
                T two=fwd-g3;
                cy[2]+=8*t*other*n3;
                theta5+=2*u3;
                theta5root+=2*(t+other)*u3+6*u*gs;
                theta4+=2*u*u;
                theta223+=2*u*fwd-2*v2*g3;
                theta133+=2*two*two;
                kb+=6*(T(l2[i])+u2[j])*u3;
            }
        }
        low(hLo);
        for(int i=0;i<n;i++)km+=2*T(hLo[i])*hHi[i];
        conn[4]+=3*cy[0];
        conn[5]+=15*cy[1]+12*cy[3]+10*theta5;
        conn[6]+=90*cy[2]+72*cy[4]+60*cy[5]+60*theta5root+180*(theta133+theta223)+15*theta4+90*km+10*kb;
        array<T,7> result{};result[0]=1;
        for(int r=1;r<=6;r++)for(int j=1;j<=r;j++)result[r]+=bc(r-1,j-1)*conn[j]*result[r-j];
        return result;
    }

    array<W,7> through6(int m){
        if(n>190)return eval<W>(m);
        auto z=eval<U>(m);
        array<W,7> v{};
        copy(z.begin(),z.end(),v.begin());
        return v;
    }

    array<W,8> calculate(int m){
        solve7(m);
        auto z=through6(m);
        W c[8]={};
        for(int a=1;a<=6;a++){
            c[a]=z[a];
            for(int j=1;j<a;j++)c[a]-=bc(a-1,j-1)*c[j]*z[a-j];
        }
        c[7]=accumulate(total,total+25,W(0));
        array<W,8> out{};copy(z.begin(),z.end(),out.begin());
        for(int j=1;j<=7;j++)out[7]+=bc(6,j-1)*c[j]*z[7-j];
        return out;
    }
    void init(int m,const B* p){
        
        
        F[0]=1;L[0]=0;len=1;
        for(int j=0;j<m;j++){
            assert(p[j]<(1u<<j));
            int n=len;
            for(int x=0;x<(1<<j);x++)F[x|(1<<j)]=F[x]+F[x&~p[j]];
            for(int a=0;a<n;a++)if(!(p[j]&~L[a]))L[len++]=L[a]|(1<<j);
        }
        for(int i=0;i<len;i++){
            int v=L[i];ids[i]=v;ff[i]=F[v];pc[i]=m-pop(v);
        }
        n=len;
    }

    void analyze(int m,U w,const B* pred,const array<W,8>& z){
        ++count;hit+=n;
        W k=z[7];
        weight.add(1,w,1);mass.add(k,w,1);
        assert(z[2]<(1ULL<<30));
        for(int i=0;i<=5;i++)bins[i].add(z[i],w,1);
        bins[6].add(k,w,U(z[2]));
        int up[12]={};
        for(int i=0;i<m;i++){
            for(int p=pred[i];p;p&=p-1)up[bit(p)]++;
        }
        for(int i=0;i<m;i++){
            int x=pop(pred[i]),y=up[i];
            bins[7+x*12+y].add(k,w,U(z[2]));
        }
        U sums[12][12][2]={};
        int full=(1<<m)-1;
        for(int j=0;j<n;j++){
            int b=pc[j];
            int a=ids[j],v=full^a;
            for(int i=0;i<n;i++){
                int u=ids[i];if(v&~u)continue;
                int d=pc[i];sums[b][d][0]+=ff[j];
                sums[b][d][1]+=F[a&u];
            }
        }
        for(int b=0;b<=m;b++)for(int d=0;d<=m-b;d++)
            for(int l=0;l<2;l++)if(sums[b][d][l])bins[151+24*b+2*d+l].add(k,w,sums[b][d][l]);
    }

    void both(int m,const B* p,const B* saved,B* out){
        U w=p[2];B q[12]={};init(m,p+3);
        W k=0;
        if(saved){
            k=W(saved[1])+(W(saved[2])<<32)+(W(saved[3])<<64);
            assert(saved[0]==n && k);
        }
        array<W,8> z;
        if(k&&p[0]%4096!=1){
            auto v=through6(m);copy(v.begin(),v.end(),z.begin());
            z[7]=k;
        }else{
            z=calculate(m);if(saved)assert(k==z[7]);
        }
        assert(z[7]>0&&z[7]<(W(1)<<96));
        out[0]=n;out[1]=B(z[7]);out[2]=B(z[7]>>32);out[3]=B(z[7]>>64);
        analyze(m,w,p+3,z);
        if(p[0]!=p[1]){
            for(int j=0;j<m;j++)for(B a=p[j+3];a;a&=a-1)q[m-1-bit(a)]|=1u<<(m-1-j);
            int old=n;
            init(m,q);assert(old==n);
            analyze(m,w,q,z);
        }
    }

};

int main(int argc,char**argv){
    assert(argc==5);
    int m=atoi(argv[3]);assert(m>=6&&m<=11);
    int first=atoi(argv[1]),end=min(atoi(argv[2]),m==11?46749427:UN[m]);
    assert(0<=first&&first<end);
    ifstream f(m==11?"atlas11.bin":m==10?"atlas10.bin":"atlas"+to_string(m)+".tsv",ios::binary);assert(f);
    if(m>=10)f.seekg(4ull*(m+3)*first);else assert(first==0);
    int cut=0;
    ifstream GPU;
    if(m==11){
        GPU.open("frozen117.bin",ios::binary|ios::ate);
        if(GPU){
            assert(GPU.tellg()%16==0);
            cut=GPU.tellg()/16;GPU.seekg(16ull*first);
        }
    }
    if(m==10){
        GPU.open("K107.bin",ios::binary);
        assert(GPU);cut=UN[10];GPU.seekg(16ull*first);
    }
    double start=omp_get_wtime();
    vector<Tile> batch(omp_get_max_threads());
    int hit=0;
    vector<B> cache(4ull*(end-first));
    for(int i=first;i<end;i+=16384){
        int s=min(16384,end-i);
        vector<B> db(s*(m+3));
        if(m>=10)assert(f.read((char*)db.data(),4*db.size()));
        else for(auto& a:db){f>>a;assert(f);}
        int use=min(s,max(0,cut-i));vector<B> ptr(4*use);
        if(use)assert(GPU.read((char*)ptr.data(),16*use));
        #pragma omp parallel for schedule(dynamic,2) reduction(+:hit)
        for(int j=0;j<s;j++){
            B* a=db.data()+j*(m+3);
            assert(a[0]==j+i);
            if(a[1]<a[0])continue;
            batch[omp_get_thread_num()].both(m,a,j<use?ptr.data()+j*4:nullptr,cache.data()+4*(i+j-first));
            hit++;
        }
        if(i==first||i+s==end||(i+s)%262144==0)
            cerr<<"seven "<<m<<" end "<<i+s<<" dual pairs "<<hit<<" wall "<<omp_get_wtime()-start<<endl;
    }
    if(m==11){
        auto dest="cut19/sevenCache/"+to_string(first)+"-"+to_string(end)+".bin";
        auto temp=dest+".part";
        ofstream out(temp,ios::binary);
        assert(out.write((const char*)cache.data(),16ull*(end-first)));
        out.close();assert(out.good());assert(!rename(temp.c_str(),dest.c_str()));
    }
    U count=0;
    mpz_class total=0,prior=0;vector<mpz_class> sums(NST);
    for(auto& a:batch){
        total+=a.mass.val();prior+=a.weight.val();count+=a.count;
        for(int j=0;j<NST;j++)sums[j]+=a.bins[j].val();
    }
    cout<<m<<" 1 "<<count<<" "<<prior<<" "<<total<<"\n";
    for(int j=0;j<NST;j++)cout<<j<<" "<<sums[j]<<"\n";
}
