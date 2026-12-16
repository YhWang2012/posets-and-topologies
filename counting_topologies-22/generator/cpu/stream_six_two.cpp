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

constexpr int NST=281;
int mode;
struct Tile{
    Acc bins[NST],weight,mass;
    struct Obs{B parent,mask;U w;W k;};
    vector<Obs> aux;
    B tag=0;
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
    template<class T> void trees(T* c){
        T RT[7][4096],MV[7][4096];
        for(int i=0;i<n;i++)RT[1][i]=1;
        c[1]=n;
        for(int a=2;a<=6;a++){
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
        T conn[7]={},cy[6]={};
        trees(conn);removeBad(cy);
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

    template<class R> array<R,7> fast(int m){
        using T=U;
        assert(n<=480);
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
        R conn[7]={};T cy[6]={};
        trees(conn);removeBad(cy);
        // O(x,y) counts the choices of the two outer endpoints, then
        // an element that lies between them. Pack the row transforms.
        using MCell=typename conditional<sizeof(T)==8,unsigned,U>::type;
        auto& mat=mo32;

        if(mat.size()<2ull*n*n)mat.resize(2ull*n*n);
        auto* pairmat=mat.data()+n*n;
        fill(pairmat,pairmat+n*n,0u);
        T theta5=0,theta5root=0,theta133=0,theta223=0,theta4=0,km=0,kb=0;
        // Combine symmetric entries. Each interval appears once.
        int t3[4096];
        for(int j=0;j<n;j++)t3[j]=s[j]*s[j]+2*mm[j];
        U au[4096];
        U p0[4096];
        for(int i=0;i<n;i++){
            int x=ids[i];T t=s[i];
            // Each row, including all partial transforms, is bounded by
            // 4*N^2, N^2 and 2*N^2 respectively for N<=480.
            for(int j=0;j<n;j++){
                int y=ids[j],d=F[x^y];
                int v=F[x&y]+F[full^(x|y)];
                int p=(x&~y)?0:d,q=(y&~x)?0:d;
                pa[j]=v+p+q;
                au[j]=U(pa[j])+(U(p)<<21);
                p0[j]=U(pa[j])+(U(p)<<21)+(U(p?s[j]:0)<<41);
            }
            low(p0);up(au);
            auto* row=mat.data()+i*n;
            for(int j=i;j<n;j++)row[j]=au[j]>>21;
            kb+=2*T(l3[i])*h[i]*h[i]*h[i];
            for(int j=i;j<n;j++){
                int y=ids[j],a=vis[x&y],b=vis[x|y];
                U v0=ff[a]+h[b];
                T tau=i==j?1:2,other=s[j],v=v0,v2=v*v,n2=pa[j],n3=((au[j]+p0[j])&2097151u),nn=tau*n2*n2;
                cy[0]+=nn;cy[1]+=2*(t+other)*nn;
                cy[2]+=(t3[i]+t3[j]+2*t*other)*nn;
                cy[3]+=tau*n2*n3;cy[4]+=5*n2*n3*(t+other);cy[5]+=tau*n3*n3;
                if(i==j)cy[4]-=5*n2*n3*t;
                theta5+=tau*v2*v;
                theta5root+=tau*((t+other)*v2*v+3*v2*(fls[a]+fus[b]));
                theta4+=tau*v2*v2;
                theta223+=tau*v2*n3;
                pairmat[a*n+b]+=tau*v0;
                if(x&~y)continue;
                T r=F[x^y],u=r*r,u3=u*r;
                T g3=(p0[j]>>21)&1048575u,gs=p0[j]>>41;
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
        for(int k=0;k<ne;k++){
            MCell* a=mat.data()+sl[k]*n;MCell* b=mat.data()+sh[k]*n;
            for(int j=sh[k];j<n;j++)b[j]+=a[j];
        }
        for(int i=0;i<n;i++){
            U total=0,y=0;
            auto *a=mat.data()+i*n,*b=pairmat+i*n;
            for(int j=i;j<n;j++){
                total+=T(b[j])*a[j];
                y+=b[j];
                hLo[j]+=b[j];
            }
            hHi[i]=y;km+=4*total;
        }
        low(hLo);
        for(int i=0;i<n;i++)km+=2*T(hLo[i])*hHi[i];
        conn[4]+=3*cy[0];
        conn[5]+=15*cy[1]+12*cy[3]+10*theta5;
        conn[6]+=R(90)*cy[2]+R(72)*cy[4]+R(60)*cy[5]+R(60)*theta5root+R(180)*theta133+R(180)*theta223+R(15)*theta4+R(90)*km+R(10)*kb;
        array<R,7> result{};result[0]=1;
        for(int r=1;r<=6;r++)for(int j=1;j<=r;j++)result[r]+=bc(r-1,j-1)*conn[j]*result[r-j];
        return result;
    }

    array<W,7> calculate(int m){
        if(n>480)return eval<W>(m);
        if(n>224)return fast<W>(m);
        auto z=fast<U>(m);
        array<W,7> v{};
        copy(z.begin(),z.end(),v.begin());
        return v;
    }

    void analyze(int m,U w,const B* pred){
        ++count;hit+=n;
        auto z=calculate(m); W k=z[6];
        if(mode==2){auto orig=eval<W>(m);assert(z==orig);}
        if(m==12)aux.push_back({tag,pred[11],w,k});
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
        // Only the small upset families that are still free in the
        // projected system. Include all d with b<=4 as controls.
        U sums[5][13][2]={};
        int full=(1<<m)-1;
        for(int j=0;j<n;j++){
            int b=pc[j]; if(b>4)continue;
            int a=ids[j],v=full^a;
            for(int i=0;i<n;i++){
                int u=ids[i];if(v&~u)continue;
                int d=pc[i];sums[b][d][0]+=ff[j];
                sums[b][d][1]+=F[a&u];
            }
        }
        for(int b=0;b<=4;b++)for(int d=0;d<=m-b;d++)
            for(int l=0;l<2;l++)if(sums[b][d][l])bins[151+26*b+2*d+l].add(k,w,sums[b][d][l]);
    }
    int baseTops;
    void child(B* p,const B* up,U w,int Y){
        for(int i=0;i<=base;i++)F[i|mark]=F[i]+F[i&~Y];
        n=len;
        for(int j=0;j<len;j++){
            int v=L[j];
            if(!(Y&~v)){
                ids[n]=v|mark;pc[n]=pc[j]-1;
                ff[n]=F[v|mark];n++;
            }
        }
        p[11]=Y;analyze(12,w,p);
    }
    void init(int m,const B* p){
        baseTops=(1<<m)-1;
        for(int j=0;j<m;j++)baseTops&=~p[j];
        F[0]=1;L[0]=0;len=1;
        for(int j=0;j<m;j++){
            int n=len;
            for(int x=0;x<(1<<j);x++)F[x|(1<<j)]=F[x]+F[x&~p[j]];
            for(int a=0;a<n;a++)if(!(p[j]&~L[a]))L[len++]=L[a]|(1<<j);
        }
        for(int i=0;i<len;i++){
            int v=L[i];ids[i]=v;ff[i]=F[v];pc[i]=m-pop(v);
        }
        n=len;
    }
    void parent(const B* row){
        constexpr int m=11; tag=row[0];
        B p[12]={};copy(row+3,row+14,p);
        Ideal ideals[1<<m];ideals[0]={0,1,0};
        u64 weight=(u64(row[1])<<32)|row[2];
        unsigned up[12]={};u64 val[m];
        unsigned maxd=0,ties=0;u64 best=0;
        for(int j=0;j<m;j++){
            unsigned deg=__builtin_popcount(p[j]);val[j]=pow12[deg];u64 score=0;
            for(unsigned z=p[j];z;z&=z-1){
                unsigned i=__builtin_ctz(z);
                up[i]|=1u<<j;score+=val[i];
            }
            if(deg>maxd||(deg==maxd&&score>best)){maxd=deg;best=score;ties=0;}
            if(deg==maxd&&score==best)ties++;
        }
        unsigned seen=0,num=1;
        for(unsigned j=0;j<m;j++){
            if(seen>>j&1)continue;
            unsigned twin[12]={};unsigned u=0;
            for(unsigned k=j;k<m;k++)if(p[k]==p[j]&&up[k]==up[j]){
                twin[u+1]=twin[u]|(1u<<k);++u;
            }
            assert(u);seen|=twin[u];
            unsigned limit=num;
            for(unsigned h=0;h<limit;h++){
                const auto &x=ideals[h];
                if(p[j]&~x.set)continue;
                if(u==1)ideals[num++]={x.set|twin[1],x.mult,x.score+val[j]};
                else for(unsigned i=1;i<=u;i++)
                    ideals[num++]={x.set|twin[i],x.mult*choose[u][i],x.score+val[j]*i};
            }
        }

        init(m,p);for(int i=0;i<len;i++)pc[i]++;
        assert(len==F[base]);
        // use base data from the 11-point parent
        for(unsigned h=0;h<num;h++){
            auto &x=ideals[h];unsigned deg=__builtin_popcount(x.set);
            if(deg<maxd||(deg==maxd&&x.score<best))continue;
            unsigned den=deg==maxd&&x.score==best?ties+1:1;
            assert(unit%den==0);
            u64 factor=12*(unit/den)*x.mult;
            W w=W(weight)*factor;
            assert(w>0&&w<(W(1)<<64));

            child(p,up,(U)w,x.set);
        }
    }
};
int main(int argc,char** argv){

    assert(argc==5);int m=atoi(argv[3]);mode=atoi(argv[4]);assert(m>=6&&m<=12);
    int start=atoi(argv[1]),stop=atoi(argv[2]);
    assert(start>=0&&stop<=48659250&&start<stop);
    for(int i=0;i<12;i++){
        choose[i][0]=choose[i][i]=1;
        for(int j=1;j<i;j++)choose[i][j]=choose[i-1][j-1]+choose[i-1][j];
        if(i>0&&i<11)pow12[i]=pow12[i-1]*12;
    }


    if(m==12&&mode==1&&stop-start>=16000&&ifstream("cut19/core6raw/0-16.txt")){
        // Reuse CPU workers once the other batches have finished.
        int workers=5;
        if(ifstream("cut19/X_19_4_5.txt"))workers+=2;
        if(ifstream("arm13-src12.txt"))workers+=1;
        if(ifstream("corner13-src12.txt"))workers+=2;
        if(ifstream("fourcap-src12.txt"))workers+=2;
        if(ifstream("core7-src11.txt"))workers+=2;
        omp_set_num_threads(min(workers,omp_get_num_procs()));
    }
    cerr<<"workers "<<omp_get_max_threads()<<endl;
    vector<Tile> batch(omp_get_max_threads());
    double t0=omp_get_wtime();U count=0,hit=0;
    if(m<12){
        ifstream file(m==11?"expanded11.bin":m==10?"atlas10.bin":"atlas"+to_string(m)+".tsv",ios::binary);
        assert(file);start=0;stop=UN[m];
        for(int off=0;off<stop;off+=65536){
            int r=min(stop-off,65536);
            vector<B> db(r*(m+3));
            if(m>=10)file.read((char*)db.data(),db.size()*4);
            else for(auto& x:db)file>>x;
            assert(file);
            #pragma omp parallel for schedule(dynamic,16)
            for(int j=0;j<r;j++){
                auto a=db.data()+j*(m+3);assert(a[0]==off+j);
                U w=(m==11?(U(a[1])<<32):0)+a[2];
                auto& t=batch[omp_get_thread_num()];t.init(m,a+3);t.analyze(m,w,a+3);
            }
        }
        for(auto& a:batch)count+=a.count;
        cerr<<"control "<<m<<" "<<count<<" wall "<<omp_get_wtime()-t0<<endl;
    }else{
    ifstream fin("expanded11.bin",ios::binary);assert(fin);
    fin.seekg(start*56ull);


    for(int off=start;off<stop;off+=65536){
        int n=min(65536,stop-off);vector<B> ptr(14*n);assert(fin.read((char*)ptr.data(),n*56));
        #pragma omp parallel for schedule(dynamic,8)
        for(int j=0;j<n;j++){
            B* a=ptr.data()+14*j;assert(a[0]==off+j);batch[omp_get_thread_num()].parent(a);
        }
        count=hit=0;
        for(auto& v:batch)count+=v.count,hit+=v.hit;
        if((off-start)%1048576==0||off+n==stop)cerr<<"parent "<<off+n<<" children "<<count<<" eligible "<<hit<<" wall "<<omp_get_wtime()-t0<<endl;
    }

    }
    if(m==12){
        auto name="cut19/sixcache/"+to_string(start)+"-"+to_string(stop)+".bin";
        auto tmp=name+".part";
        ofstream fout(tmp,ios::binary);assert(fout);
        static_assert(sizeof(Tile::Obs)==32);U cnt=0;
        for(auto& t:batch){
            if(!t.aux.empty())assert(fout.write((char*)t.aux.data(),32*t.aux.size()));
            cnt+=t.aux.size();
        }
        assert(cnt==count);fout.close();assert(fout.good());
        assert(!rename(tmp.c_str(),name.c_str()));
    }
    mpz_class total=0,prior=0;vector<mpz_class> sums(NST);
    for(auto& a:batch){
        total+=a.mass.val();prior+=a.weight.val();
        for(int j=0;j<NST;j++)sums[j]+=a.bins[j].val();
    }
    cout<<m<<" "<<(m==12?unit*unit:m==11?unit:1)<<" "<<count<<" "<<prior<<" "<<total<<"\n";
    for(int j=0;j<NST;j++)cout<<j<<" "<<sums[j]<<"\n";
}
