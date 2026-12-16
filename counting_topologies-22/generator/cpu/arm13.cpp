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

constexpr int NST=48;
int mode;
struct Tile{
    Acc bins[NST],weight,mass;
    U count=0,hit=0;
    int F[4096],L[4096],len;
    int ids[4096],ff[4096],pc[4096],n;

    struct Cell {int mask,cap; U k2,k3;};
    int vis[4096];
    int zL[4096],zM[4096];
    U zR[4096];
    int up0[4096];
    U X2[4096],X3[4096];
    struct DK {U two[2],three[2];};
    void analyze(int m,U w,int tops){
        ++count;
        const int full=(1<<m)-1;
        U h0=0,ee=0;
        int fh[4096];
        int lim=0;int Z[4][225],nz[4]={};
        fill(vis,vis+full+1,0);
        for(int i=0;i<n;i++){
            int x=ids[i],a=ff[i],g=F[full^x],s=a+g;
            ee+=a; h0+=U(s)*s;fh[i]=s;
            vis[x]=i+1;zL[x]=s;zM[x]=g*g;
            int d=pc[i];
            if(d>0&&d<=3)Z[d][nz[d]++]=x;
        }
        U p2=U(n)*n+2*ee,p3=val3(n,ee,h0);
        mass.add(p3,w,1);weight.add(1,w,1);
        hit+=n;
        // Poset zeta follows the order of labels. A cover deletes one bit.
        // zM is inverse upper zeta: ordered pairs with the stated intersection.
        int edgeL[24576],edgeH[24576],ne=0;
        for(int bit=1;bit<=full;bit*=2){
            for(int i=0;i<n;i++){
                int x=ids[i],u=x^bit;
                if(!(x&bit)||!vis[u])continue;
                zL[x]+=zL[u];zM[u]-=zM[x];
                edgeL[ne]=u;edgeH[ne++]=x;
            }
        }
        for(int i=0;i<n;i++){
            int x=ids[i];
            assert(zM[x]>=0);
            zR[x]=2*U(zL[x])+U(zM[x])*F[x];
        }
        for(int i=ne-1;i>=0;i--)zR[edgeL[i]]+=zR[edgeH[i]];
        Cell grp[4][225];int at[4]={};
        U dz2[12]={},dz3[12]={},d2=0,d3=0;
        for(int b=1;b<=3;b++){
            for(int j=0;j<nz[b];j++){
                int x=Z[b][j],a=full^x;
                U u=0,h=0;
                for(int l=0;l<n;l++){
                    int t=ids[l];
                    if(t&a)continue;
                    u+=ff[l];if(b==1){int r=ff[l]+F[x^t];h+=r*r;}
                }
                U f=F[x];auto &v=grp[b][j];
                v={a,a&tops,f*f+2*u,b==1?val3(f,u,h):0};
                if(b==1){
                    int r=bit(a);
                    dz2[r]=v.k2;dz3[r]=v.k3;
                    d2+=v.k2;d3+=v.k3;
                }
            }
        }
        // P3 and P4 carry factors 12*p divided by the number of maximal
        // points of the distinguished p-set after adding the last element.
        U p3all[4096],p3exc[12][4096];W s[9]={};
        U S2[4096],S3[4096];
        for(int i=0;i<n;i++){
            int x=ids[i];auto c=n+F[full^x];U e=ee,t=h0+zR[x];
            for(int j=i;j<n;j++){
                int y=ids[j];if(x&~y)continue;
                int a=F[x^y];e+=ff[j]+a;
                int b=fh[j]+a;t+=b*b;
            }
            U k2=X2[i]=U(c)*c+2*e,k3=X3[i]=val3(c,e,t);
            U a=d2,b=d3;
            for(int r=tops&~x;r;r&=r-1){a-=dz2[bit(r)];b-=dz3[bit(r)];}
            S2[i]=a;S3[i]=b;
            U z4=0;
            for(int j=0;j<nz[3];j++){
                auto u=grp[3][j];
                z4+=u.k2*(48/(1+pop(u.cap&~x)));
            }
            s[6]+=W(k3)*c*z4;
            s[7]+=W(k2)*k2*z4;
            U exc[12]={},z3=0;
            for(int j=0;j<nz[2];j++){
                auto u=grp[2][j];
                U v=u.k2*(36/(1+pop(u.cap&~x)));
                z3+=v;
                exc[bit(u.cap)]+=v;
                if(pop(u.cap)==2)exc[bit(u.cap&(u.cap-1))]+=v;
            }
            p3all[i]=z3;
            for(int j=0;j<nz[1];j++){
                int r=bit(grp[1][j].mask);p3exc[j][i]=z3-exc[r];
            }
        }
        for(int b=2;b<=3;b++){
            for(int j=0;j<nz[b];j++){
                int u=grp[b][j].mask,x=full^u,fx=F[x];
                U z2=d2,z3=d3;
                for(int r=tops&u;r;r&=r-1){z2-=dz2[bit(r)];z3-=dz3[bit(r)];}
                int end=vis[x];
                for(int i=0;i<end;i++){
                    int a=ids[i];if(a&u)continue;
                    U m1=fx+F[x^a];
                    s[b-2]+=W(X3[i])*(z3+S3[i]);
                    if(b==2)s[2]+=W(X2[i])*m1*(z3+S3[i]);
                    s[b+1]+=W(X3[i])*m1*(z2+S2[i]);
                }
            }
        }
        // K_2(T + x) obtained by one upper zeta on T.
        for(int j=0;j<nz[1];j++){
            int u=grp[1][j].mask,x=full^u,fx=F[x];
            U eold=(grp[1][j].k2-U(fx)*fx)/2;
            int end=vis[x];
            for(int i=0;i<n;i++){
                int a=ids[i];up0[a]=(a&u)?0:F[a]+F[x^a];
            }
            for(int i=ne-1;i>=0;i--)up0[edgeL[i]]+=up0[edgeH[i]];
            for(int i=0;i<end;i++){
                int a=ids[i];if(a&u)continue;
                U m1=fx+F[x^a];
                U m2=m1*m1+2*(eold+up0[a]);
                U v=p3exc[j][i];
                s[5]+=W(X3[i])*m1*v;
                s[8]+=W(X2[i])*m2*v;
            }
        }
        for(int i=0;i<9;i++)bins[i].add(s[i],w,1);
    }
    static inline U val3(U c,U e,U h){
        return c*c*c+6*c*e+3*h;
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
        analyze(12,w,(baseTops&~Y)|mark);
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
        constexpr int m=11;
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

    assert(argc==5);int m=atoi(argv[3]);mode=atoi(argv[4]);assert(m>=8&&m<=12);
    int start=atoi(argv[1]),stop=atoi(argv[2]);
    assert(start>=0&&stop<=48659250&&start<stop);
    for(int i=0;i<12;i++){
        choose[i][0]=choose[i][i]=1;
        for(int j=1;j<i;j++)choose[i][j]=choose[i-1][j-1]+choose[i-1][j];
        if(i>0&&i<11)pow12[i]=pow12[i-1]*12;
    }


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
                auto& t=batch[omp_get_thread_num()];t.init(m,a+3);t.analyze(m,w,t.baseTops);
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
        if((off-start)%262144==0||off+n==stop)cerr<<"parent "<<off+n<<" children "<<count<<" eligible "<<hit<<" wall "<<omp_get_wtime()-t0<<endl;
    }

    }
    mpz_class total=0,prior=0;vector<mpz_class> sums(NST);
    for(auto& a:batch){
        total+=a.mass.val();prior+=a.weight.val();
        for(int j=0;j<NST;j++)sums[j]+=a.bins[j].val();
    }
    cout<<m<<" "<<(m==12?unit*unit:m==11?unit:1)<<" "<<count<<" "<<prior<<" "<<total<<"\n";
    for(int j=0;j<9;j++)cout<<j<<" "<<sums[j]<<"\n";
}
