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

    int vis[4096];
    int el[24576],eh[24576],ne;
    int s[4096],hi[4096],topsOf[4096];
    U d[4096],square[4096],pairJoin[4096],fd[4096];
    unsigned mult[4096];
    unsigned left[4096],right[4096];
    U row[4096],sng1[4096],sng2[4096];
    int small[6][800],sz[6];
    static inline U kfour(U n,U e,U a2,U a3,U h,U D,U C){
        return n*n*n*n + 12*n*n*e + 12*e*e + 12*n*a2 + 4*a3 + 24*h + 12*D + 6*C;
    }
    void analyze(int m,U w,int tops){
        const int full=(1<<m)-1;
        ++count;hit+=n;
        U e0=0,a2=0,a3=0;
        fill(sz,sz+6,0);
        fill(vis,vis+full+1,-1);
        for(int i=0;i<n;i++){
            int u=ids[i];vis[u]=i;
            int H=hi[i]=F[full^u];
            U v=s[i]=ff[i]+H;
            e0+=ff[i];a2+=v*v;a3+=v*v*v;
            d[i]=square[i]=mult[i]=pairJoin[i]=0;
            if(pc[i]<=5)small[pc[i]][sz[pc[i]]++]=i;
            topsOf[i]=tops&~u;
        }
        mass.add(U(n)*n*n+6*n*e0+3*a2,w,1);weight.add(1,w,1);
        ne=0;
        for(int b=1;b<=full;b+=b){
            for(int i=0;i<n;i++){
                int y=ids[i];
                if((y&b)&&vis[y^b]>=0){el[ne]=vis[y^b];eh[ne++]=i;}
            }
        }

        U e2=0,D0=0,C0=0;
        for(int j=0;j<n;j++){
            mult[j]=hi[j]*hi[j];
            row[j]=s[j];
        }
        for(int k=0;k<ne;k++){
            int i=el[k],j=eh[k];
            row[j]+=row[i];
            mult[i]-=mult[j];
        }
        for(int i=0;i<n;i++){
            assert(mult[i]<=unsigned(hi[i]*hi[i]));
            C0+=U(mult[i])*ff[i]*ff[i];e2+=row[i]*s[i];
        }
        U kd1[12]={},kd2[12]={},m1=0,m2=0;
        for(int b:{1,2})for(int j=0;j<sz[b];j++){
            int i=small[b][j],x=ids[i];U e=0;
            for(int l=0;l<=i;l++)if(!(ids[l]&~x))e+=ff[l];
            fd[i]=U(ff[i])*ff[i]+2*e;
            if(b==1){
                int z=bit(full^x);
                m1+=kd1[z]=ff[i];m2+=kd2[z]=fd[i];
            }
        }
        for(int i=0;i<n;i++){
            U x=m1,y=m2;
            for(int l=topsOf[i];l;l&=l-1){int b=bit(l);x-=kd1[b];y-=kd2[b];}
            sng1[i]=x;sng2[i]=y;
        }
        W result[22]={};


        U Q[4096],K2[4096];

        // X lanes are independent. For n<=180, C changes by at most 4*n^4,
        // each zeta contains at most 3*e0 < 65536 units and the final dot
        // product is at most 27*n*n*e0 < 2^32 only in the smaller orders.
        int start=0;
        if(n<=180){
            typedef unsigned V __attribute__((vector_size(32)));
            auto vv=[](int a)->V {return V{}+unsigned(a);};
            auto gather=[&](V a)->V{return (V)_mm256_i32gather_epi32(F,(__m256i)a,4);};
            struct Big{V lo={},hi={};
                void add(V a){V w=lo+a;hi-=(V)(w<lo);lo=w;}
                U at(int i)const{return U(lo[i])+(U(hi[i])<<32);}
            };
            alignas(32) V zr[180],fr[180],ar[180]={};
            for(;start+8<=n;start+=8){
                V x=(V)_mm256_loadu_si256((__m256i*)(ids+start)),v=x^vv(full);
                V ee={},ss={},C={},r={},g={},above={};
                Big tt,h;
                for(int j=0;j<n;j++){
                    V y=vv(ids[j]);
                    V ok=(V)((x&~y)==V{});
                    V t=gather(x&y),p=gather(v&~y),z=gather(y^x)&ok;
                    r+=t*t;g+=t*p;
                    V a=vv(s[j])+p,b=(vv(s[j])+z)&ok,u=(vv(ff[j])+z)&ok;
                    ee+=u;C+=vv(mult[j])*u*u;
                    above+=z*z;ar[j]+=z*z;
                    ss+=a*a+b*b;tt.add(a*a*a+b*b*b);
                    zr[j]=a|(b<<16);
                    fr[j]=(a+b)|(b<<16);
                }
                for(int k=0;k<ne;k++)zr[eh[k]]+=zr[el[k]];
                for(int j=0;j<n;j++){
                    V a=zr[j],b=fr[j];h.add((a&vv(65535))*(b&vv(65535))+(a>>16)*(b>>16));
                }
                for(int k=0;k<8;k++){
                    int j=start+k;
                    square[j]=2*U(r[k]);d[j]+=above[k]+2*U(g[k]);
                    D0+=above[k];pairJoin[j]=above[k];
                    U e=e0+ee[k],c=n+hi[j];
                    Q[j]=kfour(c,e,ss[k],tt.at(k),h.at(k),0,C[k]);
                    K2[j]=c*c+2*e;
                }
            }
            for(int j=0;j<n;j++)for(int l=0;l<8;l++)d[j]+=ar[j][l];
        }
        for(int i=start;i<n;i++){
            int x=ids[i],v=full^x;
            U c=n+hi[i],e=e0,ss=0,tt=0,h=0,C=0;
            U r=0,g=0,above=0;
            for(int j=0;j<n;j++){
                int y=ids[j];
                unsigned t=F[x&y],p=F[v&~y];
                r+=t*t;g+=t*p;
                unsigned a=s[j]+p,b=0;
                if(!(x&~y)){
                    int z=F[y^x];
                    b=s[j]+z;
                    U u=ff[j]+z;
                    e+=u;C+=mult[j]*u*u;
                    above+=z*z;d[j]+=z*z;
                }
                left[j]=a;right[j]=b;
                ss+=a*a+b*b;tt+=U(a)*a*a+U(b)*b*b;
                row[j]=a+(U(b)<<32);
            }
            square[i]=2*r;
            d[i]+=above+2*g;
            D0+=above;
            pairJoin[i]=above;
            for(int k=0;k<ne;k++)row[eh[k]]+=row[el[k]];
            for(int j=0;j<n;j++){
                h+=U(B(row[j]))*(left[j]+right[j])+(row[j]>>32)*right[j];
            }
            Q[i]=kfour(c,e,ss,tt,h,0,C);
            K2[i]=c*c+2*e;
        }
        for(int k=0;k<ne;k++)pairJoin[el[k]]-=pairJoin[eh[k]];
        for(int i=0;i<n;i++){
            assert(pairJoin[i]<=U(n)*n*n);
            d[i]+=ff[i]*pairJoin[i];
        }
        for(int k=ne-1;k>=0;k--){
            d[el[k]]+=d[eh[k]];
            square[el[k]]+=square[eh[k]];
        }
        U k0=kfour(n,e0,a2,a3,e2,D0,C0);
        bins[20].add(k0,w,1);
        for(int i=0;i<n;i++){
            U q=Q[i]+12*(D0+d[i])+6*(C0+square[i]);
            U c=n+hi[i],u2=K2[i];
            result[21]+=W(q)*(360360/(1+pop(topsOf[i])));
            zw[i]={q,W(q)*sng1[i],W(q)*sng2[i],W(q)*u2,W(q)*c};
        }
        accumulate(result,0,full,n,e0);
        for(int i=0;i<20;i++)bins[i].add(result[i],w,1);
        bins[21].add(result[21],w,1);
    }

    struct ZV {W k, f, e, r, s;};
    ZV zw[4096];
    struct Z2 {W k,f;};
    Z2 zz[4096];
    void accumulate(W* result,int x,int full,U n0,U e0){
        for(int i=0;i<ne;i++){
            auto &a=zw[eh[i]],&b=zw[el[i]];
            a.k+=b.k;a.f+=b.f;a.e+=b.e;a.r+=b.r;a.s+=b.s;
        }
        for(int j=0;j<n;j++)zz[j]={zw[j].k,zw[j].f};
        for(int i=0;i<ne;i++){
            auto &a=zz[eh[i]],&b=zz[el[i]];
            a.k+=b.k;a.f+=b.f;
        }
        U scale[8]={0,420,210,140,105,84,70,60};
        // Sum over T, an ideal whose complement is the other upset B.
        for(int i=0;i<n;i++){
            int b=pc[i];if(!b||b>7)continue;
            auto &a=zw[i];auto &k=zz[i];
            if(b>=3){
                result[3+b-3]+=a.k*(n0*n0+2*e0);
                if(b<=4)result[16+b-3]+=(a.k*ff[i]+k.k)*n0;
            }
            if(b>=2&&b<=4){
                result[8+b-2]+=a.e+a.k*sng2[i];
                if(b<=3)result[18+b-2]+=(a.k*ff[i]+k.k)*sng1[i]+a.f*ff[i]+k.f;
            }
            if(b<=2){
                int u=ids[i];
                for(int j=0;j<sz[2];j++){
                    int l=small[2][j],v=topsOf[l];if(v&~u)continue;
                    W w=6*a.k;
                    for(int p=v;p;p&=p-1)w-=3*zw[vis[u^(p&-p)]].k;
                    if(pop(v)==2)w+=2*zw[vis[u^v]].k;
                    result[11+b-1]+=w*fd[l];
                }
            }
            if(3<=b && b<=5){
                int v=topsOf[i];W r=0,s=0;
                for(int m=v;;m=(m-1)&v){
                    auto &h=zw[vis[full^m]];
                    W k=scale[1+pop(m)];if(pop(m)&1)k=-k;
                    r+=h.r*k;s+=h.s*k;
                    if(!m)break;
                }
                // Signed inclusion-exclusion takes place modulo 2^128.
                // The final nonnegative terms are all below that modulus.
                result[b-3]+=r*(b+1);
                result[13+b-3]+=s*(b+1)*ff[i];
            }
        }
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
        if((off-start)%131072==0||off+n==stop)cerr<<"parent "<<off+n<<" children "<<count<<" eligible "<<hit<<" wall "<<omp_get_wtime()-t0<<endl;
    }

    }
    mpz_class total=0,prior=0;vector<mpz_class> sums(NST);
    for(auto& a:batch){
        total+=a.mass.val();prior+=a.weight.val();
        for(int j=0;j<NST;j++)sums[j]+=a.bins[j].val();
    }
    cout<<m<<" "<<(m==12?unit*unit:m==11?unit:1)<<" "<<count<<" "<<prior<<" "<<total<<"\n";
    for(int j=0;j<22;j++)cout<<j<<" "<<sums[j]<<"\n";
}
