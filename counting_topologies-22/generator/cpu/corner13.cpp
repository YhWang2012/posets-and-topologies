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
    void analyze(int m,U w,int tops){
        ++count;
        const int full=(1<<m)-1;
        int old[14]={},oldf[14]={};
        U init=0,ee=0;
        int fh[4096];
        for(int j=0;j<n;j++){
            int x=ids[j];U a=ff[j],q=a+F[full^x];
            init+=q*q;ee+=a;fh[j]=q;
            old[pc[j]]++;oldf[pc[j]]+=a;
        }
        U p2=U(n)*n+2*ee,p3=U(n)*n*n+6*n*ee+3*init;
        mass.add(p3,w,1);weight.add(1,w,1);
        hit+=n;
        W s[34]={};
        // Each X in J(R) is the lower set of the extra maximum.
        for(int i=0;i<n;i++){
            int x=ids[i],v=full^x,card=n+F[v];
            int den=1+pop(tops&v);
            U mul=360360/den;
            U e=ee,t=0;
            unsigned a[13]={},b[13]={};
            for(int j=0;j<n;j++){
                int y=ids[j];
                unsigned z=fh[j]+F[v&~y];
                t+=z*z;
                if(!(x&~y)){
                    int c=pc[j];unsigned inc=F[y^x];
                    a[c]++;b[c]+=ff[j]+inc;
                    e+=ff[j]+inc;
                    z=fh[j]+inc;
                    t+=z*z;
                }
            }
            U k2=U(card)*card+2*e;
            U k3=U(card)*card*card+6*card*e+3*t;
            W sq=W(k3)*k3*mul,pair=W(k2)*k3*mul;
            s[0]+=mul;s[1]+=mul*card;
            s[2]+=W(mul)*k3;s[3]+=sq;
            // Complete u-v split: the new point is in I or it is excluded.
            for(int j=0;j<6;j++){
                int d=j+2;
                s[4+j]+=sq*(old[d-1]+a[d]);
                s[10+j]+=pair*(oldf[d-1]+b[d]);
                s[16+j]+=k3*U(a[d]);
                s[22+j]+=k2*U(b[d]);
                s[28+j]+=k3*U(b[d]);
            }
        }
        for(int i=0;i<34;i++)bins[i].add(s[i],w,i<16?1:i<28?p3:p2);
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
        if((off-start)%1048576==0||off+n==stop)cerr<<"parent "<<off+n<<" children "<<count<<" eligible "<<hit<<" wall "<<omp_get_wtime()-t0<<endl;
    }

    }
    mpz_class total=0,prior=0;vector<mpz_class> sums(NST);
    for(auto& a:batch){
        total+=a.mass.val();prior+=a.weight.val();
        for(int j=0;j<NST;j++)sums[j]+=a.bins[j].val();
    }
    cout<<m<<" "<<(m==12?unit*unit:m==11?unit:1)<<" "<<count<<" "<<prior<<" "<<total<<"\n";
    for(int j=0;j<34;j++)cout<<j<<" "<<sums[j]<<"\n";
}
