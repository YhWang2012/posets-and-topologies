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
        assert((y>>64)==0);
        W t=(W)(U)k*(U)y+z[0];
        z[0]=t;
        t=(t>>64)+(k>>64)*(U)y+z[1];
        z[1]=t;
        t=(t>>64)+z[2]; z[2]=t;z[3]+=t>>64;
    }
    mpz_class val()const{mpz_class r;mpz_import(r.get_mpz_t(),4,-1,sizeof(U),0,0,z);return r;}
};
struct Data{
    int s,t,wide=0,off=0,lim=0;
    ifstream db,kv;
    vector<B>a,v;
    vector<W> h;
    Data(int s,int t):s(s),t(t){
        db.open(s<10?"atlas"+to_string(s)+".tsv":s==10?"atlas10.bin":"expanded11.bin",ios::binary);
        assert(db);
        if(s<=5)kv.open("cut19/mixed"+to_string(s)+"_"+to_string(t)+".txt");
        else if(s<10)kv.open("mixed"+to_string(s)+to_string(t)+".out");
        if(!kv.is_open()){
            string fn="K"+to_string(s)+to_string(t)+".bin";
            wide=4;off=1;lim=3;
            if(s==10&&t==4)fn="K10small.bin",wide=6,off=3,lim=2;
            if(s==11&&t==4)fn="K11345.bin",wide=7,off=3,lim=2;
            if(s==10&&t==5)fn="K10.bin",wide=6,off=1,lim=2;
            if(s==10&&t==6)fn="K10.bin",wide=6,off=3;
            if(s==11&&t==5)fn="K11345.bin",wide=7,off=5,lim=2;
            kv.open(fn,ios::binary);
            if(!kv)cerr<<"missing "<<fn<<endl;
        }
        assert(kv);
    }
    void load(int first,int n){
        a.resize(n*(s+3));
        if(s>=10){db.read((char*)a.data(),a.size()*4);assert(db);}
        else for(B&x:a)if(!(db>>x))abort();
        if(wide){
            v.resize(n*wide);kv.read((char*)v.data(),v.size()*4);assert(kv);
        }else{
            h.resize(n);
            for(int i=0;i<n;i++){
                int m,r,j,w;string k;
                if(s<=5)kv>>j>>k;
                else{kv>>m>>r>>j>>w>>k;assert(m==s&&r==t&&w==int(a[i*(s+3)+2]));}
                assert(kv&&j==first+i);
                h[i]=number(k);
            }
        }
    }
    W value(int i)const{
        if(!wide)return h[i];
        const B* x=v.data()+i*wide;
        W k=0;
        for(int j=off+lim-1;j>=off;j--)k=(k<<32)+x[j];
        return k;
    }
};
#include "rank9.cpp"
int m,N,d,u,l,s,g,t;
U downMask[64],upMask[64];
struct Work{
    int ls[2048],xs[512],us[512],up[12],sel[2048],sig[2048];
    vector<Acc> total;
    vector<U> cnt;
    vector<int> touch;
    Acc mass,prior;
    Work():total(UN[m]),cnt(UN[m]){}
    inline void hit(U k,U x=1){
        if(!x)return;int j=rank9::lookup(k);assert(j>=0 && j<UN[m]);
        if(cnt[j]==0)touch.push_back(j);
        cnt[j]+=x;
    }
    void run(const B* z,W k,U w){
        assert(w&&k);
        prior.add(1,w,1);mass.add(k,w,1);
        int all=(1<<s)-1,len=1,nx=0,nu=0;
        ls[0]=0;
        for(int b=0;b<s;b++){
            int p=z[b],hi=len;
            assert(p<(1<<b));
            for(int j=0;j<hi;j++)if(!(p&~ls[j]))ls[len++]=ls[j]|(1<<b);
        }
        for(int q=0;q<len;q++){
            int x=ls[q],a=pop(x);
            if(a==g) xs[nx++]=x;
            if(a==s-u)us[nu++]=all^x;
        }
        for(int ia=0;ia<nx;ia++){
            int x=xs[ia],idx=d+1;
            U code=((1ULL<<d)-1)<<pos(d);
            for(int q=x;q;q&=q-1,idx++)code|=((U)_pext_u32(z[bit(q)],x)<<(d+1))<<pos(idx);
            for(int ib=0;ib<nu;ib++){
                int b=us[ib];
                if(b&~x)continue;
                U base=code;
                for(int y=b;y;y&=y-1){
                    int p=d+1+pop(x&((y&-y)-1));base|=((1ULL<<(d+1))-1)<<pos(p);
                }
                if(!d){hit(base);continue;}

                int ae=x^b,n=0;
                U F[256]={},sig[256];int trace[256],cnts[256];
                for(int h=0;h<len;h++){
                    int J=ls[h];if(J&b)continue;
                    int a=_pext_u32(J,ae);
                    if(!F[a]){
                        U mask=0;
                        for(int y=ae&~J;y;y&=y-1){
                            int j=d+1+pop(x&((y&-y)-1));mask|=1ULL<<pos(j);
                        }
                        sig[n]=mask;trace[n++]=a;
                    }
                    F[a]|=1ULL<<_pext_u32(J,~x);
                }
                for(int r=0;r<n;r++)cnts[r]=__builtin_popcountll(F[trace[r]]);
                if(d==1){
                    for(int r=0;r<n;r++)hit(base|sig[r],cnts[r]);
                }
                if(d==2){
                    for(int i=0;i<n;i++){
                        U anchor=base|sig[i];
                        for(int j=0;j<n;j++){
                            U code=anchor|(sig[j]<<1);
                            hit(code,cnts[i]*cnts[j]);
                            if(!(trace[i]&~trace[j])){
                                int wt=0;
                                for(U q=F[trace[j]];q;q&=q-1)wt+=__builtin_popcountll(F[trace[i]]&downMask[__builtin_ctzll(q)]);
                                hit(code|1,2*wt);
                            }
                        }
                    }
                }
                if(d==3){
                    for(int mid=0;mid<n;mid++){
                        int low[64],high[64],both[64][64]={},fork1[64][64]={},fork2[64][64]={},one[64]={};
                        for(U q=F[trace[mid]];q;q&=q-1){
                            int a=__builtin_ctzll(q);
                            for(int j=0;j<n;j++){
                                low[j]=(trace[j]&~trace[mid])?0:__builtin_popcountll(F[trace[j]]&downMask[a]);
                                high[j]=(trace[mid]&~trace[j])?0:__builtin_popcountll(F[trace[j]]&upMask[a]);
                                one[j]+=low[j];
                            }
                            for(int i=0;i<n;i++)for(int j=0;j<n;j++){
                                both[i][j]+=low[i]*high[j];
                                fork1[i][j]+=high[i]*high[j];
                                fork2[i][j]+=low[i]*low[j];
                            }
                        }
                        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
                            U code=base|sig[i]|(sig[mid]<<1)|(sig[j]<<2);
                            hit(code,cnts[i]*cnts[mid]*cnts[j]);
                            hit(code|1,6*one[i]*cnts[j]);
                            hit(code|7,6*both[i][j]);
                            hit(base|3|sig[mid]|(sig[i]<<1)|(sig[j]<<2),3*fork1[i][j]);
                            hit(base|6|sig[i]|(sig[j]<<1)|(sig[mid]<<2),3*fork2[i][j]);
                        }
                    }
                }
            }
        }
        for(int j:touch){
            total[j].add(k,w,cnt[j]);
            cnt[j]=0;
        }
        touch.clear();
    }
};
int main(int argc,char**argv){
    assert(argc==6);
    m=atoi(argv[1]);N=atoi(argv[2]);d=atoi(argv[3]);u=atoi(argv[4]);l=atoi(argv[5]);
    g=m-1-d;s=g+l;t=N-m-l;
    assert(0<=d&&d<=3&&0<=u&&u<=g&&0<=l&&t>=0&&s>=1&&s<=11&&l<=6&&m==9);
    rank9::load();
    for(int x=0;x<(1<<l);x++)for(int y=0;y<(1<<l);y++)if(!(x&~y)){
        downMask[y]|=1ULL<<x;upMask[x]|=1ULL<<y;
    }
    double start=omp_get_wtime();
    Data db(s,t);
    int nt=omp_get_max_threads();
    vector<Work> work(nt);
    W k0=0;
    for(int first=0;first<UN[s];first+=65536){
        int n=min(65536,UN[s]-first);
        db.load(first,n);
        if(!first)k0=db.value(0);
        #pragma omp parallel for schedule(dynamic,256)
        for(int i=0;i<n;i++){
            const B* a=db.a.data()+i*(s+3);
            assert(int(a[0])==first+i);
            U w=(s<11)?a[2]:(U(a[1])<<32)+a[2];
            work[omp_get_thread_num()].run(a+3,db.value(i),w);
        }
    }
    mpz_class mass=0,prior=0;
    vector<mpz_class> S(UN[m]);
    for(auto& e:work){
        mass+=e.mass.val();prior+=e.prior.val();
        for(int i=0;i<UN[m];i++)S[i]+=e.total[i].val();
    }
    Acc first;first.add(k0,1,1);
    cout<<m<<" "<<N<<" "<<d<<" "<<u<<" "<<l<<" "<<s<<" "<<t<<" "<<(s==11?27720:1)<<" "<<first.val()<<" "<<prior<<" "<<mass<<"\n";
    for(int i=0;i<UN[m];i++)cout<<i<<" "<<S[i]<<"\n";
    cerr<<"deleted "<<m<<" "<<N<<" "<<d<<" "<<u<<" "<<l<<" via "<<s<<" "<<t<<" time "<<omp_get_wtime()-start<<endl;
}
