#include <algorithm>
#include <array>
#include <memory>
#include <chrono>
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

struct Gate{
    int op,a,b,c,n,idx;
};
struct Row{int j,gate;};
int m,t,blocks=0;
vector<Gate> prog;
vector<Row> outputs;
bool matrixop(int i){return i==1||i==4||i==5||i==6||i==7||i==8;}
int firstlive=-1;
void schema(){
    int n,h;cin>>n>>h>>m;
    prog.resize(n);outputs.resize(h);
    vector<int> end(n);
    for(int i=0;i<n;i++){
        auto& a=prog[i];
        cin>>a.op>>a.a>>a.b>>a.c>>a.n;
        assert(cin&&(a.op<=10||a.op==12||a.op==13));if(a.op==13&&firstlive<0)firstlive=i;
        for(int j:{abs(a.a),abs(a.b),abs(a.c)})end[j]=max(end[j],i);
    }
    assert(firstlive>2);
    for(int i=firstlive;i<n;i++)for(int j:{abs(prog[i].a),abs(prog[i].b),abs(prog[i].c)})
        if(j<firstlive)end[j]=n;
    for(auto& r:outputs){cin>>r.j>>r.gate;assert(cin&&prog[r.gate].n==m-1&&r.gate>=firstlive);}
    vector<int> free;
    for(int i=0;i<n;i++){
        auto& a=prog[i];
        if(matrixop(a.op)){
            a.idx=free.empty()?blocks++:free.back();
            if(free.size())free.pop_back();
        }else a.idx=i;
        for(int j:{abs(a.a),abs(a.b),abs(a.c)})if(j&&end[j]==i&&matrixop(prog[j].op)){
            free.push_back(prog[j].idx);end[j]=-1;
        }
    }
    cerr<<"graph schedule "<<n<<" outputs "<<h<<" temporary matrices "<<blocks<<endl;
}
template<class T>struct Store{
    size_t capacity=0;
    unique_ptr<T[]> a;
    void fit(int n){
        size_t s=size_t(blocks)*n*n+size_t(prog.size())*n;
        if(s>capacity){
            a.reset();a.reset(new T[s]);capacity=s;
        }
    }
};
struct Solver{
    vector<Acc> values;
    Acc sum;
    Store<U> small;
    Store<W> large;
    int n,full;
    unsigned short ids[2048],at[2048],F[2048],index[2048];
    vector<pair<unsigned short,unsigned short>> links;
    Solver():values(outputs.size()){}
    template<class T>inline void zeta(T* __restrict a,int sgn)const{
        if(sgn>0)for(auto p:links)a[p.second]+=a[p.first];
        else for(auto j=links.rbegin();j!=links.rend();++j)a[j->first]+=a[j->second];
    }
    template<class T>
    void eval(Store<T>& st,U w){
        st.fit(n);
        T* base=st.a.get();
        T* vec=base+size_t(blocks)*n*n;
        vector<T*> ptr(prog.size());
        for(int fixed=0;fixed<n;fixed++){
        for(int h=fixed?firstlive:1;h<(int)prog.size();h++){
            auto g=prog[h];int a=g.a,b=g.b;
            T* C=ptr[h]=matrixop(g.op)?base+size_t(g.idx)*n*n:vec+size_t(h)*n;
            T* A=ptr[abs(a)],*B=ptr[abs(b)];
            int N=n;
            switch(g.op){
              case 13:
                if(a>0)for(int j=0;j<N;j++)C[j]=!(ids[fixed]&~ids[j]);
                else for(int j=0;j<N;j++)C[j]=!(ids[j]&~ids[fixed]);
                break;
              case 12:{
                T v[2048];
                copy(A,A+N,C);copy(B,B+N,v);
                zeta(C,g.c);zeta(v,g.c);
                for(int j=0;j<N;j++)C[j]*=v[j];
                if(g.c==1)for(auto j=links.rbegin();j!=links.rend();++j){
                    assert(C[j->second]>=C[j->first]);C[j->second]-=C[j->first];
                }else for(auto j:links){
                    assert(C[j.first]>=C[j.second]);C[j.first]-=C[j.second];
                }
                break;
              }
              case 0:fill(C,C+N,T(1));break;
              case 1:
                for(int x=0;x<N;x++)for(int y=0;y<N;y++)C[x*N+y]=!(ids[x]&~ids[y]);
                break;
              case 2:
                for(int x=0;x<N;x++)C[x]=A[x]*B[x];
                break;
              case 3:
                if(abs(b)==1){
                    copy(A,A+N,C);zeta(C,b);
                }else if(b<0){
                    for(int x=0;x<N;x++){
                        T z=0;
                        for(int y=0;y<N;y++)z+=A[y]*B[x*N+y];
                        C[x]=z;
                    }
                }else{
                    fill(C,C+N,T(0));
                    for(int y=0;y<N;y++){
                        T m=A[y];
                        for(int x=0;x<N;x++)C[x]+=m*B[y*N+x];
                    }
                }
                break;
              case 4:
                for(int x=0;x<N;x++)for(int y=0;y<N;y++)C[x*N+y]=A[index[ids[x]|ids[y]]];
                break;
              case 5:
                for(int x=0;x<N;x++)for(int y=0;y<N;y++)C[x*N+y]=A[index[ids[x]&ids[y]]];
                break;
              case 6:
                for(int x=0;x<N;x++)for(int y=0;y<N;y++)
                    C[x*N+y]=(ids[x]&~ids[y])?0:F[ids[y]^ids[x]];
                break;
              case 7:
                for(int x=0;x<N;x++){
                    T* row=C+x*N;
                    if(a>0)for(int y=0;y<N;y++)row[y]=A[x*N+y]*B[y];
                    else for(int y=0;y<N;y++)row[y]=A[y*N+x]*B[y];
                    zeta(row,g.c);
                }
                break;
              case 8:
                if(a>0&&b>0)for(int j=0;j<N*N;j++)C[j]=A[j]*B[j];
                else for(int x=0;x<N;x++)for(int y=0;y<N;y++)
                    C[x*N+y]=A[a>0?x*N+y:y*N+x]*B[b>0?x*N+y:y*N+x];
                break;
              case 9:{
                T v=0;for(int i=0;i<N;i++)v+=A[i];
                *C=v;break;
              }
              case 10:*C=(*A)*(*B);break;
              default:abort();
            }
        }
        for(int j=0;j<(int)outputs.size();j++){
            W v=*ptr[outputs[j].gate];assert(v);
            values[j].add(v,w,1);
        }
        }
    }
    void take(const B* z,U w){
        n=1;full=(1<<t)-1;
        F[0]=1;ids[0]=0;
        for(int j=0;j<t;j++){
            int h=n;
            for(int i=0;i<h;i++)if(!(z[j]&~ids[i]))ids[n++]=ids[i]|(1<<j);
            for(int i=0;i<(1<<j);i++)F[i|(1<<j)]=F[i]+F[i&~z[j]];
        }
        assert(n==F[full]);
        fill(index,index+full+1,65535);
        for(int i=0;i<n;i++)index[ids[i]]=i;
        links.clear();
        for(int j=1;j<=full;j*=2)for(int i=0;i<n;i++){
            int a=ids[i];if(a&j)continue;
            int u=index[a|j];if(u!=65535)links.emplace_back(i,u);
        }
        sum.add(1,w,1);
        W bound=1;
        for(int j=1;j<m;j++)bound*=n;
        if(bound<=~U(0))eval(small,w);else eval(large,w);
    }
};
int main(int argc,char** argv){
    assert(argc==3);
    t=atoi(argv[1]);int sample=atoi(argv[2]);
    schema();
    assert(t>=6&&t<=11&&m<=10&&m+t<=19);
    int n=UN[t],count=0;
    double t0=omp_get_wtime();
    bool binary=t>=10;
    ifstream file(binary?(t==10?"atlas10.bin":"expanded11.bin"):("atlas"+to_string(t)+".tsv"),ios::binary);assert(file);
    vector<Solver> s(omp_get_max_threads());
    for(int off=0;off<n;off+=32768){
        int h=min(32768,n-off);
        vector<B> db(h*(t+3));
        if(binary)file.read((char*)db.data(),db.size()*4);
        else for(B& a:db)file>>a;
        assert(file);
        vector<int> pos;
        for(int j=0;j<h;j++){
            int k=off+j;
            if(!sample||(k+1LL)*sample/n!=1LL*k*sample/n)pos.push_back(j);
        }
        #pragma omp parallel for schedule(dynamic,4)
        for(int j=0;j<int(pos.size());j++){
            auto a=db.data()+pos[j]*(t+3);assert(a[0]==B(off+pos[j]));
            U w=(t==11?U(a[1])<<32:0)+a[2];
            s[omp_get_thread_num()].take(a+3,w);
        }
        count+=pos.size();
        if((off+h)%524288==0||off+h==n)cerr<<"transfer "<<m<<" "<<t<<" "<<off+h<<" count "<<count<<" seconds "<<omp_get_wtime()-t0<<endl;
    }
    mpz_class tot=0;
    for(auto& a:s)tot+=a.sum.val();
    cout<<m<<" "<<t<<" "<<count<<" "<<(t==11?27720:1)<<" "<<tot<<"\n";
    for(int j=0;j<(int)outputs.size();j++){
        mpz_class v=0;for(auto& a:s)v+=a.values[j].val();
        cout<<outputs[j].j<<" "<<v<<"\n";
    }
}
