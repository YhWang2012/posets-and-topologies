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
            if(s==10&&t==3)fn="K10small.bin",wide=6,off=1,lim=2;
            if(s==11&&t==3)fn="K11345.bin",wide=7,off=1,lim=2;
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

int m,N,d,u,l,s,g,t;

// Condition on a maximal pivot with d predecessors and no successors.
// Mask bits index subsets of the i extension labels. All ideals with equal
// intersection with the core are represented by one bitset.
U lo[64],hi[64];
struct Query{
    int target,ways;
    A p={},before={},after={};
    int cnt=0;
    U count(int mask,array<U,10> values)const{
        int best=0,maxscore=0;
        U factor=1;
        for(int z=mask;z;z&=z-1){
            int j=bit(z);
            if(!values[j])return 0;
            int deg=pop((before[j]|after[j])&mask),size=__builtin_popcountll(values[j]);
            if(!deg){mask^=1<<j;factor*=size;continue;}
            int score=deg*16+65-size;
            if(score>maxscore){maxscore=score;best=j;}
        }
        if(!mask)return factor;
        U total=0;
        for(U a=values[best];a;a&=a-1){
            int b=__builtin_ctzll(a);
            auto v=values;
            for(int z=before[best]&mask;z;z&=z-1)v[bit(z)]&=lo[b];
            for(int z=after[best]&mask;z;z&=z-1)v[bit(z)]&=hi[b];
            total+=count(mask^(1<<best),v);
        }
        return factor*total;
    }
    U apply(const U* f)const{
        if(!cnt){
            U x=ways;for(int j=0;j<d;j++)x*=__builtin_popcountll(f[p[j]]);return x;
        }
        array<U,10> v;
        for(int j=0;j<d;j++)v[j]=f[p[j]];
        return count((1<<d)-1,v)*ways;
    }
};
vector<vector<Query>> templ;
void prepare(int id,const A& Z){
    for(int r=0;r<m;r++){
        int D=Z[r];
        if(pop(D)!=d)continue;
        bool valid=true;
        for(int j=0;j<m;j++)if(Z[j]>>r&1)valid=false;
        if(!valid)continue;
        int M=((1<<m)-1)^D^(1<<r);
        A order={};int cur=0;
        for(int z=M;z;z&=z-1)order[cur++]=bit(z);
        do{
            int code=0;bool ok=true;
            for(int j=0;j<g;j++)for(int k=0;k<g;k++)if(Z[order[j]]>>order[k]&1){
                if(j<=k){ok=false;break;}
                code|=1<<(pos(j)+k);
            }
            if(!ok)continue;
            Query q;q.target=id;q.ways=1;
            int e=0;
            for(int z=D;z;z&=z-1,e++){
                int j=bit(z);int mask=Z[j]&D;
                for(int v=mask;v;v&=v-1)mask&=~Z[bit(v)];
                q.before[e]=_pext_u32(mask,D);
                for(int v=q.before[e];v;v&=v-1)q.after[bit(v)]|=1<<e;
                for(int k=0;k<g;k++)if(!(Z[order[k]]>>j&1))q.p[e]|=1<<k;
            }
            for(int j=0;j<d;j++)q.cnt+=q.before[j];
            if(!q.cnt)sort(q.p.begin(),q.p.begin()+d);
            bool found=false;
            for(auto it=templ[code].rbegin();it!=templ[code].rend()&&it->target==id;++it)
                if(it->before==q.before&&it->p==q.p){it->ways++;found=true;break;}
            if(!found)templ[code].push_back(q);
        }while(next_permutation(order.begin(),order.begin()+g));
    }
}
struct Slice{
    vector<Acc> bins;
    Acc mass,weight;
    explicit Slice(int n):bins(n){}
    void take(const B* z,W k,U w){
        mass.add(k,w,1);weight.add(1,w,1);
        int L[2048]={0},N=1;
        for(int j=0;j<s;j++){
            int n=N;
            for(int a=0;a<n;a++)if(!(z[j]&~L[a]))L[N++]=L[a]|(1<<j);
        }
        for(int j=0;j<N;j++){
            int X=L[j];
            if(pop(X)!=g)continue;
            int code=0,idx=0;
            for(int v=X;v;v&=v-1,idx++)code|=_pext_u32(z[bit(v)],X)<<pos(idx);
            if(templ[code].empty())continue;
            U f[64]={};
            for(int a=0;a<N;a++)f[_pext_u32(L[a],X)]|=U(1)<<_pext_u32(L[a],~X);
            for(auto& q:templ[code]){
                U x=q.apply(f);
                bins[q.target].add(k,w,x);
            }
        }
    }
};
int main(int argc,char** argv){
    assert(argc==6);
    m=atoi(argv[1]);N=atoi(argv[2]);d=atoi(argv[3]);l=atoi(argv[4]);
    g=m-d-1;s=g+l;t=N-m-l;
    assert(d>=3&&d<=9&&g>=0&&g<=6&&l>=0&&l<=6&&s<=11&&t>=0);
    for(int x=0;x<(1<<l);x++)for(int y=0;y<(1<<l);y++)if(!(x&~y)){
        hi[x]|=U(1)<<y;lo[y]|=U(1)<<x;
    }
    templ.resize(1<<pos(g));
    int id;vector<int> targets;
    while(cin>>id){
        A z={};for(int j=0;j<m;j++)cin>>z[j];assert(cin);
        prepare(targets.size(),z);targets.push_back(id);
    }
    assert(targets.size());
    vector<Slice> batch(omp_get_max_threads(),Slice(targets.size()));
    if(!s){batch[0].take(nullptr,number(argv[5]),1);}
    else{
        Data db(s,t);
        for(int first=0;first<UN[s];first+=32768){
            int n=min(32768,UN[s]-first);db.load(first,n);
            #pragma omp parallel for schedule(dynamic,16)
            for(int j=0;j<n;j++){
                auto a=db.a.data()+j*(s+3);assert(a[0]==first+j);
                U w=(s==11?(U(a[1])<<32):0)+a[2];
                batch[omp_get_thread_num()].take(a+3,db.value(j),w);
            }
        }
    }
    mpz_class mass=0,prior=0;vector<mpz_class> T(targets.size());
    for(auto& piece:batch){
        prior+=piece.weight.val();mass+=piece.mass.val();
        for(int j=0;j<(int)T.size();j++)T[j]+=piece.bins[j].val();
    }
    cout<<m<<" "<<N<<" "<<d<<" "<<l<<" "<<s<<" "<<t<<" "<<(s==11?27720:1)<<" "<<prior<<" "<<mass<<"\n";
    for(int j=0;j<(int)T.size();j++)cout<<targets[j]<<" "<<T[j]<<"\n";
    return 0;
}
