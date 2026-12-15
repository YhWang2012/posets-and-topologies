#include <map>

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

struct Schedule{
    struct Level {int free,pivot,below,above;};
    Level steps[6];
    void build(const int* z){
        int mask=(1<<l)-1,v[6]={},u[6]={};
        for(int j=0;j<l;j++){
            int a=z[j];
            assert(a<(1<<j));
            for(int r=a;r;r&=r-1)a&=~z[bit(r)];
            v[j]=a;
            for(int r=a;r;r&=r-1)u[bit(r)]|=1<<j;
        }
        int width=7,key=0;
        for(int part=0;part<=mask;part++){
            int h=pop(part);if(h>=width)continue;
            bool safe=true;
            for(int a=mask^part;a;a&=a-1)if(v[bit(a)]&~part){safe=false;break;}
            if(safe)width=h,key=part;
        }
        assert(width<=3);
        int h=0;
        while(true){
            Level& st=steps[h++];st.free=0;st.pivot=-1;
            int best=0;
            for(int r=mask;r;r&=r-1){
                int j=bit(r),x=pop((v[j]|u[j])&mask);
                if(!x)st.free|=1<<j;
                else if((key>>j&1)&&x*8+pop(v[j]&mask)>best){
                    st.pivot=j;
                    best=x*8+pop(v[j]&mask);
                }
            }
            mask^=st.free;
            if(!mask)break;
            assert(st.pivot>=0);st.below=v[st.pivot]&mask;
            st.above=u[st.pivot]&mask;
            mask^=1<<st.pivot;
        }
        assert(h<=4);
    }
};
Schedule sch[32768];
struct Record{
    W k;
    B w;
    int code;
    unsigned char b[6];
};
struct Maps{
    int down[512],number[512],allow[64];
    using Dom=array<unsigned short,6>;
    void init(const Query& q){
        int pred[10]={};
        for(int j=0;j<d;j++){
            assert(q.before[j]<(1<<j));
            pred[j]=1<<j;
            for(int r=q.before[j];r;r&=r-1)pred[j]|=pred[bit(r)];
        }
        down[0]=0;number[0]=1;
        for(int j=0;j<d;j++){
            int b=1<<j;
            for(int a=0;a<b;a++){
                down[b+a]=down[a]|pred[j];
                number[b+a]=number[a]+number[a&~pred[j]];
            }
        }
        for(int mask=0;mask<(1<<g);mask++){
            int v=0;
            for(int j=0;j<d;j++)if(!(mask&~q.p[j]))v|=1<<j;
            allow[mask]=v;
            assert((down[((1<<d)-1)^v]&v)==0);
        }
    }
    template<int depth>
    inline U visit(const Schedule::Level* a,Dom low,Dom high)const{
        U factor=1;
        for(int p=a->free;p;p&=p-1){
            int e=bit(p);
            if(low[e]&~high[e])return 0;
            factor*=number[high[e]^low[e]];
        }
        int j=a->pivot;
        if(j<0)return factor;
        if constexpr(depth==3){abort();}
        else{
            if(low[j]&~high[j])return 0;
            U cnt=0;
            int on=high[j]^low[j],y=on;
            for(;;){
                int x=y|low[j];
                Dom L=low,H=high;
                for(int p=a->below;p;p&=p-1)L[bit(p)]|=x;
                for(int p=a->above;p;p&=p-1)H[bit(p)]&=x;
                cnt+=visit<depth+1>(a+1,L,H);
                if(!y)break;
                y=on&~down[on&~(y-1)];
            }
            return factor*cnt;
        }
    }
    inline U apply(const Record& r)const{
        Dom low={},hi={};
        for(int i=0;i<l;i++)hi[i]=allow[r.b[i]];
        return visit<0>(sch[r.code].steps,low,hi);
    }
};
vector<vector<Record>> dataByType;
void take(const B* z,W k,B w){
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
        int I=((1<<s)-1)^X;
        int y[6]={};
        Record rec={k,w,0,{}};
        idx=0;
        for(int v=I;v;v&=v-1,idx++){
            int h=z[bit(v)];
            rec.b[idx]=_pext_u32(h,X);
            y[idx]=_pext_u32(h,I);
            rec.code|=y[idx]<<pos(idx);
        }
        if(sch[rec.code].steps[0].free==0 && sch[rec.code].steps[0].pivot==0 && sch[rec.code].steps[0].above==0 && sch[rec.code].steps[0].below==0)
            sch[rec.code].build(y);
        dataByType[code].push_back(rec);
    }
}

struct Label{
    A perm{},z{};
    int code=-1;
};
Label leastLabel(int n,const A& a){
    Label x,y;
    auto rec=[&](auto&& rec,int j,int seen,int code)->void{
        if(j==n){
            if(x.code<0||code<x.code)x=y,x.code=code;
            return;
        }
        for(int i=0;i<n;i++){
            if((seen>>i&1)||(a[i]&~seen))continue;
            int bits=0;
            for(int k=0;k<j;k++)bits|=((a[i]>>y.perm[k])&1)<<k;
            y.perm[j]=i;y.z[j]=bits;
            rec(rec,j+1,seen|(1<<i),code|(bits<<pos(j)));
        }
    };
    rec(rec,0,0,0);assert(x.code>=0);
    return x;
}
struct Entry{
    W sum;
    int order;
    B key;
};
struct Block{int root,order;long long weight;};
using Queries=vector<Query>;
using Records=vector<Record>;
void solvePairs(vector<vector<Acc>>& bins){
    assert(d<=7&&d>=4&&l<=6);
    int n=templ.size();
    cerr<<"indexing D and I, count per side "<<d<<" "<<l<<" dense labels "<<n<<endl;
    vector<Label> dl(1<<pos(d)),il(1<<pos(l));
    map<int,vector<Queries>> row;
    map<int,vector<Records>> col;
    for(int h=0;h<n;h++){
        for(Query& q:templ[h]){
            int c=0;
            for(int j=0;j<d;j++)c|=q.before[j]<<pos(j);
            if(dl[c].code<0)dl[c]=leastLabel(d,q.before);
            auto& x=dl[c];A p=q.p;
            for(int j=0;j<d;j++)q.p[j]=p[x.perm[j]];
            q.before=x.z;
            auto& y=row[x.code];if(y.empty())y.resize(n);y[h].push_back(q);
        }
        Queries().swap(templ[h]);
        vector<Entry> all;
        for(const auto& a:dataByType[h]){
            int c=a.code;
            if(il[c].code<0){
                A z={};
                for(int j=0;j<l;j++)z[j]=(c>>pos(j))&((1<<j)-1);
                il[c]=leastLabel(l,z);
                int v[6]={};
                copy(il[c].z.begin(),il[c].z.begin()+l,v);
                sch[il[c].code].build(v);
            }
            auto& x=il[c];B v=0;
            for(int j=0;j<l;j++)v|=B(a.b[x.perm[j]])<<(g*j);
            all.push_back({a.k*a.w,x.code,v});
        }
        Records().swap(dataByType[h]);
        sort(all.begin(),all.end(),[](const Entry& a,const Entry& b){return a.order!=b.order?a.order<b.order:a.key<b.key;});
        for(int i=0;i<(int)all.size();){
            auto t=all[i++];
            while(i<(int)all.size()&&all[i].key==t.key&&all[i].order==t.order)t.sum+=all[i++].sum;
            Record a={t.sum,1,t.order,{}};
            for(int j=0;j<l;j++)a.b[j]=(t.key>>(g*j))&((1<<g)-1);
            auto& R=col[t.order];if(R.empty())R.resize(n);R[h].push_back(a);
        }
    }
    vector<Block> work;
    long long total=0;
    for(auto& x:row)for(auto& y:col){
        long long weight=0;
        for(int h=0;h<n;h++)weight+=x.second[h].size()*y.second[h].size();
        if(weight)work.push_back({x.first,y.first,weight});
        total+=weight;
    }
    sort(work.begin(),work.end(),[](auto a,auto b){return a.weight>b.weight;});
    cerr<<"cached pairs "<<work.size()<<" terms "<<total<<endl;
    long long calls=0;double t0=omp_get_wtime();
    #pragma omp parallel reduction(+:calls)
    {
        struct Cell{U key,val;};
        vector<Cell> cache(1<<16);
        vector<int> stamp(1<<16,-1);
        auto& dest=bins[omp_get_thread_num()];
        #pragma omp for schedule(dynamic,1)
        for(int i=0;i<(int)work.size();i++){
            int ord=work[i].order;
            auto& X=row.at(work[i].root);auto& Y=col.at(ord);

            for(int h=0;h<n;h++){
                if(Y[h].empty())continue;
                for(auto& q:X[h]){
                    Maps z;z.init(q);
                    auto& acc=dest[q.target];
                    for(auto& r:Y[h]){
                        U key=U(z.allow[r.b[0]])|(U(z.allow[r.b[1]])<<d)|(U(z.allow[r.b[2]])<<(d*2))|(U(z.allow[r.b[3]])<<(d*3));
                        if(l>=5)key|=U(z.allow[r.b[4]])<<(d*4);
                        if(l>=6)key|=U(z.allow[r.b[5]])<<(d*5);
                        B ix=(key*11400714819323198485ULL)>>48;
                        Cell& e=cache[ix];
                        if(stamp[ix]!=i||e.key!=key){stamp[ix]=i;
                            U v=z.apply(r);assert(v>0&&v<=(1ULL<<(d*l)));
                            e=Cell{key,v};++calls;
                        }
                        acc.add(r.k,1,e.val*q.ways);
                    }
                }
            }
        }
    }
    cerr<<"cached misses "<<calls<<" solver time "<<omp_get_wtime()-t0<<endl;
}
int main(int argc,char** argv){
    assert(argc==6);
    m=atoi(argv[1]);N=atoi(argv[2]);d=atoi(argv[3]);l=atoi(argv[4]);
    g=m-d-1;s=g+l;t=N-m-l;
    assert(l>=4 && d>=3&&d<=9&&g>=0&&g<=6&&l>=0&&l<=6&&s<=11&&t>=0);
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

    assert(l<=6&&s<=10);
    Acc mass,weight;
    dataByType.resize(templ.size());
    if(!s){W v=number(argv[5]);take(nullptr,v,1);mass.add(v,1,1);weight.add(1,1,1);}
    else{
        Data db(s,t);
        for(int first=0;first<UN[s];first+=32768){
            int n=min(32768,UN[s]-first);db.load(first,n);
            for(int j=0;j<n;j++){
                auto a=db.a.data()+j*(s+3);assert(a[0]==first+j);
                B w=a[2];W k=db.value(j);
                mass.add(k,w,1);weight.add(1,w,1);
                take(a+3,k,w);
            }
        }
    }
    vector<vector<Acc>> bins(omp_get_max_threads(),vector<Acc>(targets.size()));
    solvePairs(bins);
    vector<mpz_class> T(targets.size());
    for(auto& piece:bins)for(int j=0;j<(int)T.size();j++)T[j]+=piece[j].val();
    cout<<m<<" "<<N<<" "<<d<<" "<<l<<" "<<s<<" "<<t<<" 1 "<<weight.val()<<" "<<mass.val()<<"\n";
    for(int j=0;j<(int)T.size();j++)cout<<targets[j]<<" "<<T[j]<<"\n";
    return 0;
}
