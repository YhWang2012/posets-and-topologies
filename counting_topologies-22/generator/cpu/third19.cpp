// Reuse the exact input table reader and triangular rank structure.
#define main rank9_unused_main
#include "cut9.cpp"
#undef main
#include <iomanip>
#include <cstring>
constexpr int S9=183231;
constexpr int S10=2567284;
constexpr int NAT9=116473461;
struct Rep {int id,dual,w;uint32_t z[9];};
struct RepTen{uint32_t id,dual,w,z[10];};
vector<Rep> nine;
vector<RepTen> ten;
vector<U> map9;
vector<W> weights;
vector<vector<U>> autom;
inline int rankOf(U code){
    using namespace rank9;
    int a=base[code&2097151];assert(a>=0);
    int b=map7[a].child((code>>21)&127);
    return map8[b].child(code>>28);
}
inline int mapped(U word,int z){
    int v=0;
    while(z){v|=1<<((word>>(4*bit(z)))&15);z&=z-1;}
    return v;
}
void init(){
    rank9::load();nine.resize(S9);ten.resize(S10);autom.resize(S9);
    ifstream f("atlas9.tsv"),h("atlas10.bin",ios::binary);
    for(auto& q:nine){
        f>>q.id>>q.dual>>q.w;
        for(auto& a:q.z)f>>a;
    }
    assert(f);
    h.read((char*)ten.data(),sizeof(RepTen)*S10);assert(h);
    map9.resize(NAT9);
    #pragma omp parallel for schedule(dynamic,64)
    for(int i=0;i<S9;i++){
        const auto& z=nine[i].z;
        A image={};
        auto gen=[&](auto&& gen,int h,int used,U code,U word)->void{
            if(h==9){
                int idx=rankOf(code);
                assert(rank9::table[idx]==i);
                if(!map9[idx])map9[idx]=word;
                if(code==[&](){U x=0;for(int a=0;a<9;a++)x|=U(z[a])<<pos(a);return x;}())autom[i].push_back(word);
                return;
            }
            for(int b=511^used;b;b&=b-1){
                int a=bit(b);
                if(z[a]&~used)continue;
                int x=0;for(int v=z[a];v;v&=v-1)x|=image[bit(v)];
                image[a]=1<<h;gen(gen,h+1,used|(1<<a),code|(U(x)<<pos(h)),word|(U(a)<<(h*4)));
            }
        };
        gen(gen,0,0,0,0);
        assert(nine[i].w*autom[i].size()==362880);
    }
    assert(count(map9.begin(),map9.end(),0ULL)==0);
    cout<<"PASS canonical maps and automorphisms "<<S9<<" "<<NAT9<<" wall "<<omp_get_wtime()<<endl;
}
inline int position(const B* z,int X,int A){
    U code=0;int i=0;
    for(int x=X;x;x&=x-1,i++)code|=U(_pext_u32(z[bit(x)],X))<<pos(i);
    int idx=rankOf(code);
    return 512*rank9::table[idx]+mapped(map9[idx],_pext_u32(A,X));
}
constexpr int STR=65536;
omp_lock_t locks[STR];
void take(const B* z,int size,W k,int i){
    int full=(1<<size)-1,top=full;
    for(int a=0;a<size;a++)top&=~z[a];
    auto add=[&](int x,int y){
        int j=position(z,x,y);
        omp_lock_t* lock=locks+(j&(STR-1));
        omp_set_lock(lock);
        assert(!__builtin_add_overflow(weights[j],k,&weights[j]));
        omp_unset_lock(lock);
    };
    if(!i){add(full,0);return;}
    for(int a=top;a;a&=a-1){
        int j=bit(a);
        if(i==1){add(full^(1<<j),z[j]);continue;}
        int h=full^(1<<j);
        for(int v=h;v;v&=v-1)h&=~z[bit(v)];
        for(int b=h;b;b&=b-1){
            int l=bit(b);
            if((top>>l&1) && l<j)continue;
            add(full^(1<<j)^(1<<l),z[j]|z[l]);
        }
    }
}
struct NewInput{
    int s;
    ifstream db,kv;
    vector<B> a;
    vector<W> h;
    NewInput(int size,int t):s(size){
        assert(s+t==18);
        db.open(s==9?"atlas9.tsv":"atlas"+to_string(s)+".bin",ios::binary);
        kv.open(s==11?"K117-fast.bin":"cut19/complete"+to_string(s)+"_"+to_string(t)+".out",ios::binary);
        assert(db&&kv);
    }
    void load(int first,int n){
        a.resize((s+3)*n);h.resize(n);
        if(s>=10)assert(db.read((char*)a.data(),a.size()*4));else for(auto& x:a)assert(db>>x);
        for(int j=0;j<n;j++){
            if(s==11){
                B v[4];assert(kv.read((char*)v,16));
                h[j]=v[1]+(W(v[2])<<32)+(W(v[3])<<64);
            }else{
                int m,t,i,w;string z;
                assert(kv>>m>>t>>i>>w>>z);
                assert(m==s&&t==18-s&&first+j==i&&a[j*(s+3)+2]==w);
                h[j]=number(z);
            }
            assert(h[j]);
        }
    }
    W value(int i)const{return h[i];}
};
void fillweights(int n,int i){
    int size=9+i,t=n-10-i;
    weights.assign(size_t(512)*S9,0);
    NewInput db(size,t);int total=size==11?46749427:UN[size];
    for(int start=0;start<total;start+=65536){
        int a=min(total-start,65536);db.load(start,a);
        #pragma omp parallel for schedule(dynamic,64)
        for(int j=0;j<a;j++){
            const B* r=db.a.data()+j*(size+3);
            U w=r[2];
            W v;
            assert(r[0]==start+j&&!__builtin_mul_overflow(W(w),db.value(j),&v));
            take(r+3,size,v,i);
        }
        if(start+a==total||(start+a)%8388608==0)
            cout<<"extra "<<n<<" "<<i<<" rows "<<start+a<<" wall "<<omp_get_wtime()<<endl;
    }
    int scale=1;
    int q=(i==0?1:i==1?10:55);
    #pragma omp parallel for schedule(dynamic,32)
    for(int j=0;j<S9;j++){
        W* k=weights.data()+512*j;
        const B* z=nine[j].z;
        for(int b=1;b<512;b*=2)for(int a=0;a<512;a+=b*2)for(int x=a;x<a+b;x++){
            assert(!__builtin_add_overflow(k[x+b],k[x],k+x+b));
        }
        int L[512]={},N=1,seen[512]={};
        for(int b=0;b<9;b++){
            int n=N;
            for(int a=0;a<n;a++)if(!(z[b]&~L[a]))L[N++]=L[a]|(1<<b);
        }
        int orb[512];
        for(int h=0;h<N;h++){
            int a=L[h];if(seen[a])continue;
            int count=0;W sum=0;
            for(U perm:autom[j]){
                int b=mapped(perm,a);
                if(!seen[b]){
                    seen[b]=1;orb[count++]=b;
                    assert(!__builtin_add_overflow(sum,k[b],&sum));
                }
            }
            W den=U(nine[j].w)*q*scale*count;
            assert(sum&&den&&sum%den==0);
            W v=sum/den;
            for(int h=0;h<count;h++)k[orb[h]]=v;
        }
    }
}
mpz_class mp(W a){mpz_class x;mpz_import(x.get_mpz_t(),1,1,sizeof(a),0,0,&a);return x;}
void exportE(int n,int i){
    vector<W> out(S10);vector<int> ds(S10);
    vector<array<W,10>> sums(omp_get_max_threads());
    #pragma omp parallel for schedule(dynamic,128)
    for(int r=0;r<S10;r++){
        const auto& a=ten[r];int maxU=-1;W val=0;
        auto& v=sums[omp_get_thread_num()];
        for(int j=0;j<10;j++)if(!a.z[j]){
            int Y=0;for(int k=0;k<10;k++)if(a.z[k]>>j&1)Y|=1<<k;
            int u=pop(Y),X=1023^(1<<j);
            W e=weights[position(a.z,X,X^Y)];
            assert(e);
            if(maxU<u){val=0;maxU=u;}
            if(u==maxU)val+=e;
            W d;assert(!__builtin_mul_overflow(W(a.w),e,&d));
            assert(!__builtin_add_overflow(d,v[u],&v[u]));
        }
        out[r]=val;ds[r]=maxU;
    }
    string name="cut19/first10_"+to_string(n)+"_"+to_string(i);
    ofstream f(name+".in");
    for(int j=0;j<10;j++){
        mpz_class v=0;for(auto&x:sums)v+=mp(x[j]);
        f<<j<<" "<<v<<"\n";
    }
    f.close();assert(f.good());
    ofstream o(name+".bin",ios::binary);
    o.write((char*)out.data(),sizeof(W)*S10);o.close();assert(o.good());
    if(n==18&&!i){
        ofstream a("cut19/degree10.txt");int counts[10]={};
        for(int j=0;j<S10;j++){
            int h=ten[j].dual;
            if(h<j)continue;
            int x=ds[j]>=ds[h]?j:h;
            counts[ds[x]]++;
            a<<ds[x]<<" "<<ten[x].dual;
            for(auto z:ten[ten[x].dual].z)a<<" "<<z;
            a<<"\n";
        }
        for(int i=0;i<10;i++)cout<<"degree "<<i<<" reps "<<counts[i]<<endl;
    }
    cout<<"PASS maximal degree indexed "<<n<<" "<<i<<" wall "<<omp_get_wtime()<<endl;
}

#include <unistd.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <filesystem>
#include <set>
namespace fs=std::filesystem;
// Integer weights for the case i=3. K_A(6) <= 130023*4096^6.
// Each occurrence has weight under 2^64. There are less than 2^31
// records and each contributes to at most 220 bins. The global total
// is below 2^(64+90+31+8), so we allocate 256 bits.
struct Large{
    U z[4]={};
    inline void plus(const Large& x){
        U c=0;
        for(int i=0;i<4;i++){W s=W(z[i])+x.z[i]+c;z[i]=U(s);c=s>>64;}
        assert(c==0);
    }
    inline static Large prod(W k,U w){
        Large q;
        W p=W(U(k))*w;q.z[0]=p;
        p=(k>>64)*w+(p>>64);q.z[1]=p;q.z[2]=p>>64;return q;
    }
    mpz_class val()const{mpz_class r;mpz_import(r.get_mpz_t(),4,-1,sizeof(U),0,0,z);return r;}
};
struct Obs{B parent,mask;U w;W k;};
static_assert(sizeof(Obs)==32);
vector<Large> bins3;
vector<int> idx3;
const string home="cut19/sixcache/",raw="cut19/core6raw/";
const string store3=home+"summed.v1";
struct Round{int a,b;U count,choices;Large mass,weighted,wsum;};
vector<Round> done3;
using Job=pair<int,int>;
set<Job> finished;
vector<Job> list3(){
    vector<int> a={0,16,128,1024,4096,16384};
    for(int i=65536;i<48659250;i+=65536)a.push_back(i);
    a.push_back(48659250);
    vector<Job> v;
    for(int i=1;i<int(a.size());i++)v.emplace_back(a[i-1],a[i]);
    return v;
}
string tag(Job x){return to_string(x.first)+"-"+to_string(x.second);}
void init3(){
    for(auto&l:locks)omp_init_lock(&l);
    init();
    idx3.assign(512*S9,-1);
    int next=0;
    for(int j=0;j<S9;j++){
        int L[512]={};int n=1;
        for(int i=0;i<9;i++){
            int old=n;
            for(int a=0;a<old;a++)if(!(nine[j].z[i]&~L[a]))L[n++]=L[a]|(1<<i);
        }
        for(int a=0;a<n;a++){auto p=512*j+L[a];assert(idx3[p]<0);idx3[p]=next++;}
    }
    bins3.resize(next);
    cout<<"PASS 9 ideals "<<next<<endl;
}
// Remove three maxima, each time choosing the least numbered of
// the maximal elements belonging to the chosen three-element upset.
template<bool debug>inline int take3(const B* z,const Large& val){
    int full=4095,top=full;
    for(int i=0;i<12;i++)top&=~z[i];
    B present[4096];
    if constexpr(debug)memset(present,0,sizeof present);
    int count=0;
    for(int a=top;a;a&=a-1){
        int j=bit(a),x=full^(1<<j),ban=top^a;
        int second=x&~ban;
        for(int v=x;v;v&=v-1)second&=~z[bit(v)];
        for(int b=second;b;b&=b-1){
            int h=bit(b),y=x^(1<<h);
            int third=y&~(ban|(second^b));
            for(int v=y;v;v&=v-1)third&=~z[bit(v)];
            for(int c=third;c;c&=c-1){
                int l=bit(c),X=y^(1<<l);
                int A=(z[j]|z[h]|z[l])&X;
                if constexpr(debug){assert(!present[X]);present[X]=A+1;}
                int p=idx3[position(z,X,A)];
                assert(p>=0);
                auto lock=locks+(p&(STR-1));omp_set_lock(lock);
                bins3[p].plus(val);
                omp_unset_lock(lock);count++;
            }
        }
    }
    if constexpr(debug){
        int n=0;
        for(int X=0;X<4096;X++)if(pop(X)==9){
            bool ok=true;int A=0;
            for(int i=0;i<12;i++)if(X>>i&1){if(z[i]&~X)ok=false;}else A|=z[i];
            assert(present[X]==(ok?1+(A&X):0u));n+=ok;
        }
        assert(n==count);
    }
    assert(count>0&&count<=220);
    return count;
}

void validate(const Round& h){
    auto file=raw+tag({h.a,h.b})+".txt";
    ifstream a(file);int m,s;U n;mpz_class w,z;assert(a>>m>>s>>n>>w>>z);
    assert(m==12&&s==27720*27720&&h.count==n&&h.mass.val()==w&&h.weighted.val()==z);
    assert(h.choices>=h.count&&h.choices<=220*h.count);
}
void consume(Job job){
    assert(!finished.count(job));
    int a=job.first,b=job.second;
    string f=home+tag(job)+".bin";
    ifstream s(f,ios::binary),in("expanded11.bin",ios::binary);
    size_t bytes=fs::file_size(f);
    assert(bytes>0&&bytes%32==0);
    vector<Obs>obs(bytes/32);assert(s.read((char*)obs.data(),bytes)&&s.peek()==EOF);
    in.seekg(a*56ull);
    vector<B> db((b-a)*14);assert(in.read((char*)db.data(),db.size()*4));
    double t=omp_get_wtime();
    vector<Round> piece(omp_get_max_threads());
    #pragma omp parallel for schedule(dynamic,256)
    for(int i=0;i<(int)obs.size();i++){
        const Obs& o=obs[i];
        assert(o.parent>=B(a)&&o.parent<B(b)&&o.mask<2048&&o.k&&o.k<(W(1)<<90)&&o.w);
        const B* x=db.data()+(o.parent-a)*14;assert(x[0]==o.parent);
        B z[12];copy(x+3,x+14,z);z[11]=o.mask;
        for(int j=o.mask;j;j&=j-1)assert(!(z[bit(j)]&~o.mask));
        auto& h=piece[omp_get_thread_num()];h.count++;
        Large wk=Large::prod(o.k,o.w);h.mass.plus(Large::prod(1,o.w));h.weighted.plus(wk);
        int v=i<530?take3<true>(z,wk):take3<false>(z,wk);
        h.choices+=v;h.wsum.plus(Large::prod(o.k*v,o.w));
    }
    Round h={a,b};
    for(const auto& v:piece){
        h.count+=v.count;h.choices+=v.choices;
        h.mass.plus(v.mass);h.weighted.plus(v.weighted);h.wsum.plus(v.wsum);
    }
    validate(h);
    done3.push_back(h);
    finished.insert(job);
    cout<<"PASS shard "<<tag(job)<<" records "<<h.count<<" ideals "<<h.choices<<" seconds "<<omp_get_wtime()-t<<endl;
}
void checkState(){
    Large s;mpz_class v=0;
    for(auto& a:bins3)s.plus(a);
    set<Job> used;
    for(auto& h:done3){
        validate(h);v+=h.wsum.val();
        assert(used.insert({h.a,h.b}).second);
    }
    assert(v==s.val()&&finished==used);
}
void save(){
    checkState();
    string tmp=store3+".new";
    {
        ofstream f(tmp,ios::binary);assert(f);
        U n=done3.size(),m=bins3.size();
        f.write((char*)&n,8);f.write((char*)&m,8);
        f.write((char*)done3.data(),sizeof(Round)*n);
        f.write((char*)bins3.data(),sizeof(Large)*m);
        f.close();assert(f.good());
    }
    int fd=open(tmp.c_str(),O_RDWR);assert(fd>=0&&fsync(fd)==0&&close(fd)==0);
    ifstream f(tmp,ios::binary);U n,m;
    f.read((char*)&n,8);f.read((char*)&m,8);
    assert(n==done3.size()&&m==bins3.size());
    vector<Round> rt(n);
    assert(f.read((char*)rt.data(),sizeof(Round)*n)&&!memcmp(rt.data(),done3.data(),n*sizeof(Round)));
    vector<Large> tst(65536);
    for(U i=0;i<m;i+=65536){
        U bytes=min(65536ull,m-i)*sizeof(Large);
        assert(f.read((char*)tst.data(),bytes)&&!memcmp(tst.data(),bins3.data()+i,bytes));
    }
    assert(f.peek()==EOF);
    f.close();

    if(fs::exists(store3)){
        // Keep the previous durable checkpoint. The latest input shards
        // are retained until the next checkpoint is itself durable.
        auto lg=store3+".previous";
        auto la=lg+".next";
        fs::copy_file(store3,la,fs::copy_options::overwrite_existing);
        int fdb=open(la.c_str(),O_RDONLY);assert(fdb>=0&&!fsync(fdb)&&!close(fdb));
        assert(!rename(la.c_str(),lg.c_str()));
    }
    assert(rename(tmp.c_str(),store3.c_str())==0);
    fd=open(home.c_str(),O_DIRECTORY|O_RDONLY);assert(fd>=0&&fsync(fd)==0&&close(fd)==0);
    cout<<"PASS persisted and byte-checked "<<done3.size()<<endl;
}
void load3(){
    ifstream f(store3,ios::binary);
    if(!f){assert(!fs::exists(store3));return;}
    U n,m;f.read((char*)&n,8);f.read((char*)&m,8);
    assert(m==bins3.size()&&n<=list3().size());
    done3.resize(n);
    assert(f.read((char*)done3.data(),sizeof(Round)*n)&&f.read((char*)bins3.data(),sizeof(Large)*m)&&f.peek()==EOF);
    for(auto& h:done3)finished.insert({h.a,h.b});
    checkState();
    cout<<"PASS restart "<<done3.size()<<endl;
}
void derive(){
    auto expected=list3();
    assert(done3.size()==expected.size());
    for(auto p:expected)assert(finished.count(p));
    U count=0;mpz_class w=0,x=0;
    for(auto h:done3){count+=h.count;w+=h.mass.val();x+=h.weighted.val();}
    ifstream f("core6-src12.txt");U ns,m,s;mpz_class ww,xx;assert(f>>m>>s>>ns>>ww>>xx);
    assert(m==12&&s==27720*27720&&count==1226063686&&count==ns&&w==ww&&x==xx);
    cout<<"PASS aggregate counts and masses "<<count<<" "<<w<<" "<<x<<endl;

    weights.resize(512*S9);
    #pragma omp parallel for schedule(dynamic,32)
    for(int j=0;j<S9;j++){
        Large k[512];
        for(int b=0;b<512;b++){int p=idx3[512*j+b];if(p>=0)k[b]=bins3[p];}
        for(int b=1;b<512;b*=2)for(int a=0;a<512;a+=b*2)for(int x=a;x<a+b;x++)k[x+b].plus(k[x]);
        int seen[512]={},orbit[512];W* out=weights.data()+512*j;
        for(int a=0;a<512;a++)if(idx3[512*j+a]>=0&&!seen[a]){
            int n=0;Large sum;
            for(U perm:autom[j]){
                int b=mapped(perm,a);
                if(!seen[b]){
                    seen[b]=1;
                    assert(idx3[512*j+b]>=0);
                    orbit[n++]=b;sum.plus(k[b]);
                }
            }
            mpz_class den=mp(W(nine[j].w)*220*s*n);
            assert(den>0&&sum.val()>0&&sum.val()%den==0);
            mpz_class t=sum.val()/den;
            assert(mpz_sizeinbase(t.get_mpz_t(),2)<128);
            W v=0;mpz_export(&v,nullptr,1,sizeof(v),0,0,t.get_mpz_t());
            for(int b=0;b<n;b++)out[orbit[b]]=v;
        }
    }
    exportE(19,3);
}
int main(int argc,char**argv){
    cout<<setprecision(12);assert(argc==2);
    string mode=argv[1];assert(mode=="test"||mode=="once"||mode=="watch"||mode=="finish");
    init3();
    if(mode=="test"){consume({0,16});checkState();return 0;}
    load3();
    if(mode=="finish"){derive();return 0;}
    bool watch=mode=="watch";
    vector<Job> all=list3();
    int changes=0;
    do{
        for(auto p:all)if(!finished.count(p)&&fs::exists(home+tag(p)+".bin")&&fs::exists(raw+tag(p)+".txt")){
            consume(p);changes++;
        }
        if(changes>=5||(!watch&&changes)||(changes&&finished.size()==all.size())){
            auto homepath=fs::canonical(home);
            assert(homepath==fs::current_path()/"cut19"/"sixcache");
            const int kept=done3.size()-changes;
            save();changes=0;
            if(watch)for(int h=0;h<kept;h++){
                // Only release disposable binary buffers written by our own
                // extension worker. Keep the per-shard text totals permanently.
                const auto& rec=done3[h];Job p={rec.a,rec.b};
                assert(find(all.begin(),all.end(),p)!=all.end());
                if(p.first==0)continue;
                auto path=homepath/(tag(p)+".bin");
                if(!fs::exists(path))continue;
                assert(fs::canonical(path)==path&&fs::is_regular_file(path)&&fs::file_size(path)==32*rec.count);
                validate(rec);
                assert(fs::remove(path));
            }
        }
        if(!watch||finished.size()==all.size())break;
        sleep(45);
    }while(true);
    if(watch){
        while(!fs::exists("core6-src12.txt"))sleep(15);
        derive();
    }
}
