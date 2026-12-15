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
int main(int argc,char**argv){
    cout<<setprecision(12);
    for(auto&l:locks)omp_init_lock(&l);
    init();
    for(int h=1;h<argc;h++){
        int i=atoi(argv[h]);assert(0<=i&&i<=2);
        fillweights(19,i);exportE(19,i);
    }
}
