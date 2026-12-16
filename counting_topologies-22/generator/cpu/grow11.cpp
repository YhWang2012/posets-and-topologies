#include <bits/stdc++.h>
#include <immintrin.h>
using namespace std;
using u64=uint64_t;
using U=__uint128_t;
using Record=array<unsigned,14>;
constexpr int fac[]={1,1,2,6,24,120,720,5040,40320,362880,3628800,39916800};
int main(){
    ifstream input("atlas10.bin",ios::binary);
    ofstream dest("expanded11.bin.new",ios::binary);
    assert(input&&dest);
    array<unsigned,13> r;
    u64 power[11]={1};for(int i=1;i<11;i++)power[i]=power[i-1]*12;
    unsigned id=0,n=0; U mass=0;
    while(input.read((char*)r.data(),sizeof(r))){
        assert(r[0]==id++);
        unsigned up[10]={},*p=r.data()+3;
        for(int i=0;i<10;i++)for(int j=0;j<i;j++)if(p[i]>>j&1)up[j]|=1<<i;
        unsigned closure[1024]{};u64 value[1024];value[0]=0;
        for(unsigned i=1;i<1024;i++){
            unsigned j=__builtin_ctz(i),v=i&(i-1);
            closure[i]=closure[v]|p[j];value[i]=value[v]+power[__builtin_popcount(p[j])];
        }
        int maxd=-1,ties=0;unsigned twins[10],seen=0,nt=0;u64 best=0;
        for(int j=0;j<10;j++){
            int d=__builtin_popcount(p[j]);u64 w=value[p[j]];
            if(d>maxd||(d==maxd&&w>best))maxd=d,best=w,ties=0;
            if(d==maxd&&w==best)++ties;
            if(seen>>j&1)continue;
            unsigned b=1u<<j;
            for(int k=j+1;k<10;k++)if(p[j]==p[k]&&up[j]==up[k])b|=1u<<k;
            seen|=b;
            if(__builtin_popcount(b)>1)twins[nt++]=b;
        }
        Record out{};copy(p,p+10,out.begin()+3);
        for(unsigned a=0;a<1024;a++){
            if(closure[a]&~a)continue;
            int deg=__builtin_popcount(a);
            if(deg<maxd||(deg==maxd&&value[a]<best))continue;
            int mult=1;
            for(int j=0;j<nt;j++){
                unsigned h=_pext_u32(a,twins[j]);
                if(h&(h+1)){mult=0;break;}
                int u=__builtin_popcount(twins[j]),v=__builtin_popcount(h);
                mult*=fac[u]/fac[v]/fac[u-v];
            }
            if(!mult)continue;
            int d=(deg==maxd&&value[a]==best)?ties+1:1;
            assert(27720%d==0);
            u64 w=u64(r[2])*11*mult*(27720/d);
            out[0]=n++;out[1]=w>>32;out[2]=unsigned(w);out[13]=a;
            dest.write((const char*)out.data(),sizeof(out));mass+=w;
        }
        if(id%500000==0)cerr<<id<<" parents, "<<n<<" children"<<endl;
    }
    dest.close();
    assert(dest&&id==2567284&&n==48659250&&mass==U(1396281677105899ULL)*27720);
    assert(!rename("expanded11.bin.new","expanded11.bin"));
    cout<<"PASS "<<n<<" weighted records, labeled count 1396281677105899, denominator 27720"<<endl;
}
