#include <cassert>
#include <array>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <vector>
#include <utility>
#include <numeric>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <fcntl.h>
using namespace std;
using UL=unsigned long long;
namespace rank9 {
struct Index{
    UL bits[4];
    int off[4];
    inline int child(int mask) const{
        int q=mask>>6;UL p=1ULL<<(mask&63);
        assert(bits[q]&p);
        return off[q]+__builtin_popcountll(bits[q]&(p-1));
    }
};
static const Index *map7,*map8;
static const uint32_t *table;
static const int* base;
inline int lookup(UL c){
    int a=base[c&2097151];
    assert(a>=0);
    int b=map7[a].child((c>>21)&127);
    return table[map8[b].child(c>>28)];
}
void load(){
    int fd=open("cut19/natural9.db",O_RDONLY);
    assert(fd>=0);struct stat statbuf;assert(fstat(fd,&statbuf)==0);
    auto p=(const int*)mmap(nullptr,statbuf.st_size,PROT_READ,MAP_SHARED,fd,0);
    assert(p!=MAP_FAILED);close(fd);
    assert(p[0]==7&&p[1]==96428&&p[2]==2800472&&p[3]>0);
    base=p+4;map7=(const Index*)(base+2097152);map8=map7+p[1];
    table=(const uint32_t*)(map8+p[2]);
    assert((const char*)(table+p[3])-(const char*)p==statbuf.st_size);
}
}
#ifdef WRITE_NATURAL9
using namespace rank9;
using Arr=array<int,9>;
vector<int> base7(1<<21,-1);
vector<Index> J7,J8;
vector<uint32_t> T;
void all(int n,UL c,Arr& z){
    int list[256]={},cnt=1;
    for(int j=0;j<n;j++){
        int h=cnt;
        for(int i=0;i<h;i++)if(!(z[j]&~list[i]))list[cnt++]=list[i]|(1<<j);
    }
    if(n>=7){
        Index id={};
        int start=n==7?J8.size():T.size();
        for(int i=0;i<cnt;i++)id.bits[list[i]>>6]|=1ULL<<(list[i]&63);
        for(int i=0;i<4;i++){
            id.off[i]=start;start+=__builtin_popcountll(id.bits[i]);
        }
        if(n==8){
            J8.push_back(id);T.resize(start,0xffffffff);return;
        }
        base7[c]=J7.size();J7.push_back(id);
    }
    for(int i=0;i<cnt;i++){
        z[n]=list[i];all(n+1,c|(UL(list[i])<<(n*(n-1)/2)),z);
    }
}
int main(){
    Arr z={};J7.reserve(100000);J8.reserve(2900000);T.reserve(120000000);
    all(0,0,z);
    cout<<"natural "<<J7.size()<<" "<<J8.size()<<" "<<T.size()<<endl;
    assert(J7.size()==96428&&J8.size()==2800472);
    ifstream f("atlas9.tsv");
    UL pows[9];for(int i=0;i<9;i++)pows[i]=1ULL<<(i*(i-1)/2);
    for(int i=0;i<183231;i++){
        int j,d,w;f>>j>>d>>w;
        assert(f&&i==j);
        for(int&x:z)f>>x;
        Arr image={};
        auto fill=[&](auto&& fill,int h,int used,UL code)->void{
            if(h==9){
                int k=base7[code&2097151];
                int r=J7[k].child((code>>21)&127);
                int q=J8[r].child(code>>28);
                assert(T[q]==0xffffffff||T[q]==i);T[q]=i;return;
            }
            for(int b=511^used;b;b&=b-1){
                int a=__builtin_ctz(b);
                if(z[a]&~used)continue;
                int x=0;for(int v=z[a];v;v&=v-1)x|=image[__builtin_ctz(v)];
                image[a]=1<<h;fill(fill,h+1,used|(1<<a),code+pows[h]*x);
            }
        };
        fill(fill,0,0,0);
        if(i%32768==0)cout<<"assigned "<<i<<endl;
    }
    assert(*max_element(T.begin(),T.end())==183230&&count(T.begin(),T.end(),0xffffffff)==0);
    int hdr[]={7,(int)J7.size(),(int)J8.size(),(int)T.size()};
    ofstream out("cut19/natural9.new",ios::binary);
    out.write((char*)hdr,sizeof hdr);
    out.write((char*)base7.data(),base7.size()*4);
    out.write((char*)J7.data(),J7.size()*sizeof(Index));
    out.write((char*)J8.data(),J8.size()*sizeof(Index));
    out.write((char*)T.data(),T.size()*4);
    out.close();assert(out.good());assert(rename("cut19/natural9.new","cut19/natural9.db")==0);
    cout<<"PASS natural9 "<<T.size()<<endl;
}
#endif
