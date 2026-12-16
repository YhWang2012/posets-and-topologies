#include <array>
#include <vector>
#include <cstdint>
#include <fstream>
#include <string>
#include <cassert>
#include <algorithm>
#include <iostream>
using namespace std;
struct Record {uint32_t id,dual,w,z[10];};
constexpr int N=2567284;
static_assert(sizeof(Record)==52);
int main(){
    ifstream in("atlas10.bin",ios::binary);
    vector<Record> q(N);
    vector<int> degree(N);
    assert(in.read((char*)q.data(),sizeof(Record)*N)&&in.peek()==EOF);
    for(int i=0;i<N;i++){
        auto& r=q[i];assert(r.id==i&&r.dual<N&&q[r.dual].dual==i&&r.w==q[r.dual].w);
        for(int j=0;j<10;j++){
            int cnt=0;
            for(int k=j+1;k<10;k++)cnt+=int(r.z[k]>>j)&1;
            degree[i]=max(degree[i],cnt);
        }
    }
    ofstream out[10];int counts[10]={};
    for(int d=0;d<10;d++)out[d].open("cut19/max"+to_string(d)+".txt");
    for(int i=0;i<N;i++){
        int dual=q[i].dual;
        if(dual<i)continue;
        int j=degree[i]>=degree[dual]?dual:i,d=degree[q[j].dual];
        auto& f=out[d];f<<j;counts[d]++;
        for(auto x:q[j].z)f<<" "<<x;
        f<<"\n";
    }
    const int ref[]={1,5,95,1891,18023,82397,241139,400181,368894,174978};
    for(int i=0;i<10;i++){
        out[i].close();assert(out[i].good());assert(counts[i]==ref[i]);
    }
    cout<<"PASS max degree classification"<<endl;
}
