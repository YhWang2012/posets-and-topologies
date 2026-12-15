#include "catalog.hpp"
int main(){
    int m=10;
    catalog(m);
    unordered_map<u64,unsigned> mapid;
    vector<array<unsigned,13>> record;
    for(auto& q:cat[m]){
        assert(mapid.emplace(q.canonical().first,mapid.size()).second);
    }
    uint64_t sum=0,coupled=0;
    for(auto& q:cat[m]){
        Core v{};v.n=m;
        array<unsigned,13> row{};
        row[0]=record.size();row[2]=q.weight;sum+=q.weight;
        for(int i=0;i<m;i++){
            int z=q.up[i];row[i+3]=q.pred[i];
            assert(row[i+3]<(1u<<i));
            for(int j=0;j<m;j++)if(z>>j&1)v.pred[m-1-i]|=1u<<(m-1-j);
        }
        v.init();row[1]=mapid.at(v.canonical().first);coupled+=row[0]<=row[1];
        record.push_back(row);
    }
    for(auto& r:record)assert(record[r[1]][1]==r[0]&&record[r[1]][2]==r[2]);
    assert(sum==6611065248783ULL&&record.size()==2567284&&sizeof(record[0])==52);
    ofstream file("atlas10.bin",ios::binary);
    file.write((const char*)record.data(),52*record.size());
    file.close();assert(file);
    cout<<"classes "<<record.size()<<" representatives "<<coupled<<" weight "<<sum<<endl;
}
