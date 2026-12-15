#include "catalog.hpp"
int main() {
 catalog(9);
 for(int r=1;r<=9;r++){
   ofstream o("atlas"+to_string(r)+".tsv");
   unordered_map<u64,int> ids;
   for(int j=0;j<cat[r].size();j++)ids[cat[r][j].canonical().first]=j;
   for(int j=0;j<cat[r].size();j++){
     auto &q=cat[r][j]; Core v=q;
     for(int i=0;i<r;i++)swap(v.pred[i],v.up[i]);
     int d=ids.at(v.canonical().first);
     o<<j<<" "<<d<<" "<<q.weight;
     for(int i=0;i<r;i++)o<<" "<<q.pred[i];
     o<<"\n";
   }
 }
}
