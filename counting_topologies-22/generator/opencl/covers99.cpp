#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <fstream>
#include <string>
#include <cassert>
#include <tuple>
#include <map>
#include <cstdint>
using namespace std;
using u=uint32_t;
int pop(u n){return __builtin_popcount(n);}
int low(u n){return __builtin_ctz(n);}
int main(int argc,char**argv){
    for(int arg=1;arg<argc;arg++){
        int m=stoi(argv[arg]);assert(6<=m&&m<=9);
        string tag=argv[arg];
        ifstream f("atlas"+tag+".tsv");ofstream out("covers"+tag+".tsv");
        u i,d,w,n=0;
        u mask=(1u<<m)-1;
        vector<u> by[10];
        for(u a=0;a<=mask;a++)by[pop(a)].push_back(a);
        vector<array<int,4>> sig;
        vector<u> dual;
        map<tuple<int,int,int>,u> hist;
        while(f>>i>>d>>w){
            assert(i==n++&&w);
            u pred[9]={},adj[9]={};int N=0;
            for(int j=0;j<m;j++){
                f>>pred[j];assert(pred[j]<(1u<<j));
                u edges=pred[j];
                for(u r=edges;r;r&=r-1)edges&=~pred[low(r)];
                adj[j]=edges;
                for(u r=edges;r;r&=r-1)adj[low(r)]|=1u<<j;
            }
            u lower[512]={};
            for(u a=0;a<=mask;a++){
                if(a)lower[a]=lower[a&(a-1)]|pred[low(a)];
                N+=!(lower[a]&~a);
            }
            int s=0,stars=0,nr=0;
            vector<u> best;
            for(auto [p,allowed]:{pair{2,0},pair{3,0},pair{2,4},pair{4,0},pair{3,3},pair{5,0},pair{4,2},pair{6,0}}){
                stars=10;nr=-1;
                for(u a:by[p]){
                    u v=mask^a;
                    int count=0;
                    bool good=true;
                    // Each remaining component is a nontrivial star or a singleton.
                    for(u r=v;r;r&=r-1){
                        int j=low(r);u nbr=adj[j]&v;
                        if(!nbr)continue;
                        if(!allowed){good=false;break;}
                        if(nbr&(nbr-1)){
                            count++;
                            for(u h=nbr;h;h&=h-1)if((adj[low(h)]&v)!=(1u<<j)){good=false;break;}
                        }else if(low(nbr)>j && (adj[low(nbr)]&v)==(1u<<j))count++;
                        if(!good||count>allowed||count>stars){good=false;break;}
                    }
                    if(!good)continue;
                    int e=0;
                    for(u r=a;r;r&=r-1)e+=pop(pred[low(r)]&a);
                    if(count<stars || e>nr){best.clear();stars=count;nr=e;}
                    if(count==stars&&e==nr)best.push_back(a);
                }
                if(!best.empty()){s=p;break;}
            }
            assert(s>=2);hist[{s,stars,nr}]++;
            out<<i<<' '<<N<<' '<<s<<' '<<stars<<' '<<nr;
            for(u j:best)out<<' '<<j;
            out<<'\n';
            sig.push_back({N,s,stars,nr});dual.push_back(d);
        }
        assert((n==array<u,4>{318,2045,16999,183231}[m-6]));
        for(u i=0;i<n;i++){assert(dual[i]<n&&dual[dual[i]]==i&&sig[i]==sig[dual[i]]);}
        cout<<"PASS "<<m<<" rows "<<n<<" by (pivots,stars,relations) "<<endl;
        for(auto [key,k]:hist){auto [s,p,e]=key;cout<<s<<' '<<p<<' '<<e<<" count "<<k<<endl;}
    }
}
