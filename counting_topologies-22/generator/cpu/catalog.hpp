#include<bits/stdc++.h>

#include<omp.h>
using namespace std;
using u64=uint64_t;
using i64=long long;
using U=__uint128_t;
constexpr int M=10,L=1<<M;
u64 fac[M+1]={1};
int pc(int t){return __builtin_popcount(t);}
struct Core{
    int n=0, pred[M]{},up[M]{};
    int weight=0;
    void init(){
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            if(pred[j]>>i&1)up[i]|=1<<j;
    }
    // 按严格下集、严格上集大小分组，在同色点中求最小像。
    pair<u64,int> canonical(){
        int ord[M],key[M],lens[M],ptr=0;
        for(int i=0;i<n;i++){ord[i]=i;key[i]=16*pc(pred[i])+pc(up[i]);}
        sort(ord,ord+n,[&](int a,int b){return key[a]!=key[b]?key[a]<key[b]:a<b;});
        for(int i=0;i<n;i++)if(i==n-1 || key[ord[i]]!=key[ord[i+1]])lens[ptr++]=i+1;
        u64 best=~0ULL;
        int aut=0;
        while(true){
            u64 x=0;
            for(int i=0;i<n;i++) for(int j=0;j<i;j++) x=(x<<1)|((pred[ord[i]]>>ord[j])&1);
            if(x<best){best=x;aut=0;}
            aut+=x==best;
            int t=0;
            while(t<ptr&&!next_permutation(ord+(t?lens[t-1]:0),ord+lens[t]))t++;
            if(t==ptr)break;
        }
        return {best,aut};
    }
};
vector<Core> cat[M+1];
void catalog(int maxm){
    for(int i=1;i<=M;i++)fac[i]=fac[i-1]*i;
    cat[0].push_back(Core());
    cat[0][0].weight=1;
    for(int m=1;m<=maxm;m++){
        unordered_set<u64> used;
        for(auto &p:cat[m-1]){
            for(int a=0;a<1<<(m-1);a++){
                bool ok=true;
                for(int i=0;i<m-1;i++)if((a>>i&1)&&(p.pred[i]&~a))ok=false;
                if(!ok)continue;
                Core q=p;q.pred[m-1]=a;q.n=m;q.init();
                auto [id,t]=q.canonical();
                if(used.insert(id).second){
                    q.weight=fac[m]/t;cat[m].push_back(q);
                }
            }
        }
    }
}
