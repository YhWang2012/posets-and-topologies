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


constexpr int m=10,s=13;
constexpr int exceptions[5]={17419,95045,135294,136317,148904};
struct alignas(128) Tally{
    Acc value,labels,dir[m+1][m+1],mark[m][m];
    U cnt;
    void visit(const B* row,W v){
        int L[1024]={},n=1;
        int lines[m+1][m+1]={};
        const B* z=row+3;
        int w=row[2];
        cnt++;labels.add(1,w,1);value.add(v,w,1);
        for(int i=0;i<m;i++){
            int r=n;
            assert(z[i]<(1u<<i));
            for(int a=0;a<r;a++)if(!(z[i]&~L[a]))L[n++]=L[a]|(1<<i);
        }
        for(int i=0;i<m;i++){
            int h=0;for(int j=0;j<m;j++)h+=z[j]>>i&1;
            mark[pop(z[i])][h].add(v,w,1);
        }
        for(int j=0;j<n;j++){
            int a=L[j],b=10-pop(a);
            for(int k=0;k<n;k++)if((a|L[k])==1023)lines[b][10-pop(L[k])]++;
        }
        for(int i=0;i<=m;i++)for(int j=0;j<=m-i;j++)if(lines[i][j])dir[i][j].add(v,w,lines[i][j]);
    }
};
int main(int argc,char**argv){
    assert(argc==2);int t=atoi(argv[1]);assert(t==8||t==9);
    ifstream db("atlas10.bin",ios::binary);
    ifstream ext(t==8?"cut19/complete10_8.out":"cut19/base10_9.out");assert(db&&ext);
    int n=UN[10];
    vector<B> row(s*n);
    db.read((char*)row.data(),row.size()*4);assert(db&&db.peek()==EOF);
    vector<W> K(n);vector<int> key(n,-1);
    for(int j=0;j<n;j++){
        const B* r=row.data()+s*j;
        int a,b,i,w;
        string u;ext>>a>>b>>i>>w>>u;
        assert(a==10&&b==t&&i==j&&w==int(r[2])&&i==int(r[0])&&r[1]<B(n));
        K[j]=number(u);
        for(int k=0;k<5;k++)if(j==exceptions[k]||int(r[1])==exceptions[k])key[j]=k;
        assert((K[j]==0)==(t==9&&key[j]>=0));
    }
    string odd;assert(!(ext>>odd));
    vector<array<Tally,6>>T(omp_get_max_threads());
    #pragma omp parallel for schedule(dynamic,256)
    for(int i=0;i<n;i++){
        int d=row[s*i+1];
        assert(K[i]==K[d]&&row[s*d+1]==B(i)&&row[s*i+2]==row[s*d+2]&&key[d]==key[i]);
        T[omp_get_thread_num()][key[i]+1].visit(row.data()+i*s,key[i]<0?K[i]:1);
    }
    for(int l=0;l<6;l++){
        mpz_class v=0,b0=0;U cnt=0;
        for(auto& w:T){v+=w[l].value.val();b0+=w[l].labels.val();cnt+=w[l].cnt;}
        cout<<l<<" S "<<cnt<<" "<<b0<<" "<<v<<"\n";
        for(int i=0;i<=10;i++)for(int j=0;j<=10-i;j++){
            mpz_class u=0;
            for(auto& w:T)u+=w[l].dir[i][j].val();
            cout<<l<<" D "<<i<<" "<<j<<" "<<u<<"\n";
        }
        for(int i=0;i<10;i++)for(int j=0;j<10-i;j++){
            mpz_class u=0;
            for(auto& w:T)u+=w[l].mark[i][j].val();
            cout<<l<<" M "<<i<<" "<<j<<" "<<u<<"\n";
        }
    }
}
