#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <chrono>
#include <iostream>
#include <vector>
#include <string>
#include <numeric>
#include <omp.h>
using namespace std;
using U=uint64_t;
using u=uint32_t;
constexpr int n=11;
constexpr u total=48659250,unit=27720;
constexpr U mass=1396281677105899ULL;
constexpr array<u,n+1> fac={1,1,2,6,24,120,720,5040,40320,362880,3628800,39916800};
struct Core {u id,hi,lo;u p[n];};
static_assert(sizeof(Core)==56);
struct Vertex {
    u members;
    U a,b;
    bool operator<(const Vertex &v) const {return a!=v.a?a<v.a:b<v.b;}
    bool same(const Vertex &v) const {return a==v.a&&b==v.b;}
};
struct Canon {
    const u *p;
    Vertex c[n];
    u k=0, mult=1;
    u seq[n],last[n],order[n];
    U least=~U(0);
    u number=0;
    void dfs(u from,u pos){
        if(from==k){
            assert(pos==n);
            U key=0;u map[n];
            for(u h=0;h<n;h++){
                u v=order[h],b=p[v],mask=0;
                while(b){
                    u t=__builtin_ctz(b);b&=b-1;
                    mask|=1u<<map[t];
                }
                map[v]=h;
                key=(key<<h)|mask;
            }
            if(key<least){least=key;number=0;}
            if(key==least)++number;
            return;
        }
        u stop=last[from];
        do {
            u q=pos;
            for(u i=from;i<stop;i++)
                for(u z=c[seq[i]].members;z;z&=z-1)order[q++]=__builtin_ctz(z);
            dfs(stop,q);
        }while(stop>from+1&&next_permutation(seq+from,seq+stop));
    }
    pair<U,u> get(const u *down,const u *up){
        p=down;
        u seen=0;
        for(u j=0;j<n;j++){
            if(seen>>j&1)continue;
            u eq=0;
            for(u i=j;i<n;i++)if(down[i]==down[j]&&up[i]==up[j])eq|=1u<<i;
            seen|=eq;
            u s=__builtin_popcount(eq);
            mult*=fac[s];
            U a=(U(__builtin_popcount(down[j]))<<56)|(U(__builtin_popcount(up[j]))<<52)|(U(s)<<48);
            U b=0;
            for(u x=down[j];x;x&=x-1)a+=U(1)<<(4*__builtin_popcount(down[__builtin_ctz(x)]));
            for(u x=up[j];x;x&=x-1)b+=U(1)<<(4*__builtin_popcount(up[__builtin_ctz(x)]));
            c[k++]={eq,a,b};
        }
        sort(c,c+k);
        for(u i=0;i<k;i++)seq[i]=i;
        for(u i=0;i<k;){
            u j=i+1;
            while(j<k&&c[i].same(c[j]))++j;
            last[i]=j;i=j;
        }
        dfs(0,0);
        assert(number&&fac[n]%(number*mult)==0);
        return {least,fac[n]/(number*mult)};
    }
};
struct Entry{
    U code;
    u tag;
    bool operator<(const Entry&b) const {return code!=b.code?code<b.code:tag<b.tag;}
};
double now(){return omp_get_wtime();}
int main(int argc,char **argv){
    bool sample=argc>1;
    u count=sample?stoul(argv[1]):total;
    assert(count>0&&count<=total);
    double t=now();
    vector<Core> data(count);
    auto f=fopen("expanded11.bin","rb");assert(f);
    assert(fread(data.data(),sizeof(Core),count,f)==count);
    if(!sample)assert(fgetc(f)==EOF);
    fclose(f);
    vector<Entry> entries(2*count);
    vector<u> weight(count);
    cout<<"loaded "<<count<<" columns in "<<now()-t<<" sec, threads "<<omp_get_max_threads()<<endl;
    #pragma omp parallel for schedule(dynamic,4096)
    for(u j=0;j<count;j++){
        const u *p=data[j].p;
        assert(data[j].id==j);
        u up[n]={};
        for(u i=0;i<n;i++){
            assert(p[i]<(1u<<i));
            for(u b=p[i];b;b&=b-1){
                u h=__builtin_ctz(b);assert(!(p[h]&~p[i]));up[h]|=1u<<i;
            }
        }
        auto a=Canon().get(p,up);
        auto b=Canon().get(up,p);
        assert(a.second==b.second);
        weight[j]=a.second;
        entries[2*j]={a.first,j};
        entries[2*j+1]={b.first,j+count};
    }
    cout<<"labeled both orientations "<<now()-t<<" sec"<<endl;
    sort(entries.begin(),entries.end());
    cout<<"sorted "<<now()-t<<" sec"<<endl;
    vector<u> root(count,count),op(count,count);
    u distinct=0,maxdup=0,missing=0;
    for(u i=0;i<2*count;){
        u j=i+1;
        while(j<2*count&&entries[j].code==entries[i].code)j++;
        u first=entries[i].tag;
        if(first>=count){assert(sample);missing++;i=j;continue;}
        U sum=0;u dup=0;
        for(u h=i;h<j;h++){
            u idx=entries[h].tag;
            if(idx<count){
                assert(weight[idx]==weight[first]);root[idx]=first;
                sum+=U(data[idx].hi)<<32|data[idx].lo;
                ++dup;
            }else op[idx-count]=first;
        }
        if(sample)assert(sum<=U(weight[first])*unit);
        else assert(sum==U(weight[first])*unit);
        ++distinct;maxdup=max(maxdup,dup);
        i=j;
    }
    cout<<"distinct "<<distinct<<" max copies "<<maxdup<<" unmatched "<<missing<<" sec "<<now()-t<<endl;
    vector<u> dense(count,count);
    u start=0;
    for(u i=0;i<count;i++)if(root[i]==i)dense[i]=start++;
    assert(start==distinct);
    U sum=0;
    u self=0,pairs=0;
    for(u i=0;i<count;i++){
        assert(root[i]<=i&&weight[root[i]]==weight[i]&&op[root[i]]==op[i]);
        u j=op[i];
        if(j==count){assert(sample);continue;}
        assert(root[j]==j&&op[j]==root[i]&&weight[j]==weight[i]);
        if(root[i]==i){
            sum+=weight[i];
            if(j==i)++self;
            if(i<=j)++pairs;
        }
    }
    cout<<"orbits "<<pairs<<" self-dual "<<self<<" mass "<<sum<<" sec "<<now()-t<<endl;
    if(sample)return 0;
    assert(sum==mass&&distinct+self==2*pairs&&root[0]==0&&op[0]==0);
    FILE *out=fopen("atlas11.next","wb"),*sizes=fopen("atlas11N.next","wb");assert(out&&sizes);
    vector<array<u,7>> small(65536);
    vector<u> N(distinct);
    for(u begin=0;begin<count;){
        u len=min(u(65536),count-begin);
        #pragma omp parallel for schedule(dynamic,128)
        for(u j=0;j<len;j++){
            const u* pred=data[begin+j].p;
            int ids[2048]={};unsigned len=1;
            for(int h=0;h<11;h++){
                unsigned old=len;
                assert(pred[h]<(1u<<h));
                for(unsigned k=0;k<old;k++)if(!(pred[h]&~ids[k]))ids[len++]=ids[k]|(1<<h);
            }
            small[j][0]=len;
        }
        for(u j=0;j<len;j++){
            u h=begin+j;
            if(root[h]!=h){assert(N[dense[root[h]]]==small[j][0]);continue;}
            Core d=data[h];
            d.id=dense[h];d.hi=dense[op[h]];d.lo=weight[h];
            assert(fwrite(&d,sizeof(Core),1,out)==1);
            N[d.id]=small[j][0];assert(12<=N[d.id]&&N[d.id]<=2048);
        }
        begin+=len;
    }
    for(u i=0;i<count;i++)if(root[i]==i)assert(N[dense[i]]==N[dense[op[i]]]);
    assert(N[0]==2048);
    assert(fwrite(N.data(),4,distinct,sizes)==distinct);
    assert(!fclose(out)&&!fclose(sizes));
    assert(!rename("atlas11.next","atlas11.bin")&&!rename("atlas11N.next","atlas11N.bin"));
    cout<<"PASS atlas11, weight per type checked against labeled multiplicity, total "<<sum<<" orbit count "<<pairs<<" seconds "<<now()-t<<endl;
}
