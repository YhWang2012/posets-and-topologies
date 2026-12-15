#include <bits/stdc++.h>
using namespace std;
using u64=uint64_t;using U=__uint128_t;
constexpr unsigned long long unit=27720;
constexpr unsigned long long n12=414864951055853499ull;
constexpr int m=11;
struct Ideal {unsigned set, mult; u64 score;};
struct Data {u64 n=0,ideals=0;U sum=0;u64 high=0;};
string show(U x){
    string z;
    do{z+=char('0'+x%10);x/=10;}while(x);
    reverse(z.begin(),z.end());return z;
}
int main(int argc,char **argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    const bool emit=argc>1&&string(argv[1])=="stream";
    unsigned start=argc>2?stoul(argv[2]):0,stop=argc>3?stoul(argv[3]):48659250;
    assert(start<=stop&&stop<=48659250);
    unsigned choose[12][12]={};u64 pow12[m]={1};
    for(int i=0;i<12;i++){
        choose[i][0]=choose[i][i]=1;
        for(int j=1;j<i;j++)choose[i][j]=choose[i-1][j-1]+choose[i-1][j];
        if(i>0&&i<m)pow12[i]=pow12[i-1]*12;
    }
    ifstream fin("expanded11.bin",ios::binary);assert(fin);
    fin.seekg(start*56ull);
    Data D;U parentMass=0;
    array<unsigned,14> row;
    unsigned at=start;
    Ideal ideals[1<<m];ideals[0]={0,1,0};
    auto t=chrono::steady_clock::now();
    while(at<stop){
        assert(fin.read((char*)row.data(),sizeof row));
        assert(row[0]==at);
        u64 weight=(u64(row[1])<<32)|row[2];parentMass+=weight;
        unsigned *p=row.data()+3,up[m]={};u64 val[m];
        unsigned maxd=0,ties=0;u64 best=0;
        for(int j=0;j<m;j++){
            unsigned deg=__builtin_popcount(p[j]);val[j]=pow12[deg];u64 score=0;
            for(unsigned z=p[j];z;z&=z-1){
                unsigned i=__builtin_ctz(z);
                up[i]|=1u<<j;score+=val[i];
            }
            if(deg>maxd||(deg==maxd&&score>best)){maxd=deg;best=score;ties=0;}
            if(deg==maxd&&score==best)ties++;
        }
        unsigned seen=0,num=1;
        for(unsigned j=0;j<m;j++){
            if(seen>>j&1)continue;
            unsigned twin[12]={};unsigned u=0;
            for(unsigned k=j;k<m;k++)if(p[k]==p[j]&&up[k]==up[j]){
                twin[u+1]=twin[u]|(1u<<k);++u;
            }
            assert(u);seen|=twin[u];
            unsigned limit=num;
            for(unsigned h=0;h<limit;h++){
                const auto &x=ideals[h];
                if(p[j]&~x.set)continue;
                if(u==1)ideals[num++]={x.set|twin[1],x.mult,x.score+val[j]};
                else for(unsigned i=1;i<=u;i++)
                    ideals[num++]={x.set|twin[i],x.mult*choose[u][i],x.score+val[j]*i};
            }
        }
        D.ideals+=num;
        for(unsigned h=0;h<num;h++){
            auto &x=ideals[h];unsigned deg=__builtin_popcount(x.set);
            if(deg<maxd||(deg==maxd&&x.score<best))continue;
            unsigned den=deg==maxd&&x.score==best?ties+1:1;
            assert(unit%den==0);
            u64 factor=12*(unit/den)*x.mult;
            U w=U(weight)*factor;
            assert(w>0&&w<(U(1)<<64));
            ++D.n;D.high=max(D.high,u64(w));D.sum+=w;
            if(emit){
                // Parent id (26 bits), predecessor set (11), multiplier divided by 12 (27).
                assert(at<(1u<<26)&&factor%12==0&&factor/12<(1u<<27));
                u64 pack=at|(u64(x.set)<<26)|((factor/12)<<37);
                cout.write((char*)&pack,sizeof pack);
            }
        }
        ++at;
        if((at-start)%4194304==0||at==stop){
            double dt=chrono::duration<double>(chrono::steady_clock::now()-t).count();
            cerr<<"parents "<<at<<" children "<<D.n<<" weighted "<<show(D.sum)<<" sec "<<dt<<endl;
        }
    }
    if(emit){cout.flush();assert(cout);}
    if(!start&&stop==48659250){
        assert(parentMass==U(1396281677105899ull)*unit);
        assert(D.sum==U(n12)*unit*unit);
        cerr<<"PASS mass "<<n12<<" scaled by "<<unit*unit<<" rows "<<D.n<<" peak "<<D.high<<" ideal classes "<<D.ideals<<endl;
    }
}
