// Direct reader for the eight-dimensional two-level incidence certificate.
// The producer only sums at orbit representatives. Here all signed row pairs
// are examined, and primitivity uses coordinates in a unimodular E8 basis.
#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>
#include <vector>

using namespace std;
using L=long long;
using Row=array<int,8>;
using Hopf=array<int,5>;
using Sig=array<int,3>;

static int label(Row a) {
    int sign=0,key=0;
    for (auto x:a) {
        if (x<-4 || x>4) return -1;
        if (!sign && x) sign=x<0?-1:1;
        key=key*9+(4+sign*x);
    }
    return sign?key:-1;
}

template<class T>
static int dot(const T &a,const T &b) {
    return inner_product(a.begin(),a.end(),b.begin(),0);
}

// Every primitive rank-two closure has Gram determinant at least 3.
// The proposed pair has Gram determinant at most 36. Only 2 and 3
// can divide the index. Both rows are individually primitive.
static bool saturated(const Row &x,const Row &y) {
    bool two=false,threea=false,threeb=false;
    for(int i=0;i<8;i++){
        two|=(x[i]-y[i])%2!=0;
        threea|=(x[i]-y[i])%3!=0;
        threeb|=(x[i]+y[i])%3!=0;
    }
    return two&&threea&&threeb;
}

static Row normalize(Row v) {
    int g=0;
    for(int x:v) g=gcd(g,x);
    for(int x:v)if(x){if(x<0)g=-g;break;}
    for(auto &x:v)x/=g;
    return v;
}

extern "C" int replay_layers(int n,const int* a,const int* e,const int* o,
    const int* C,int t,const int* config,const int* vwt,int h,
    L* counts,L* details,L* orbit,L* ops) {
    vector<Row> V(n),E(n);
    vector<Hopf> T(n);
    vector<array<Row,5>> CV(n);
    unordered_map<int,int> index;
    for(int i=0;i<n;i++){
        copy_n(a+8*i,8,V[i].begin());copy_n(e+8*i,8,E[i].begin());
        int k=label(V[i]);
        if(k<0 || !index.emplace(k,i).second)return 1;
        for(int b=0;b<5;b++){
            for(int r=0;r<8;r++) CV[i][b][r]=inner_product(C+64*b+8*r,C+64*b+8*r+8,V[i].begin(),0);
            int w=dot(CV[i][b],V[i]);
            if(w%4)return 2;
            T[i][b]=w/4;
        }
    }
    map<Sig,int> tags;
    for(int i=0;i<t;i++){
        Sig k={config[4*i],config[4*i+1],config[4*i+2]};
        if(!tags.emplace(k,i).second)return 3;
    }
    auto paircode=[&](int i,int j){
        int x=dot(V[i],V[j]),y=dot(T[i],T[j]);
        return ((x*x*100+y+40)*5+min(o[i],o[j]))*5+max(o[i],o[j]);
    };
    set<pair<int,vector<int>>> slot_shapes;
    array<int,5> seen{};
    for(int i=0;i<n;i++){
        int b=o[i],p=dot(V[i],V[i]),wt=vwt[b];
        bool sample=!seen[b]++;
        L total=0;
        array<L,320> X{};
        array<L,25> Y{};
        array<L,5> residual{};
        map<Row,int> slots;
        map<Row,vector<int>> slots_sample;
        for(int j=0;j<n;j++) if(i!=j) {
            ++ops[0];
            if(!saturated(E[i],E[j]))continue;
            ++ops[1];
            int g=dot(V[i],V[j]);
            Row z{};
            for(int u=0;u<8;u++)z[u]=p*V[j][u]-g*V[i][u];
            Hopf cross{};
            for(int r=0;r<5;r++)cross[r]=dot(CV[i][r],V[j])/4;
            for(int sign:{0,-1,1}){
                int m=-1;
                if(!sign){
                    if(g||dot(cross,cross))continue;
                }else{
                    Row x{};
                    for(int u=0;u<8;u++)x[u]=V[i][u]-sign*V[j][u];
                    auto it=index.find(label(x));
                    if(it==index.end()||it->second<=j)continue;
                    m=it->second;
                }
                Sig key={paircode(i,j),m<0?0:paircode(i,m),m<0?0:paircode(j,m)};
                sort(key.begin(),key.end());
                auto it=tags.find(key);
                if(it==tags.end())return 4;
                int id=it->second,coef=config[4*id+3];
                ++ops[2];
                if(i<j&&(m<0||i<m))++counts[id];
                total+=coef;
                Row proj=normalize(z);
                slots[proj]+=coef;
                if(sample)slots_sample[proj].push_back(id);
                Hopf H{};
                for(int r=0;r<5;r++)H[r]=T[j][r]-sign*cross[r];
                if(dot(H,H))details[i*10+8]+=coef;
                else details[i*10+9]++;
                for(int r=0;r<5;r++) {
                    residual[r]+=L(coef)*H[r];
                    if(!H[r])continue;
                    for(int u=0;u<8;u++)if(z[u]){
                        for(int w=0;w<8;w++){
                            int d=r*64+u*8+w;
                            L value=L(z[u])*z[w]*H[r];
                            X[d]+=L(coef)*value;
                            if(sample)orbit[(b*345+d)*t+id]+=value;
                        }
                    }
                    for(int u=0;u<5;u++) {
                        int d=r*5+u;
                        Y[d]+=L(coef)*H[r]*H[u];
                        if(sample)orbit[(b*345+320+d)*t+id]+=H[r]*H[u];
                    }
                }
            }
        }
        for(auto &u:slots_sample) {
            sort(u.second.begin(),u.second.end());
            slot_shapes.emplace(b,u.second);
        }
        int slack=wt;
        for(auto &u:slots)slack=min(slack,wt-u.second);
        if(slack<=0||total<=4*wt)return 5;
        for(int r=0;r<5;r++) {
            for(int u=0;u<8;u++)for(int w=0;w<8;w++){
                int z=C[r*64+u*8+w]*p*p-p*(CV[i][r][u]*V[i][w]+CV[i][r][w]*V[i][u])
                    +4*T[i][r]*V[i][u]*V[i][w];
                if(X[r*64+u*8+w]!=4LL*h*wt*z)return 6;
            }
            for(int u=0;u<5;u++)Y[r*5+u]-=L(wt)*(T[i][r]*T[i][u]+(u==r?6*h:0));
        }
        for(int r=0;r<25;r++)if(Y[r]!=(r%6==0?Y[0]:0))return 7;
        details[i*10]=total;details[i*10+1]=slack;details[i*10+2]=Y[0];
        for(int r=0;r<5;r++)details[i*10+3+r]=residual[r]+L(wt)*T[i][r];
    }
    ops[3]=slot_shapes.size();
    return 0;
}
