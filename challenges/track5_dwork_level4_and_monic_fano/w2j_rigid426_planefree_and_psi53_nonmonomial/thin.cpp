#include "rank.hpp"
#include <iostream>
#include <utility>
#include <numeric>
#include <random>
#include <thread>
#include <mutex>

using namespace std;
vector<vector<pair<int,int>>> terms;
int idx[462][462];
int score(const vector<int>& selection){
    array<int,6188> f{};
    for(int t:selection) for(auto [i,x]:terms[t]) f[i]+=x;
    for(int &x:f)x%=13;
    Matrix a(462);
    for(int i=0;i<462;i++)for(int j=0;j<462;j++)a[i][j]=f[idx[i][j]];
    return rank13(a);
}
mutex lock_out;
int best=10000;
void try_set(int seed){
    vector<int> all(terms.size());
    iota(all.begin(),all.end(),0);
    mt19937 r(seed);
    shuffle(all.begin(),all.end(),r);
    vector<int> picked;
    for(int x:all){
        picked.push_back(x);
        if(picked.size()>=20 && score(picked)==426)break;
    }
    if(score(picked)!=426)return;
    for(int i=0;i<int(picked.size());){
        vector<int> smaller=picked;
        smaller.erase(smaller.begin()+i);
        if(score(smaller)==426)picked=smaller;
        else i++;
    }
    lock_guard<mutex> guard(lock_out);
    if(int(picked.size())<best){
        best=picked.size();
        cout<<best;
        for(int i:picked)cout<<' '<<i;
        cout<<endl;
    }
}
int main(){
    int n;
    cin>>n;
    terms.resize(n);
    for(auto &row:terms){
        int sz;
        cin>>sz;
        row.resize(sz);
        for(auto &[i,x]:row)cin>>i>>x;
    }
    for(auto &row:idx)for(int &i:row)cin>>i;
    if(!cin)return 1;
    vector<thread> jobs;
    for(int i=0;i<6;i++)jobs.emplace_back([i]{for(int j=i;j<42;j+=6)try_set(j);});
    for(auto &t:jobs)t.join();
}
