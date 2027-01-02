// stdin contains exactly two expanded forms over F_13. No file access.
#include <algorithm>
#include <array>
#include <bit>
#include <iostream>
#include <map>
#include <string>
#include <stdexcept>
#include <unordered_map>
#include <vector>
using namespace std;
using V=array<int,6>;
using Mat=vector<V>;
// Six 5-bit exponent fields in the key. Multiplication adds keys without carries.
// The same sparse type also stores vectors indexed by the independent atoms.
using Poly=map<int,int>;

int mod(int a){return (a%13+13)%13;}
int inv(int a){for(int i=1;i<13;i++)if(mod(a*i)==1)return i;throw runtime_error("division by zero");}
void check(bool ok,const char* msg){if(!ok)throw runtime_error(msg);}
int u(int i){return 1<<(5*i);}
int ex(int m,int i){return (m>>(5*i))&31;}
void add(Poly& p,int m,int c){if(!c)return;auto &v=p[m];v=mod(v+c);if(!v)p.erase(m);}
void axpy(Poly& p,const Poly& a,int t,int shift=0){
 if(t)for(auto [m,c]:a)add(p,m+shift,c*t);
}
Poly scale(const Poly& p,int t){Poly r;axpy(r,p,t);return r;}
Poly mul(const Poly& a,const Poly& b){Poly r;for(auto [m,c]:a)axpy(r,b,c,m);return r;}
Poly dif(const Poly& a,int i){Poly r;for(auto [m,c]:a)if(ex(m,i))add(r,m-u(i),c*ex(m,i));return r;}
Poly readform(int d){
 int n;check(bool(cin>>n)&&n>0&&n<=6188,"term count");
 Poly a;
 for(int i=0;i<n;i++){
  int m=0,s=0,c;
  for(int j=0;j<6;j++){check(bool(cin>>c)&&c>=0&&c<=d,"exponent");m+=c*u(j);s+=c;}
  check(s==d&&bool(cin>>c)&&c>0&&c<13&&!a.count(m),"bad term"); a[m]=c;
 }
 return a;
}
void printv(V a){
 cout<<"["; for(int i=0;i<6;i++)cout<<(i?",":"")<<a[i];cout<<"]";
}
void printmat(const Mat& a){
 cout<<"[";bool b=false;for(auto v:a){if(b)cout<<",";printv(v);b=true;}cout<<"]";
}
void printpoly(const Poly& a){
 cout<<"[";bool b=false;for(auto [m,c]:a){
 if(b)cout<<",";cout<<"[";for(int i=0;i<6;i++)cout<<ex(m,i)<<",";cout<<c<<"]";b=true;
 }cout<<"]";
}
Mat trans(const Mat& a){
 Mat r(6);for(int i=0;i<6;i++)for(int j=0;j<6;j++)r[i][j]=a[j][i];return r;
}
Mat inverse(Mat a,int n,int& det){
 Mat b(n);det=1;
 for(int i=0;i<n;i++)b[i][i]=1;
 for(int i=0;i<n;i++){
  int k=i;while(k<n&&!a[k][i])k++;
  check(k<n,"singular basis");
  if(k!=i){swap(a[k],a[i]);swap(b[k],b[i]);det=-det;}
  int t=inv(a[i][i]);det=mod(det*a[i][i]);
  for(int j=0;j<n;j++)a[i][j]=mod(t*a[i][j]),b[i][j]=mod(t*b[i][j]);
  for(k=0;k<n;k++)if(k!=i){
   t=a[k][i];
   for(int j=0;j<n;j++)a[k][j]=mod(a[k][j]-t*a[i][j]),b[k][j]=mod(b[k][j]-t*b[i][j]);
  }
 }
 return b;
}
int rankm(Mat a){
 int r=0;
 for(int i=0;i<6;i++){
  int k=r;while(k<int(a.size())&&!a[k][i])k++;
  if(k==int(a.size()))continue;
  swap(a[k],a[r]);int t=inv(a[r][i]);
  for(k=r+1;k<int(a.size());k++)if(a[k][i]){
   int h=t*a[k][i];for(int j=i;j<6;j++)a[k][j]=mod(a[k][j]-h*a[r][j]);
  }
  r++;
 }
 return r;
}
// Compute f(Ax) by elementary changes. The inverse row operations act
// as successive substitutions in the order in which elimination uses them.
Poly compose(Poly f,Mat a){
 for(int i=0;i<6;i++){
  int k=i;while(k<6&&!a[k][i])k++;
  check(k<6,"bad substitution");
  if(k!=i){
   swap(a[k],a[i]); Poly g;
   for(auto [m,c]:f)g[m+(ex(m,i)-ex(m,k))*(u(k)-u(i))]=c;
   f.swap(g);
  }
  int t=a[i][i];for(int &j:a[i])j=mod(j*inv(t));
  for(auto &[m,c]:f)for(int j=0;j<ex(m,i);j++)c=mod(c*t);
  for(k=0;k<6;k++)if(k!=i&&a[k][i]){
   t=a[k][i];for(int j=0;j<6;j++)a[k][j]=mod(a[k][j]-t*a[i][j]);
   Poly g;
   for(auto [m,c]:f){
    int e=ex(m,k),z=c;
    for(int j=0;j<=e;j++){
     add(g,m+j*(u(i)-u(k)),z);
     if(j<e)z=mod(z*t*(e-j)*inv(j+1));
    }
   }
   f.swap(g);
  }
 }
 return f;
}
template<class Op>void points(Op op){
 int n=1;
 for(int i=5;i>=0;i--,n*=13)for(int j=0;j<n;j++){
  V a{};a[i]=1;
  for(int k=i+1,l=j;k<6;k++,l/=13)a[k]=l%13;
  op(a);
 }
}
int index6(const V& v){int n=0;for(int i=5;i>=0;i--)n=13*n+v[i];return n;}
// Tensor-product evaluation, initially in the degree <=6 coefficient box.
vector<unsigned char> grid(const Poly& F){
 vector<unsigned char>a(4826809);
 for(auto [m,c]:F){V v;for(int i=0;i<6;i++)v[i]=ex(m,i);a[index6(v)]=c;}
 for(int i=0,s=1;i<6;i++,s*=13)
 for(int k=0;k<4826809;k+=s*13)for(int j=k;j<k+s;j++){
  int w[7];for(int l=0;l<7;l++)w[l]=a[j+l*s];
  for(int x=0;x<13;x++){
   int z=w[6];for(int l=5;l>=0;l--)z=z*x+w[l];
   a[j+x*s]=mod(z);
  }
 }
 return a;
}

// A reflection with negative eigendirection v, F(v) != 0, must have
// fixed space ker dF_v. Test its six columns first, then the exact identity.
Mat reflections(const Poly& F){
 auto val=grid(F);
 // Derivative from the values at 0,...,6 of f(v+t e_i).
 int diff[7]={};for(int t=1;t<=6;t++){
  int a=inv(t);
  for(int j=1;j<=6;j++)if(j!=t)a=mod(a*(-j)*inv(t-j));
  diff[t]=a;diff[0]=mod(diff[0]-a);
 }
 map<int,Mat> axes;
 points([&](V v){
  int b=index6(v),f=val[b];if(!f)return;
  V l{};int h=inv(3*f);
  for(int i=0,s=1;i<6;i++,s*=13){
   int d=0;for(int t=0;t<=6;t++)d+=diff[t]*val[b+s*((v[i]+t)%13-v[i])];
   l[i]=mod(h*d);
   V w;for(int j=0;j<6;j++)w[j]=mod((i==j)-v[j]*l[i]);
   if(val[index6(w)]!=val[s])return;
  }
  Mat r(6);for(int i=0;i<6;i++)for(int j=0;j<6;j++)r[i][j]=mod((i==j)-v[i]*l[j]);
  if(compose(F,r)!=F)return;
  Mat H(6);
  for(int i=0;i<6;i++)for(int j=0;j<6;j++)
   for(auto [m,c]:dif(dif(F,i),j)){
    for(int k=0;k<6;k++)for(int a=0;a<ex(m,k);a++)c=mod(c*v[k]);
    H[i][j]=mod(H[i][j]+c);
   }
  axes[rankm(H)].push_back(v);
 });
 cout<<"\"reflections_by_hessian_rank\":{";
 Mat chosen;bool flag=false;
 for(auto &[r,vs]:axes){
  if(flag)cout<<",";flag=true;
  cout<<"\""<<r<<"\":"<<vs.size();
  if(r>2)chosen.insert(chosen.end(),vs.begin(),vs.end());
 }
 cout<<"},";
 chosen.insert(chosen.end(),axes[1].begin(),axes[1].end());
 check(chosen.size()==6&&axes[1].size()==2,"wrong reflection profile");
 return trans(chosen);
}
Poly form(V v,int degree){
 Poly p;for(int i=0;i<6;i++)if(v[i])p[degree*u(i)]=v[i];return p;
}

// In the square variables the cubic Hessian is congruent to a diagonal
// matrix of linear forms. Its rank-one locus supplies the dual frame.
Mat decompose(const Poly& F){
 Poly C;
 for(auto [m,c]:F){
  for(int i=0;i<6;i++)check(!(ex(m,i)&1),"odd exponent");
  C[m/2]=c;
 }
 int T[6][6][6]={};
 for(int i=0;i<6;i++)for(int j=0;j<6;j++)
 for(auto [m,c]:dif(dif(C,i),j))for(int k=0;k<6;k++)if(m==u(k))T[i][j][k]=c;
 Mat a;
 points([&](V v){
  Mat H(6);
  for(int i=0;i<6;i++)for(int j=0;j<6;j++){
   int s=0;for(int k=0;k<6;k++)s+=T[i][j][k]*v[k];
   H[i][j]=mod(s);
  }
  if(rankm(H)==1)a.push_back(v);
 });
 check(a.size()==6,"cubic axes");
 int d;Mat rows=inverse(trans(a),6,d);
 Poly sum;
 for(int i=0;i<6;i++){
  int n=0;
  for(auto [m,c]:C){
   for(int j=0;j<6;j++)for(int k=0;k<ex(m,j);k++)c=mod(c*a[i][j]);
   n+=c;
  }
  int s=1;while(s<13&&mod(s*s*s-n))s++;check(s<13,"no cube root");
  for(int &v:rows[i])v=mod(v*s);
  Poly q=form(rows[i],2);axpy(sum,mul(mul(q,q),q),1);
 }
 check(sum==F,"cubic reconstruction");return rows;
}
struct Basis {
 map<int,Poly> piv;
 // Reduce the leading terms, or all terms if full=true.
 void reduce(Poly& a,bool full) const {
  Poly rem;
  while(!a.empty()){
   auto [m,c]=*a.rbegin();auto it=piv.find(m);
   if(it!=piv.end())axpy(a,it->second,-c);
   else if(!full)break;
   else {rem[m]=c;a.erase(m);}
  }
  if(full)a.swap(rem);
 }
 void insert(Poly a){
  reduce(a,false);if(!a.empty()){
   auto [m,c]=*a.rbegin();piv[m]=scale(a,inv(c));
  }
 }
};
vector<int> mons(int n,int d){
 if(d<0)return {};
 if(n==1)return {d};
 vector<int> r;
 for(int i=0;i<=d;i++)for(int m:mons(n-1,d-i))r.push_back(m+i*u(n-1));
 return r;
}

// Reduce the 4-variable part by all Jacobian multiples through degree 12.
// Two isolated pure sixth powers contribute independent exponent bounds.
struct Ring {
 Basis J; unordered_map<int,Poly> cache;
 Ring(const Poly& F){
  for(int i=4;i<6;i++)check(dif(F,i).size()==1&&dif(F,i).count(5*u(i)),"bad isolated axis");
  for(int i=0;i<4;i++){
   auto g=dif(F,i);
   for(auto [m,c]:g)check(m<u(4),"mixed term");
   for(int d=0;d<=7;d++)for(int t:mons(4,d)){ Poly a;axpy(a,g,1,t);J.insert(a); }
  }
  for(int m:mons(4,12)){
   Poly a={{m,1}};J.reduce(a,true);cache[m]=a;
  }
 }
 Poly normal(const Poly& p){
  Poly a;
  for(auto [m,c]:p)if(ex(m,4)<5&&ex(m,5)<5){
   int k=m%u(4);
   if(!cache.count(k)){Poly b={{k,1}};J.reduce(b,true);cache[k]=b;}
   axpy(a,cache.at(k),c,m-k);
  }
  return a;
 }
};
using Atom=array<Poly,6>;
Poly jac(const Atom& a){
 array<Poly,64> d;d[0][0]=1;
 for(int i=0;i<6;i++)for(int j=0;j<6;j++){
  Poly p=dif(a[i],j);if(p.empty())continue;
  for(unsigned s=0;s<64;s++)if(popcount(s)==i&&!(s>>j&1))
   axpy(d[s|(1<<j)],mul(d[s],p),popcount(s>>(j+1))%2?-1:1);
 }
 return d[63];
}

// A pivot stores its normalized character and the coefficients expressing
// it in the original independent list. No target information enters rec().
struct Search {
 const Poly& F; Ring& ring; Mat L;
 vector<Atom> atoms;
 map<int,pair<Poly,Poly>> piv;
 int counts[3]={};int planes=0;
 void append(const Atom& a){
  Poly p;for(int i=0;i<6;i+=2)axpy(p,mul(a[i],a[i+1]),1);
  check(p==F,"factorization error");
  Poly j=ring.normal(jac(a));
  Poly trace={{int(atoms.size()),1}};
  while(!j.empty()){
   auto [m,c]=*j.rbegin();
   if(!piv.count(m)){
    piv[m]={scale(j,inv(c)),scale(trace,inv(c))};atoms.push_back(a);break;
   }
   auto &[r,t]=piv[m];axpy(j,r,-c);axpy(trace,t,-c);
  }
 }
 void visit(Mat A,vector<Poly>& B){
  planes++;
  // Find all independent square differences inside this 3-space.
  Mat rr=A,U(3);for(int i=0;i<3;i++)U[i][i]=1;
  int cols[3],n=0;
  for(int j=0;j<6&&n<3;j++){
   int k=n;while(k<3&&!rr[k][j])k++;
   if(k==3)continue;
   swap(rr[k],rr[n]);swap(U[k],U[n]);int h=inv(rr[n][j]);
   for(int i=0;i<6;i++)rr[n][i]=mod(rr[n][i]*h),U[n][i]=mod(U[n][i]*h);
   for(k=0;k<3;k++)if(k!=n){
    h=rr[k][j];for(int i=0;i<6;i++)rr[k][i]=mod(rr[k][i]-h*rr[n][i]),U[k][i]=mod(U[k][i]-h*U[n][i]);
   }
   cols[n++]=j;
  }
  check(n==3,"dependent plane equations");
  Mat rows,change;
  vector<array<int,3>> split;
  for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int t=1;t<=6;t++){
   V q{},v{},w{};q[i]=1;q[j]=mod(-t*t);
   for(int k=0;k<3;k++)for(int l=0;l<6;l++){
    v[l]=mod(v[l]+q[cols[k]]*rr[k][l]);
    w[l]=mod(w[l]+q[cols[k]]*U[k][l]);
   }
   if(v==q){rows.push_back(q);change.push_back(w);split.push_back({i,j,t});}
  }
  int s=split.size();check(s<=2&&rankm(rows)==s,"unexpected split");
  counts[s]++;if(!s)return;
  for(int i=0;i<3;i++){
   rows.push_back(A[i]);
   if(rankm(rows)<int(rows.size()))rows.pop_back();
   else {V v{};v[i]=1;change.push_back(v);}
  }
  // For q' = change*q take b' = (change^-1)^t b. Pass the unchosen
  // factor of each split q' to its companion before taking a determinant.
  int d;Mat back=inverse(change,3,d);
  Atom base;
  for(int k=0;k<3;k++){
   base[2*k]=form(rows[k],2);
   for(int i=0;i<3;i++)axpy(base[2*k+1],B[i],back[i][k]);
  }
  for(int mask=0;mask<(1<<s);mask++){
   Atom a=base;
   for(int k=0;k<s;k++){
    auto [i,j,t]=split[k];if(mask>>k&1)t=13-t;
    a[2*k]={{u(i),1},{u(j),t}};
    a[2*k+1]=mul(base[2*k+1],{{u(i),1},{u(j),13-t}});
   }
   append(a);
  }
 }
 // Pair the first unused cube with each other unused cube at every phase.
 void rec(int mask,Mat& a,vector<Poly>& b){
  if(!mask){visit(a,b);return;}
  int i=countr_zero((unsigned)mask);
  for(int j=i+1;j<6;j++)if(mask>>j&1)for(int t=1;t<13;t++)if(mod(t*t*t)==1){
   V w{},r{};
   for(int k=0;k<6;k++)w[k]=mod(L[i][k]+t*L[j][k]),r[k]=mod(t*L[j][k]);
   auto x=form(L[i],2),y=form(r,2);
   Poly p=mul(x,x);axpy(p,mul(x,y),-1);axpy(p,mul(y,y),1);
   a.push_back(w);b.push_back(p);rec(mask^(1<<i)^(1<<j),a,b);b.pop_back();a.pop_back();
  }
 }
 void run(Poly p,int det){
  Mat a;vector<Poly>b;rec(63,a,b);
  cerr<<"planes "<<planes<<" counts "<<counts[0]<<" "<<counts[1]<<" "<<counts[2]<<" basis "<<piv.size()<<"\n";
  cout<<"\"planes_by_splits\":["<<counts[0]<<","<<counts[1]<<","<<counts[2]<<"],\"character_rank\":"<<piv.size()<<",";
  // J_x(Ez) = J_z(z)/det(E). The desired equation is in x.
  Poly sol;p=scale(ring.normal(p),det);
  while(!p.empty()){
   auto [m,c]=*p.rbegin();
   check(piv.count(m),"target outside span");
   auto &[r,t]=piv[m];axpy(p,r,-c);axpy(sol,t,c);
  }
  cout<<"\"atoms\":[";bool flag=false;
  for(auto [id,c]:sol){
   if(flag)cout<<",";flag=true;
   cout<<"{\"basis_index\":"<<id<<",\"weight\":"<<(c>6?c-13:c)<<",\"entries\":[";
   for(int j=0;j<6;j++){if(j)cout<<",";printpoly(atoms[id][j]);}
   cout<<"]}";
  }
  cout<<"]}\n";
 }
};
int main(){
 try {
  auto F=readform(6),P=readform(12);string tail;check(!(cin>>tail),"extra input");
  cout<<"{";
  Mat E=reflections(F);int det;auto back=inverse(E,6,det);
  F=compose(F,E);P=compose(P,E);
  Mat L=decompose(F);
  cout<<"\"E\":";printmat(E);cout<<",\"inverse_E\":";printmat(back);
  cout<<",\"det_E\":"<<det<<",\"cubic_rows\":";printmat(L);cout<<",";
  Ring ring(F);
  Search search{F,ring,L,{}, {}};
  search.run(P,det);
 }catch(const exception& e){cerr<<e.what()<<"\n";return 1;}
}
