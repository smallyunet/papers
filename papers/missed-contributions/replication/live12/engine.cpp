// Conservative savings game, derived from progress/fast.cpp. One instance at a time.
#include <algorithm>
#include <vector>
#include <unordered_map>
#include <cassert>
#include <cstdint>
using namespace std;
constexpr int n=12, P=1024, scale=100000;
bool par; int g,den,K; // reference K/den in monthly caps, 9 <= K/den <= 12
struct State {
 int u,v,w,sum,x;
 State next(int r) const {
    int i=u,j=v,k=min(w,r);
    if(k<j)swap(k,j);
    if(j<i)swap(j,i);
    return {i,j,k,sum+r,r};
 }
 int L() const {
    int m=12*den-K;
    return min(m,den)*u+min(max(m-den,0),den)*v+max(m-2*den,0)*w;
 }
 unsigned long long key()const{return ((((0ULL+sum)*P+x)*P+u)*P+v)*P+w;}
};
struct Point {int p,z;};
struct Curve{
 int k=0; Point v[P+1];
 void push(int p,int z){
    while(k>=2){
       auto l=v[k-2],r=v[k-1];
       if(1LL*(r.z-l.z)*(p-r.p)<1LL*(z-r.z)*(r.p-l.p))break;
       k--;
    }
    v[k++]={p,z};
 }
 int at(int p,int j)const{
    if(v[j].p==p)return v[j].z;
    auto a=v[j-1],b=v[j];
    return a.z+1LL*(p-a.p)*(b.z-a.z)/(b.p-a.p);
 }
 void merge(const Curve &c,int x){
    Curve out;
    int i=0,j=0;
    bool add=true;
    while(i<k || j<c.k){
       int p=min(i<k?v[i].p:P+1,j<c.k?c.v[j].p:P+1);
       if(add && x<=p){p=x;add=false;}
       int z=(i<k && v[i].p==p)?v[i++].z:2000000000;
       if(j<c.k && (c.v[j].p==p || p==x)){
          z=min(z,c.at(p,j)+scale*max(0,p-x));
          if(c.v[j].p==p)j++;
       }
       out.push(p,z);
    }
    k=out.k;copy_n(out.v,k,v);
 }
 void restrict_slope(int remaining){
    if(k<2)return;
    int top=remaining*scale;
    while(k>1 && v[k-1].z-v[k-2].z>top*(v[k-1].p-v[k-2].p))--k;
    auto a=v[k-1];
    if(a.p<P)push(P,a.z+top*(P-a.p));
    assert(v[1].z>=v[0].z);
 }
};
unordered_map<unsigned long long,vector<Point>> cache[n];
int lo(int x){return x*10/11;}
int hi(int x){return ((x+1)*10+8)/9-1;}
int credit(State s){return int(1LL*max(den*s.sum-K*g,s.L())*scale/den);}
bool eligible(State s){return s.sum*den-s.L()>=K*(g-1);}
bool full(State s){return s.sum*den-s.L()>=K*g;}
bool rec(int t,State s,Curve& f){
 f.k=0;
 State low=s,high=s;
 for(int j=t;j<n;j++){
    low=low.next(lo(low.x));high=high.next(hi(high.x-int(j==1 && par)));
 }
 if(!eligible(high))return false;
 if(t==n){f.push(0,credit(s));f.push(P,credit(s));return full(s);}
 if(full(low)){
    f.push(0,credit(low));
    int r=s.x, future[n];
    for(int j=t;j<n;j++)future[j]=r=lo(r);
    int val=f.v[0].z;
    for(int j=n-1;j>=t;j--){
       if(future[j]!=f.v[f.k-1].p)f.push(future[j],val);
       val+=scale*(n-j)*((j==t?P:future[j-1])-future[j]);
    }
    f.push(P,val);return true;
 }
 auto &m=cache[t];auto k=s.key();
 auto it=m.find(k);if(it!=m.end()){f.k=it->second.size();copy_n(it->second.data(),f.k,f.v);return false;}
 for(int r=lo(s.x);r<=hi(s.x-int(t==1 && par));r++){
    Curve c;bool all=rec(t+1,s.next(r),c);
    if(c.k)f.merge(c,r+int(!all));
    if(all)break;
 }
 f.restrict_slope(n-t);
 if(m.size()<6000000)m.emplace(k,vector<Point>(f.v,f.v+f.k));
 return false;
}
extern "C" void configure(int grid,int k,int d,int exact){
 par=exact;g=grid;den=d;K=k;
 assert(den>=1 && den<=10000 && K>=9*den && K<=12*den && g>0);
 for(auto &m:cache){m.clear();m.rehash(0);}
}
// returns -1 if no eligible continuation, 0 if all lower-edge paths suffice,
// otherwise number of vertices. Output pairs p,z. For full suffix pay earliest.
extern "C" int query(int t,const int* xs,int *out){
 State s={P-1,P-1,P-1,0,0};
 for(int i=0;i<t;i++)s=s.next(xs[i]);
 int high=s.x;
 for(int j=t;j<n;j++)high=hi(high);
 if(high>=P-1 || t<1 || t>12 || s.x<1 || s.x>=P-1)return -2;
 Curve f;bool all=rec(t,s,f);
 if(!f.k)return -1;
 for(int i=0;i<f.k;i++){out[i*2]=f.v[i].p;out[i*2+1]=f.v[i].z;}
 return all?0:f.k;
}
