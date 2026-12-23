// Standalone exact outer enclosure of all 11 continuous returns. No optimizer.
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <vector>
#include <map>
#include <tuple>
#include <cstdlib>
using namespace std;
using I=long long; using Z=__int128_t;
constexpr I unit=100000, B=1875*unit;
I fl(Z x,I y){assert(y>0);return (I)(x/y)-(x%y<0);}
I ce(Z x,I y){return -fl(-x,y);}
struct P{I d,h;bool operator<(P b)const{return d==b.d?h<b.h:d<b.d;}};
using V=vector<P>;
void hull(V&v){
    sort(v.begin(),v.end());
    int n=0;
    for(P p:v){
        // d and h bounded by 12 full payments and 12 monthly price changes.
        assert(abs(p.d)<100000*unit&&abs(p.h)<100000*unit);
        if(n&&v[n-1].d==p.d)continue;
        while(n>=2){
            P a=v[n-2],b=v[n-1];
            if(Z(p.h-b.h)*(b.d-a.d)>Z(b.h-a.h)*(p.d-b.d))break;
            n--;
        }
        v[n++]=p;
    }
    v.resize(n);
}
P cut(P x,P y,I d){
    assert(x.d<=d&&d<=y.d&&x.d<y.d);
    return {d,x.h+fl(Z(y.h-x.h)*(d-x.d),y.d-x.d)};
}
struct Row{I u,v,k,delta;}; // desired reduction = (u*S+k*d)/v + delta dollars
Row rule(int t,int id){
    if(id==1 && t>=3 && t<=11){
        const Row table[]={{0,100,48,25},{100,1000,375,-175},{150,1000,395,-125},
            {150,1000,425,-25},{175,1000,700,-25},{225,1000,1000,-50},
            {375,1000,2000,-250},{350,1000,5500,-65},{325,1000,3250,150}};
        return table[t-3];
    }
    if(t<=4)return {0,20,9,0};
    if(t<=7)return {1,10,5,0};
    if(t==8)return {1,5,5,0};
    return {1,3,9,0};
}
using Key=tuple<I,int,int,int,int>; // remaining reduction S, offline zeros used, partial used, d bin, optional history tag
I check(I extra,int lot,int bins,int id,bool verbose){
    using Map=map<Key,V>;
    Map current,next;
    current[{4500*unit-extra,0,0,0,0}]={{-extra,18000*unit}};
    for(int t=1;t<=12;t++){
        int n=12-t;
        auto [u,v,k,delta]=rule(t,id);
        assert(v>0&&k>0);
        I step=(B*(15*n*n+50))/(100*bins);
        auto bin=[&](I d){return n?clamp((int)fl(d,step)+bins/2,0,bins-1):int(d>=0);};
        for(auto &[key,src]:current){
            auto [s,j,l,z,srcprev]=key;
            // all multiples in [max(0,s-B),min(s,nB)], also allow unchanged s
            I low=max(0LL,s-B),high=min(s,n*B);
            vector<I> values;
            for(I a=ce(low,lot*unit)*lot*unit;a<=high;a+=lot*unit)values.push_back(a);
            if(high==s&&(values.empty()||values.back()!=s))values.push_back(s);
            if(t<=2)values={s};
            assert(!values.empty());
            for(int i=0;i<(int)values.size();i++){
                I r=values[i],C=n*B-r;
                assert(low<=r && r<=high);
                // Both decisions are checked on ties. Expand the d-domain outwards.
                I center=2*((v-u)*s-v*delta*unit)-v*r;
                I lo=i+1==(int)values.size()?src.front().d:fl(center-v*values[i+1],2*k);
                I hi=i==0?src.back().d:ce(center-v*values[i-1],2*k);
                if(src.back().d<lo||src.front().d>hi)continue;
                V part;
                for(int h=0;h<(int)src.size();h++){
                    P p=src[h];
                    if(lo<=p.d&&p.d<=hi)part.push_back(p);
                    if(h)for(I d:{lo,hi})if(src[h-1].d<d&&d<p.d)part.push_back(cut(src[h-1],p,d));
                }
                assert(!part.empty());
                for(int b=0;b<3;b++){
                    int jj=j+(b==0), ll=l+(b==1);
                    if(jj>2||ll>1||3-jj-ll>n)continue;
                    I y=b==0?0:(b==1?1125*unit:B);
                    V poly;
                    for(auto p:part)for(I factor:{9,11}){
                        // Price factor 0.9..1.1; the final positive rescaling is immaterial.
                        I d=factor*(p.d+C)-10*C,h=fl(factor*(p.h-y),10);
                        poly.push_back({fl(d,10),h});
                        if(d%10)poly.push_back({ce(d,10),h});
                    }
                    hull(poly);
                    int tag=(t==4&&jj==2&&ll==1&&r<=3200*unit&&r>=2550*unit)?s/unit:0;
                    for(int h=0;h<(int)poly.size();h++){
                        P p=poly[h];int g=bin(p.d);
                        next[{r,jj,ll,g,tag}].push_back(p);
                        if(h){
                            P prev=poly[h-1];
                            for(int a=bin(prev.d)+1;a<=g;a++){
                                P mid=cut(prev,p,n?(a-bins/2)*step:0);
                                next[{r,jj,ll,a,tag}].push_back(mid);
                                next[{r,jj,ll,a-1,tag}].push_back(mid);
                            }
                        }
                    }
                }
            }
        }
        current.swap(next);next.clear();
        int count=0;
        for(auto &[key,points]:current){hull(points);count+=points.size();}
        if(verbose)printf("month %2d   groups %6zu  vertices %7d\n",t,current.size(),count);
    }
    I margin=100000*unit;
    for(auto p:current.at({0,2,1,1,0}))margin=min(margin,p.h);
    printf("id=%d extra=%lld/100000 lot=%d bins=%d final h lower bound %lld/100000 %s\n",id,extra,lot,bins,margin,margin>0?"CERTIFIED":"inconclusive");
    return margin;
}
int main(int argc,char**argv){
    assert(argc==5);
    I e=atoll(argv[1]);int L=atoi(argv[2]),bins=atoi(argv[3]),id=atoi(argv[4]);
    assert((id==0||id==1)&&e>=0&&e<=4500*unit&&L>0&&1875%L==0&&2<=bins&&bins<=10000);
    return check(e,L,bins,id,true)>0?0:1;
}
