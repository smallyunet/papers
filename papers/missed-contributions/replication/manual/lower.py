from fractions import Fraction as F
from manual_rule import TABLE
def witness(E,L,card=False,last=F(1,100000)):
    # force target residual capacities by specifying actual deficit d, reconstruct prices in order
    if card:
        rs=[3725,2900,2475,2125,1775,1425,1100,750,350,0]
        signs=[1,0,1,1,1,1,1,1,-1]
    elif L==25:
        rs=[3825,3125,2700,2375,2075,1650,1175,800,475,0]
        signs=[1,1,0,1,1,-1,-1,1,1]
    else:
        rs=[3375,2625,2250,2000,1750,1375,1000,750,500,0]
        signs=[1,0,1,1,1,-1,-1,1,1]
    q=[F(1),F(10,11)];s=4500-E
    g=18000-1875*sum(q);c=14250+E
    for t,(r,side) in enumerate(zip(rs,signs+[0]),3):
        u,k= (0,F(9,20)) if t<=4 else (F(1,10),F(1,2)) if t<=7 else (F(1,5),1) if t==8 else (F(1,3),3)
        d=((1-u)*s-r+side*(F(L,2)-F(1,100000)))/k if t<12 else last
        if t==4 and L==125:d=F('1763.8888')
        if t==5 and L==25:d=F('237.50001')
        if card and t<12:
            u,v,k,delta=TABLE[t-3]
            d=((v-u)*s-v*(r+delta)+side*v*(F(L,2)-F(1,100000)))/k
            if t==4:d=F('1703.094')
        qi=g/(c+d);q.append(qi)
        x=1875+r-s
        c-=x;g-=qi*x;s=r
    return q
def check(E,L,card):
    # Verification at endpoints. The dependence on E is fractional-linear, see proof.
    q=witness(E,L,card)
    assert q[0]==1 and all(10*x<=11*y and 9*y<=10*x for x,y in zip(q,q[1:]))
    y=[1875]*12
    if L==25:y[1:4]=[0,1125,0]
    else:y[1:4]=[1125,0,0]
    surplus=sum(t*p for t,p in zip(y,q))-18000
    assert surplus>=0
    g=F(18000);c=18000+E;rs=[]
    for t,p in enumerate(q,1):
        s=(13-t)*1875-c
        if t<=2:r=s
        elif t==12:r=0
        else:
            d=g/p-c
            if card:u,v,k,j=TABLE[t-3]
            else:u,v,k,j=(0,20,9,0) if t<=4 else (1,10,5,0) if t<=7 else (1,5,5,0) if t==8 else (1,3,9,0)
            target=s-(u*s+k*d)/v-j
            r=L*round(target/L)
            assert abs(r-target)<F(L,2) and abs(r-target)<abs(s-target)
            rs.append(r)
        assert max(0,s-1875)<=r<=min(s,(12-t)*1875)
        x=1875+r-s
        c-=x;g-=x*p
        assert g>0
    assert c==0 and g/q[-1]==F(1,100000)
    print('card',card,'lot',L,'extra',E,'offline surplus',float(surplus),'end gap',g/q[-1])
    return rs

if __name__=='__main__':
    import csv
    with open('adversarial.csv','w') as f:
        out=csv.writer(f)
        out.writerow(['card','lot','extra','month','q_exact','price_index'])
        for L,card,e in [(25,True,'329.375'),(25,False,'348.0098'),(125,False,'361.6123')]:
            limit=F(e)
            assert check(F(0),L,card)==check(limit,L,card)
            for E in (limit,F(330) if limit>330 else F(329)):
                for i,q in enumerate(witness(E,L,card),1):
                    out.writerow([card,L,str(E),i,str(q),float(100/q)])
    # Two new paths at the common historical budget, with a visible final miss.
    from manual_rule import sim
    with open('extra_stress.csv','w') as f:
        out=csv.writer(f)
        out.writerow(['lot','month','q_exact','price_index','target_miss'])
        for L,miss in [(25,10),(125,20)]:
            q=witness(F(330),L,False,F(miss))
            v=sorted(q)
            assert sum(v[3:])+F(3,5)*v[2]>=F(48,5)
            assert all(10*x<=11*y and 9*y<=10*x for x,y in zip(q,q[1:]))
            prices=[float(1/x) for x in q]
            g,c=sim(prices,330,18000,L)
            assert abs(g*prices[-1]-miss)<1e-6
            print('extra path',L,'at 330, final market-value deficit',miss)
            for i,x in enumerate(q,1):out.writerow([L,i,str(x),float(100/x),miss])
