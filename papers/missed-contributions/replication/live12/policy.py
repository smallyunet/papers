"""Causal 12-payment policy, with a conservative conversion grid and continuous money."""
import ctypes as c
from pathlib import Path
from math import floor
from fractions import Fraction

lib=c.CDLL(str(Path(__file__).with_name('engine.so')))
lib.configure.argtypes=[c.c_int]*4
lib.configure.restype=None
lib.query.argtypes=[c.c_int,c.POINTER(c.c_int),c.POINTER(c.c_int)]
lib.query.restype=c.c_int
settings=None

def configure(grid,base,cap,par):
    global settings
    ratio=Fraction(str(base))/Fraction(str(cap))
    if not (9<=ratio<=12 and ratio.denominator<=10000 and 1<=grid<=200):raise ValueError('base/cap must be 9..12, denominator <=10000, grid 1..200')
    key=(grid,ratio,par)
    if settings!=key:
        lib.configure(grid,ratio.numerator,ratio.denominator,int(par))
        settings=key

def query(xs):
    out=(c.c_int*2050)()
    n=lib.query(len(xs),(c.c_int*len(xs))(*xs),out)
    return n,[(out[2*i],out[2*i+1]) for i in range(n)]

def root(grid=125,base=18000,cap=1875):
    configure(grid,base,cap,True)
    status,f=query([grid])
    assert status>0
    s=min(Fraction(z,p*100000) for p,z in f if p)
    return float((12-s)*cap-base),str(s)

if __name__=='__main__': print(root())

def clip(x,lo,hi):
    return min(hi,max(lo,x))

def order(xs,price,remaining,slack,front=False):
    """All arguments except the scaled conversion price are state BEFORE the purchase,
    xs includes today's observed quote cell. Returns spend in units of one cap."""
    status,f=query(xs)
    if status<=0:return None, {0:'covered',-1:'empty',-2:'range'}[status]
    horizon=12-len(xs)
    save=horizon+1-remaining
    lo=max(0.,save-horizon); hi=min(1.,save)
    # After today's purchase the outstanding skip quantity is save-y.
    # A right derivative of F at today's price minimizes price*y+f(save-y).
    i=next(i for i,(p,z) in enumerate(f) if p>price)
    p,z=f[i];r,w=f[i-1]
    slope=(z-w)/((p-r)*100000)
    y=clip(save-slope,lo,hi)
    if front:
        # smallest skip subject to every supporting inequality
        left,right=lo,hi
        for p,z in f:
            a=p-price
            b=p*save-z/100000+slack
            if a>1e-10:left=max(left,b/a)
            elif a< -1e-10:right=min(right,b/a)
            elif b>1e-8:right=-1
        if left<=right+1e-10:y=clip(left,lo,hi)
    return 1-y,'dp'

class Recovery:
    """One ledger for one interruption. next() consumes one new relative price only.
    base is the fixed hindsight filter. cash includes the extra available funds."""
    def __init__(self,gap,base=18000,cap=1875,cash=18330,grid=None,front=False):
        if not (gap>0 and cap>0 and base>0 and cash>=0):raise ValueError('positive gap, cap, base and nonnegative cash required')
        if grid is None:grid=125 if gap==base else 36
        self.scale=grid*base/gap
        self.amount=gap
        self.base=base
        self.cap=cap
        self.left=cash
        self.grid=grid
        self.par=gap==base
        self.front=front
        self.gap=gap
        self.prev=1.
        self.xs=[]
        self.lock=None
        self.month=0
        self.skipped=0.
    def next(self,price):
        """price = total-return price index divided by first recovery quote."""
        if self.month>=12 or not (0<price<float('inf')) or (self.month==0 and price!=1):
            raise ValueError('need 12 positive quotes beginning at one')
        t=self.month;self.month+=1
        q=self.scale/price
        if not (.9-1e-12<=price/self.prev<=1.1+1e-12):
            if self.lock!='covered':self.lock='break'
        self.prev=price
        if self.gap<=1e-7:return 0.,'done'
        if self.left<=1e-7:return 0.,'spent'
        R=min(12-t,self.left/self.cap)
        if not self.lock:
            x=floor(q+1e-10)
            if t:
                prev=self.xs[-1]
                x=clip(x,prev*10//11,((prev+1-int(self.par and t==1))*10+8)//9-1)
            if not (1<=x<1023 and x-1e-7<=q<=x+1+1e-7):self.lock='range'
            else:self.xs.append(x)
        action=None
        if not self.lock and not(t==0 and self.par) and R<12-t-1e-10:
            configure(self.grid,self.base,self.cap,self.par)
            # Charge only actual forgone units. The terminal credit can come from L,
            # so past price rounding surplus is not a spendable reserve.
            slack=self.skipped
            action,mode=order(self.xs,q,R,slack,self.front)
            if action is None:self.lock=mode
        if action is None:
            mode=self.lock or 'first'
            if mode in ('empty','break','range'):
                action=1. if self.left>=self.gap*price else max(0.,R-(11-t))
            else:action=1.
        paid=min(self.left,self.cap,self.gap*price,self.cap*max(0.,action))
        self.skipped+=q*(1-paid/self.cap)
        self.left-=paid
        self.gap=max(0.,self.gap-paid/price)
        return paid,mode
