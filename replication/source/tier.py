"""Exact finite-state calculation for the separated upper tier in S14. Standard library."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import csv
def optimal(level,count,k):
    # All probabilities are multiples of 1/200, all arrival masses multiples of 1/40.
    assert sum(count)==40 and len(count)==len(level)
    v=[0]*(k+1)
    scale=1
    for _ in range(10*k):
        w=[0]
        for i in range(1,k+1):
            w.append(sum(c*max(v[i],v[i-1]+x*scale) for x,c in zip(level,count)))
        v=w;scale*=40
    return F(v[-1],200*scale)
def bound(p,k,split):
    n=10*k
    pr=[comb(n,j)*p**j*(1-p)**(n-j) for j in range(n+1)]
    assert sum(pr)==1
    shortage=sum(prob*max(k-j,0) for j,prob in enumerate(pr))
    exchanges=sum(prob*min(k,max(j-k,0)) for j,prob in enumerate(pr))
    assert F(0)<=shortage+exchanges<=k
    return shortage,exchanges,F(15,200)*shortage+F(2*split,200)*exchanges
def calc():
    rows=[]
    for split in (0,6):
        for num in [2,6]:
            p=F(num,40)
            gains=[]
            for k in (1,20):
                v=optimal([1,10,30],[24-num,16,num],k)
                a=optimal([1,4,16,30-split,30+split],[24-num,8,8,num//2,num//2],k)
                shortage,exchanges,cap=bound(p,k,split)
                assert 0<=a-v<=cap
                gains.append((a-v)*F(1000,k))
            h=gains[1]-gains[0]
            rows.append([float(split/200),float(p),*map(float,gains),float(h),float(shortage),float(exchanges),float(cap*50)])
    assert rows[0][4]>0>rows[1][4] and rows[3][4]>rows[2][4]>0
    return rows
if __name__=='__main__':
    rs=calc()
    with (Path(__file__).resolve().parent/'tier.csv').open('w',encoding='utf-8',newline='') as h:
        w=csv.writer(h);w.writerow('half_range share short pooled H shortfall exchanges ceiling'.split());w.writerows(rs)
    for line in rs:print(*[round(v,5) for v in line])
