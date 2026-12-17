"""Check model examples and archived summary statistics without visit-level data."""
import math,csv,io,zipfile,sys,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
base=Path(__file__).resolve().parent
def value(k,profile):
    z=np.zeros(k+1)
    for _ in range(10*k):
        before=z.copy()
        for i in range(1,k+1):
            z[i]=sum(q*max(before[i],p+before[i-1]) for p,q in profile)
    return z[k]*1000/k
def check_model():
    hs=[]
    for dx in [0.,.03]:
        for p in [.05,.15]:
            g=[]
            for k in [1,20]:
                v0=value(k,[(.005,.60-p),(.05,.4),(.15,p)])
                v1=value(k,[(.005,.60-p),(.02,.2),(.08,.2),(.15-dx,p/2),(.15+dx,p/2)])
                n=10*k
                upper=sum(math.comb(n,j)*p**j*(1-p)**(n-j)*(.075*max(0,k-j)+2*dx*min(k,max(j-k,0))) for j in range(n+1))*10000/n
                assert -1e-9<=v1-v0<=upper+1.e-8
                g.append(v1-v0)
            hs.append(g[1]-g[0])
    np.testing.assert_allclose(hs,[3.4617462293,-2.1154378634,3.4630417471,8.8936565799],rtol=0,atol=1e-7)
    print('S21 independent values',hs)
def check_tables():
    t=pd.read_csv(base/'audit_summary.csv')
    w=pd.read_csv(base/'weekly_audit.csv')
    c=pd.read_csv(base/'cluster_check.csv')
    s=pd.read_csv(base/'score_check.csv')
    assert len(w)==51*19 and len(s)==51 and s.separated_A.sum()==s.separated_O.sum()==0
    assert np.allclose(w.AP-w.AS,w.AH)
    assert np.allclose(w.outsideP-w.outsideS,w.outsideH)
    assert np.allclose(w.insideP-w.insideS,w.insideH)
    z=t.query("basis=='joint' and block==4 and metric=='AD'").set_index(['sample','start'])
    for g,k,mu in [('DF','low',4.395097),('C','low',-1.355447),('DF','left',.785692),('C','left',.103416),('DF','q25',.745667),('C','q25',.081676)]:
        assert abs(z.loc[(g,k),'mean']-mu)<1e-6
        assert abs(c[(c.series==g)&(c.contrast==k)].iloc[0].estimate-mu)<1e-6
    assert z.loc[('DF','left'),'positive']==20 and z.loc[('C','left'),'positive']==6
    assert z.loc[('C','left'),'l']<0<z.loc[('C','left'),'u']
    print('Summary and clustering values checked.')
if __name__=='__main__':
    check_model()
    subprocess.run([sys.executable,'-B',str(base/'audit_summary.py')],stdout=subprocess.DEVNULL,check=True)
    check_tables()
