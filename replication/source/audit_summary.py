"""Exploratory pointwise uncertainty, paired calendar weeks, no multiplicity correction."""
from pathlib import Path
import numpy as np,pandas as pd
folder=Path(__file__).resolve().parent
a=pd.read_csv(folder/'weekly_audit.csv')
rows=[]
for name in ['DF','C','D','F']:
 for basis in ['joint','onlyO']:
    d=a[(a.basis==basis)&a.group.isin(list(name))]
    d=d.groupby(['week','arm']).mean(numeric_only=True).unstack()
    for index,(lo,hi) in enumerate([('low','high'),('left','right'),('q25','q75'),('min','max')]):
        if basis=='onlyO' and index>0:continue
        cols={}
        for p in ['A','outside','inside']:
            x=d[p+'H']
            cols[p+'1']=x[lo];cols[p+'2']=x[hi]
            cols[p+'D']=x[lo]-x[hi]
        cols['onHigh']=cols['AD']-cols['outsideD']
        cols['onRest']=cols['AD']-cols['insideD']
        cols['cross']=cols['AD']-cols['outsideD']-cols['insideD']
        mat=pd.DataFrame(cols)
        n=len(mat)
        for block in (4,2,6):
            rng=np.random.default_rng(20261215)
            idx=(rng.integers(0,n,(30000,(n+block-1)//block,1))+np.arange(block))%n
            idx=idx.reshape(30000,-1)[:,:n]
            weights=np.zeros((30000,n))
            np.add.at(weights,(np.arange(30000)[:,None],idx),1/n)
            boot=weights@mat.to_numpy()
            loq,hiq=np.quantile(boot,[.025,.975],axis=0)
            for j,c in enumerate(mat.columns):
                y=mat[c].to_numpy()
                rows.append((name,basis,lo,hi,d['p'][lo].mean(),d['p'][hi].mean(),block,c,n,y.mean(),loq[j],hiq[j],(y>0).sum(),min((y.sum()-y)/(len(y)-1)),max((y.sum()-y)/(len(y)-1))))
out=pd.DataFrame(rows,columns='sample basis start end p1 p2 block metric n mean l u positive leave1min leave1max'.split())
out.to_csv(folder/'audit_summary.csv',index=False,float_format='%.9f')
out=out[out['sample'].isin(['DF','C']) & out.block.eq(4)]
print(out.pivot(index=['sample','basis','start'],columns='metric',values='mean')[['A1','A2','AD','outsideD','insideD','onHigh','cross']].round(4).to_string())
print(out[out.metric.eq('AD')][['sample','basis','start','mean','l','u','positive','leave1min','leave1max']].round(4).to_string(index=False))
x=a.query("basis=='joint'").copy();x['group']=x.group.replace({'D':'DF','F':'DF'})
grid=x.groupby(['group','arm'])[['p','AH','insideH','outsideH']].mean().sort_values(['group','p']);grid.to_csv(folder/'grid.csv',float_format='%.9f')
print(grid.round(3))
