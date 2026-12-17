"""Rebuild the retrospective tables from de-identified group-week summaries.
Run python -B state_summary.py with NumPy and pandas installed.
"""
from pathlib import Path
import numpy as np, pandas as pd
from state_check import reference,test
root=Path(__file__).resolve().parent
test()
df=pd.read_csv(root/'state_week.csv')
assert len(df)==676 and df.groupby(['group','week','share','rule']).size().eq(1).all()
raw={**reference('new'),**reference('earlier')}
for t in df.itertuples():
    rec=raw[t.group,t.week]; mode='lo' if t.share==.05 else 'hi'
    assert abs(float(rec[mode+'U'+t.rule])-t.held)<1e-6
    assert abs(float(rec[mode+t.rule])-t.gain)<1e-6
    assert abs(t.held-(t.direct-t.opportunity))<1e-7
    assert abs(t.held+t.reset-t.gain)<1e-7
    assert t.changes+1e-7>=t.high_changes>=-1e-7
df['other_net']=df.held-df.high_net
df['other_changes']=df.changes-df.high_changes
panels=[]
contrasts=[]
for names in ['DF','D','F','A','B','M','X','E','R','C','Y']:
    data=df[df.group.isin(list(names))].copy()
    means=data.groupby(['share','rule']).mean(numeric_only=True)
    means['per100']=100*means.held/means.changes
    means['series']=names
    panels.append(means.reset_index())
    sch=data.pivot(index=['week','group'],columns=['share','rule'],values=['high_net','held','gain','changes','high_changes','alt_count','alt_held'])
    def pair(c):
        return np.array([sch[c,p,'P']-sch[c,p,'S'] for p in [.05,.15]])
    def delta(t):return t[0]-t[1]
    hn=pair('high_net');b=pair('held'); full=pair('gain'); reset=full-b
    t=pair('changes'); h=pair('high_changes')
    alt=pair('alt_held')
    cert=np.array([sch['held',p,'P']-sch['gain',p,'S'] for p in [.05,.15]])
    count=pair('alt_count')
    frame=pd.DataFrame(dict(C05=t[0],C15=t[1],dC=delta(t),dHC=delta(h),highNet05=hn[0],highNet15=hn[1],dHighNet=delta(hn),dOtherNet=delta(b-hn),
        B05=b[0],B15=b[1],dB=delta(b),dReset=delta(reset),dFull=delta(full),
        altB05=alt[0],altB15=alt[1],dAltB=delta(alt),dAltC=delta(count),
        benchmark05=cert[0],benchmark15=cert[1]),index=sch.index).groupby(level=0).mean()
    n=len(frame)
    for L in (4,2,6):
        rng=np.random.default_rng(20261215)
        ii=(rng.integers(0,n,(30000,(n+L-1)//L,1))+np.arange(L))%n
        ii=ii.reshape(len(ii),-1)[:,:n]
        weights=np.zeros((len(ii),n))
        np.add.at(weights,(np.arange(len(ii))[:,None],ii),1/n)
        sim=weights@frame.to_numpy()
        ci=np.quantile(sim,[.025,.975],axis=0)
        for j,c in enumerate(frame.columns):
            contrasts.append([names,n,L,c,frame[c].mean(),*ci[:,j],int((frame[c]>0).sum())])
arms=pd.concat(panels)
cs=pd.DataFrame(contrasts,columns='series weeks block metric estimate lower upper positive'.split())
cs.to_csv(root/'state_intervals.csv',float_format='%.10f',index=False)
arms.to_csv(root/'state_means.csv',float_format='%.10f',index=False)
print(arms.query("series in ['C','DF']")[['series','share','rule','changes','high_changes','alt_count','held','gain','per100']].round(4).to_string(index=False))
print(cs.query("series in ['DF','C'] and block==4").round(4).to_string(index=False))
print(cs.query("block==4 and metric in ['dB','dFull','dAltB','dC','dAltC']").pivot(index='series',columns='metric',values='estimate').round(4))
