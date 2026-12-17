"""Independent arithmetic audit of paper estimates, conditional on supplied aggregate inputs.
Run from an unpacked Data S1 folder via python independent_stats.py [path_to_Data_S1].
Requires numpy and pandas. Does not import the original estimation programs.
"""
import numpy as np, pandas as pd, sys, math
from pathlib import Path
from zipfile import ZipFile
from statistics import NormalDist
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
def read(z, name):
    with ZipFile(ROOT/'source'/(z+'.zip')) as src, src.open(name) as f:return pd.read_csv(f)
def top(name):return pd.read_csv(ROOT/'source'/(name+'.csv'))
def check(x,y,eps=2e-7):
    np.testing.assert_allclose(x,y,rtol=0,atol=eps)
def published(x,y,d=3):
    check(np.round(x,d),y,1e-9)
def ci(x, L=4, m=1, timing=False):
    x=np.asarray(x)
    seed, draws = (12142026+L,20000) if timing else (20261215,30000)
    n=len(x)
    starts=np.random.default_rng(seed).integers(0,n,(draws,math.ceil(n/L)))
    ix=(starts.repeat(L,axis=1)[:,:n]+np.arange(n)%L)%n
    return np.quantile(x[ix].mean(axis=1),[.025/m,1-.025/m],axis=0)
def quota(name):return read('quota',name+'.csv')
def composition(name):return read('composition','results/'+name+'.csv')
if not __debug__:raise RuntimeError('Use Python without optimization')
q=quota('review/all_weeks').query('rate == 10').copy()
assert len(q)==129 and q[['series','week']].drop_duplicates().shape[0]==129
assert ((q.N-q.n)==798).all()
for prefix in ['','full','exp','first']:
    for b in 'SCP':check(q[prefix+'A'+b]-q[prefix+'O'+b],q[prefix+'G'+b])
    check(q[prefix+'GP']-q[prefix+'GS'],q[prefix+'H'])
    check(q[prefix+'GC']-q[prefix+'GS'],q[prefix+'carry'])
    check(q[prefix+'GP']-q[prefix+'GC'],q[prefix+'early'])
q['pool']=q.fullOP-q.fullOS
q['joint']=q.fullAP-q.fullOS
f=q[q.series.isin(list('ECRM'))]
assert len(f)==53 and f.N.sum()==4303096 and sum(f.fullH>0)==50 and sum(f['carry']>f['early'])==49
y=q[q.series=='Y'];assert len(y)==16 and y.N.sum()==5926904 and sum(y.fullH>0)==16
a=f.groupby('series').mean(numeric_only=True).mean()
published([a.pool,a.joint,a.fullGS,a.fullGP,a.fullH],[32.368,35.653,.709,3.285,2.576])
published([a.pool/a.joint*100,a.fullGP/a.fullGS],[90.79,4.63],2)
published([y.joint.mean(),y.fullGP.mean()],[19.566,18.547])
published(y.fullGP.mean()/y.joint.mean()*100,94.8,1)
e=f[f.series=='E'].mean(numeric_only=True)
published([e.AP-e.AC,e.OP-e.OC,e.early],[4.620,4.686,-.065])
print('PASS Full weeks by source, visit counts, timing and main ratios',a.pool/a.joint,a.fullGP/a.fullGS)
ab=q[q.series.isin(['A','B'])]
assert ab.N.sum()==1954458 and ab.n.sum()==1922538 and ab.groupby('week').size().eq(2).all()
abm=ab.groupby('week').mean(numeric_only=True)
am=abm.mean()
published(ab.groupby('series').fullH.mean(),[3.438,2.910])
published([am.fullH,am.H,am.GS,am.GC,am.GP,am['carry'],am.early],[3.174,3.201,.521,3.154,3.722,2.633,.568])
published([am.AC-am.AS,am.OC-am.OS,am.AP-am.AC,am.OP-am.OC],[53.888,51.255,6.833,6.265])
published(am['carry']/am.H*100,82.3,1)
published(ci(abm[['fullH','carry','early']],timing=True),[[2.522,2.137,.353],[3.772,3.052,.853]])
print('PASS Calendar-paired circular 4-week blocks and policy-specific contributions')
h=top('horizon/replay')
assert len(h)==1200 and (h.groupby(['rate','L','week']).size()==2).all()
for b in 'SCP':check(h['G'+b],h['A'+b]-h['O'+b])
check(h.H,h.GP-h.GS)
check(h.early,h.GP-h.GC);check(h['carry'],h.GC-h.GS)
r=h.query('rate==10 and L==20')
published([r.H.mean(),r.early.mean()],[.329,-.195])
for name,frame in h.groupby(['rate','L']):
    out=frame.groupby('week')[['H','early']].mean()
    assert out.shape==(20,2)
    bounds=ci(out,timing=True);assert np.all(bounds[0]<=bounds[1])
sw=quota('review/switch').query("rule=='influence' and gate=='only'")
assert len(sw)==32
extension=sw.groupby('week').mean(numeric_only=True)
ds,dp=extension.AS-extension.S,extension.AP-extension.P
published([ds.mean(),dp.mean(),(dp-ds).mean()],[.278,2.493,2.215])
published(ci(dp-ds,timing=True),[1.549,2.768])
print('PASS Horizon accounting, coverage extension and CI')
cl=quota('review/cluster');norm=NormalDist().inv_cdf(.975)
check(cl.se,np.sqrt(cl.sumsq*cl.groups/(cl.groups-1)))
check(cl.low,cl['mean']-cl.se*norm);check(cl.high,cl['mean']+cl.se*norm)
x=cl.query("support=='full' and key=='item'").iloc[0]
published([x.low,x.high],[.096,6.252]);published(x.top5*100,82.7,1)
cx=cl.query("support=='inside' and metric=='carry'").set_index('key')
published(cx.loc[['user','item'],['low','high']],[[2.222,3.044],[-.046,5.312]])
print('PASS Conditional cluster intervals from archived sums of squares')
months=['EF','CF','MF','MM','MA']
daily=quota('inputs/daily').query('key in @months')
days=np.sort(daily.day.unique())
z=np.random.default_rng(261214).choice([-1,1],(30000,len(days)))
signmat=[];theta=[];sig=[]
for key in months:
    t=daily[daily.key==key]
    for col in ['H','AminusS']:
        mu=10000*t[col].sum()/t.n.sum()
        score=(10000*t[col]-mu*t.n)/t.n.sum()*np.sqrt(len(t)/(len(t)-1))
        v=pd.Series(score.values,index=t.day).reindex(days,fill_value=0).to_numpy()
        se=np.sqrt(np.dot(v,v))
        signmat.append(v/se);theta.append(mu);sig.append(se)
crit=np.quantile(abs(z@np.array(signmat).T).max(1),.95)
check(crit,2.55535885996)
published(np.array(theta)[1::2],[.025,-.386,-1.379,-.056,-.809])
published(theta[1]+np.array([-1,1])*sig[1]*crit,[-.009,.059])
items=quota('inputs/item_variance').set_index(['key','contrast']).loc[pd.MultiIndex.from_product([months,['H','AminusS']])]
hw=NormalDist().inv_cdf(1-.05/20)*items.itemSE.values
check(items.lo,np.asarray(theta)-hw);check(items.hi,np.asarray(theta)+hw)
assert np.all(abs(np.asarray(theta)[::2])<hw[::2])
turn=quota('inputs/turnover')
check(turn.gain,turn.enter*turn.pin-turn.leave*turn.pout)
check(turn.gain,turn.mass*turn.spread+turn['fill'])
el=turn.query("key=='EF' and b==20").set_index('rule')
published(el.loc[['A','F'],'gain'],[8.452,8.427])
perm=quota('inputs/permuted').query("key=='CF'")
assert len(perm)==20 and perm.H.mean()>0
print('PASS Ten jointly calibrated monthly contrasts, turnover and within-day shuffles')
c=composition('new')
assert c.n.sum()==1946830 and c.realblocks.sum()==9715 and c.groupby('week').size().eq(2).all()
assert (c.realblocks==c.n//200).all()
assert c.nestordered.sum()==40 and (c.nestD>0).sum()==34
for case in ['lo','hi']:
    check(c[case+'H'],c[case+'P']-c[case+'S'])
    for b in 'SP':check(c[case+b],c[case+'A'+b]-c[case+'O'+b])
check(c.loH-c.hiH,c.D);check(c.DP-c.DS,c.D);check(c.UD+c.resetD,c.D)
check(c.realbP-c.realbS,c.realbH)
m=c.groupby('week').mean(numeric_only=True)
published(m.hiActual.mean()*100,7.44,2);published(m[['hitrate','otherrate']].mean()*100,[35.0,2.9],1)
published(m[['DP','DS','D','UD','resetD','realbH','nestD']].mean(),[4.593,.198,4.395,4.003,.392,.308,1.376])
published(ci(m[['D','loH','hiH','realbH']],m=4),[[3.141,3.497,.272,.020],[5.668,6.155,.558,.666]])
published(ci(m.realbH,L=2,m=4),[-.045,.679])
published(ci(m.D),[3.406,5.403])
published(ci(m.nestD),[.995,1.745])
cl2=composition('clusters')
check(cl2.lo,cl2.estimate-norm*cl2.se);check(cl2.hi,cl2.estimate+norm*cl2.se)
assert cl2.query("unit=='user'").n.eq(598018).all()
ss=top('score_check')
assert len(ss)==51 and not ss[['separated_O','separated_A']].values.any()
print('PASS D/F simultaneous four-outcome family and nested comparisons')
weekly=top('weekly_audit').query("basis=='joint'")
check(weekly.AP-weekly.AS,weekly.AH)
check(weekly.outsideP-weekly.outsideS,weekly.outsideH)
for groups,arms,expected in [('DF',['low','high'],[4.395,4.341,3.141,5.668]),('DF',['left','right'],[.786,.703,.595,.982]),('C',['low','high'],[-1.355,.700,-1.941,-.779]),('C',['left','right'],[.103,.192,-.027,.223])]:
    t=weekly[weekly.group.isin(list(groups))&weekly.arm.isin(arms)]
    means=t.groupby(['arm','week'])[['AH','outsideH']].mean()
    delta=means.loc[arms[0]]-means.loc[arms[1]]
    if groups=='DF':assert (delta.AH>0).all()
    published([*delta.mean(),*ci(delta.AH,m=4 if groups=='DF' and arms[0]=='low' else 1)],expected)
    published([t.observed.min()*100,t.observed.max()*100],[5.73,8.93] if groups=='DF' else [7.19,8.84],2)
it=top('cluster_check')
check(it.low,it.estimate-norm*it.se);check(it.high,it.estimate+norm*it.se)
published(it.query("series=='DF' and contrast in ('low','left')").top5variance*100,[87.4,86.2],1)
print('PASS Four Figure 4 contrasts and their interval types, plus cluster limits from archived SEs')
print('Checks cover released aggregate records only. Raw processing, refitting, historical exclusions, and item-level influence records are not recreated.')

