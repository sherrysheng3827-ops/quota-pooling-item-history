"""Ex post diagnostic for the two standardized mixtures. Run with Python and NumPy.
python state_check.py --new path/to/DF/scores --earlier path/to/private_review
No identifiers or individual score files are exported.
"""
from pathlib import Path
import csv,io,zipfile,math,argparse
import numpy as np
root=Path(__file__).resolve().parent
def reference(kind):
    with zipfile.ZipFile(root/'composition.zip') as z:
        data=z.read('results/'+kind+'.csv').decode('utf-8-sig')
    return {(r['group'],r['week']):r for r in csv.DictReader(io.StringIO(data))}
def tails(scores,rewards,high):
    j=np.argsort(scores,kind='stable')
    sv=scores[j]; y=rewards[j]; h=high[j]
    assert h.any() and (~h).any()
    def tail(w):
        return np.r_[np.cumsum(w[::-1])[::-1],0.]
    l=(~h)/(~h).sum(); r=h/h.sum()
    v0=tail(l); v1=tail(r)-v0; y0=tail(l*y); y1=tail(r*y)-y0
    def eval_at(z,p):
        i=np.searchsorted(sv,z,'right')
        return v0[i]+p*v1[i], y0[i]+p*y1[i]
    return eval_at
def schedule(base,k,p):
    t=np.zeros((10*k,k)); val=np.zeros(k+1)
    for row in t:
        row[:]=np.diff(val)
        a,b=base(row,p)
        val[1:]+=b-row*a
    return t
def backward(av,bv):
    # Values under a specified policy on the evaluation law, not new cutoffs.
    k=av.shape[1]; val=np.zeros(k+1); cost=np.zeros_like(av)
    for i in range(len(av)):
        cost[i,:]=np.diff(val)
        val[1:]+=bv[i]-av[i]*cost[i]
    return cost,val[-1]
def analyze(calO,calA,evO,evA,both,k,p):
    z=schedule(calO,k,p); a0,b0=evO(z,p); a1,b1=evA(z,p)
    bothprob=both(z,p)[0]
    diff=a1+a0-2*bothprob
    assert diff.min()>-1e-8
    ha,hb=evA(z,1.); ho,hy=evO(z,1.)
    d,v0=backward(a0,b0); v1=backward(a1,b1)[1]
    full=backward(*evA(schedule(calA,k,p),p))[1]
    mass=np.zeros(k+1); mass[-1]=1
    count=instant=cost=total=high_count=high_net=0.
    high_diff=p*(evO(z,1.)[0]+evA(z,1.)[0]-2*both(z,1.)[0])
    assert high_diff.min()>-1e-8 and (diff-high_diff).min()>-1e-8
    for i in range(10*k-1,-1,-1):
        # State at the beginning of this arrival under A using O's cutoff table.
        count+=mass[1:]@diff[i]
        high_count+=mass[1:]@high_diff[i]
        high_net+=p*(mass[1:]@(hb[i]-hy[i]-d[i]*(ha[i]-ho[i])))
        instant+=mass[1:]@(b1[i]-b0[i])
        cost+=mass[1:]@((a1[i]-a0[i])*d[i])
        total+=mass[1:]@b1[i]
        flow=a1[i]*mass[1:]
        mass[1:]-=flow;mass[:-1]+=flow
    assert abs(mass.sum()-1)<1e-8 and mass.min()>-1e-8
    assert abs(total-v1)<1e-8
    factor=1000/k
    assert abs((instant-cost-(v1-v0))*factor)<1e-7
    # Reverse comparison. O is now the alternative on the A table.
    t=schedule(calA,k,p)
    oa,ob=evO(t,p); aa,ab=evA(t,p)
    reverse=backward(oa,ob)[1]
    rc=oa+aa-2*both(t,p)[0]
    assert rc.min()>-1e-8
    alt_count=backward(oa,rc)[1]
    return dict(changes=count*factor,high_changes=high_count*factor,high_net=high_net*factor,alt_count=alt_count*factor,
                alt_held=(full-reverse)*factor,direct=instant*factor,opportunity=cost*factor,
                held=(v1-v0)*factor,reset=(full-v1)*factor,gain=(full-v0)*factor)
def run(files,kind):
    ref=reference(kind)
    for j,((group,week),r) in enumerate(sorted(ref.items())):
        if j%20==0:print(kind,j,group,week,flush=True)
        with np.load(files/(group+'_'+week+'.npz'),allow_pickle=False) as raw:
            c=raw['sc'][:,:2].copy(); x=raw['xx'][:,:2].copy(); y=raw['y'].astype(float)
        assert len(y)==int(r['n']) and np.isfinite(x).all() and np.isfinite(c).all()
        cut=np.quantile(c,.90,axis=0);h=(c>cut).all(axis=1); a=(x>cut).all(axis=1)
        funcs=[tails(c[:,j],c[:,j],h) for j in (0,1)]+[tails(x[:,j],y,a) for j in (0,1)]+[tails(x.min(1),y,a)]
        for arm,p in [('lo',.05),('hi',.15)]:
            for s,k in [('S',1),('P',20)]:
                value=analyze(*funcs,k,p)
                assert abs(value['held']-float(r[arm+'U'+s]))<1e-6
                assert abs(value['gain']-float(r[arm+s]))<1e-6
                yield dict(group=group,week=week,share=p,rule=s,**value)
def test():
    # Independent enumeration of a ten-visit two-score example with ties.
    import itertools
    old=np.array([.12,.12]); new=np.array([.04,.20]); y=np.array([0.,1.])
    group=np.array([False,True])
    f=[tails(x,r,group) for x,r in [(old,old),(new,new),(old,y),(new,y),(np.minimum(old,new),y)]]
    d=analyze(*f,1,.5); t=schedule(f[0],1,.5)[::-1,0]
    changes=gain=0
    for seq in itertools.product((0,1),repeat=10):
        a=o=1
        for j,i in enumerate(seq):
            if a:changes+=int((new[i]>t[j])!=(old[i]>t[j]))
            if a and new[i]>t[j]:gain+=y[i];a=0
            if o and old[i]>t[j]:gain-=y[i];o=0
    assert abs(changes*1000/1024-d['changes'])<1e-7
    assert abs(gain*1000/1024-d['held'])<1e-7
if __name__=='__main__':
    test()
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('--new',type=Path);args.add_argument('--earlier',type=Path)
    options=args.parse_args()
    if options.new or options.earlier:
        assert options.new and options.earlier
        rows=list(run(options.new,'new'))+list(run(options.earlier,'earlier'))
        assert len(rows)==676
        with (root/'state_week.csv').open('w',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
        print('Checked all',len(rows),'policy comparisons.')
