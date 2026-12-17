"""Post hoc checks. Requires --new <D/F score dir> --old <prior review panels>.
No labels used to fit or choose the new shares. Reuse fixed O and A predictions.
"""
import os
for v in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[v]='1'
from pathlib import Path
import csv,zipfile,io,argparse
import numpy as np
root=Path(__file__).resolve().parent
def files(args):
    allfiles=sorted(args.new.glob('?_????-??-??.npz'))+sorted(args.old.glob('C_????-??-??.npz'))
    assert len(allfiles)==51
    return allfiles
def load_panel(f):
    with np.load(f,allow_pickle=False) as z:
        c,x=z['sc'][:,:2].copy(),z['xx'][:,:2].copy()
        cut=np.quantile(c,.9,axis=0)
        return c,x,cut
def key(s):return 'DF' if s[0] in 'DF' else 'C'
def share(c,cut):return np.mean(np.all(c>cut,axis=1))
def grid(paths):
    a={}
    for f in paths:
        c,x,cut=load_panel(f)
        a.setdefault(key(f.name),[]).append(share(x,cut))
    return {k:np.quantile(v,[0,.25,.5,.75,1]) for k,v in a.items()}
def tail(score,value,flag):
    o=np.argsort(score,kind='mergesort')
    x=score[o]
    def arrays(h):
        y=value[o]; h=h[o].astype(float)
        return np.column_stack((np.r_[0,np.cumsum(h)],np.r_[0,np.cumsum(h*y)]))/h.sum()
    low=arrays(~flag);high=arrays(flag)
    def fun(z,share):
        j=np.searchsorted(x,z,side='right')
        share=share[...,None]
        v=(1-share)*(low[-1]-low[j])+share*(high[-1]-high[j])
        return v[...,0], v[...,1]
    return fun
def score(c,x,y,flag,f_eval,pgrid):
    tr=tail(c,c,flag);ev=tail(x,y,f_eval);out=[]
    for k in (1,20):
        n=10*k
        v=np.zeros((len(pgrid),k+1))
        z=np.empty((n,len(pgrid),k))
        for t in range(n):
            cost=v[:,1:]-v[:,:-1]
            z[t]=cost
            a,m=tr(cost,pgrid[:,None])
            v[:,1:]+=m-a*cost
        a,r=ev(z[::-1],pgrid[None,:,None])
        # Propagate the full joint law of remaining slots forward.
        mass=np.zeros_like(v);mass[:,k]=1
        hits=np.zeros(len(v))
        for j in range(n):
            hits+=(mass[:,1:]*r[j]).sum(axis=1)
            take=mass[:,1:]*a[j]
            mass[:,1:]-=take
            mass[:,:-1]+=take
        assert np.allclose(mass.sum(1),1) and mass.min()>-1e-7
        out.append(hits*10000/n)
    return np.array(out).T
def run(args):
    paths=files(args);targets=grid(paths)
    print('min, Q1, median, Q3, max',targets,flush=True)
    with zipfile.ZipFile(args.archive) as z:
        refs={(i['group'],i['week']):i for fn in ['new','earlier'] for i in csv.DictReader(io.StringIO(z.read('results/'+fn+'.csv').decode('utf-8-sig')))}
    results=[];errors=[]
    for ix,f in enumerate(paths):
        if ix%5==0:print(ix,f.stem,flush=True)
        tag=key(f.name)
        c,x,cut=load_panel(f)
        with np.load(f,allow_pickle=False) as panel:y=panel['y'].astype(float)
        ref=refs[f.stem[0],f.stem[2:]]
        assert len(x)==int(ref['n'])
        for basis in ['joint','onlyO']:
            hi,he=[np.all(q>cut,axis=1) if basis=='joint' else q[:,0]>cut[0] for q in (c,x)]
            if basis=='joint':
                cells=['low','high','q25','q75','left','right','min','max','p06','p07','p08','p09','p10','p11','p12','p13','p14']
                g=targets[tag];ps=np.array([.05,.15,g[1],g[3],.075,.085,g[0],g[-1],.06,.07,.08,.09,.10,.11,.12,.13,.14])
            else:
                cells=['low','high'];ps=np.array([.05,.15])
            scores={}
            for name,j in [('O',0),('A',1),('outside',2),('inside',3)]:
                def which(q,h):
                    if j<2:return q[:,j]
                    return np.where(h if j==2 else ~h,q[:,0],q[:,1])
                scores[name]=score(which(c,hi),which(x,he),y,hi,he,ps)
            for j,arm in enumerate(cells):
                row=dict(group=f.stem[0],week=f.stem[2:],basis=basis,arm=arm,p=ps[j],observed=he.mean(),n=len(x))
                for name in ['A','outside','inside']:
                    s,p=scores[name][j]-scores['O'][j];h=p-s
                    row.update({name+'S':s,name+'P':p,name+'H':h})
                results.append(row)
                if j<2:
                    for tok in (['S','P','H'] if basis=='joint' else ['H']):
                        val=float(ref[('' if basis=='joint' else 'single')+['lo','hi'][j]+tok])
                        errors.append(abs(val-row['A'+tok]))
    print('max error',len(errors),max(errors))
    assert max(errors)<1e-5
    with (root/'weekly_audit.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=results[0]);w.writeheader();w.writerows(results)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--new',type=Path,required=True);ap.add_argument('--old',type=Path,required=True)
    ap.add_argument('--archive',type=Path,default=root/'composition.zip')
    run(ap.parse_args())
