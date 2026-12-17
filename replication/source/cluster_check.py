"""Conditional item clustering. Inspect the range of compositions and score separation.
Requires the same panels as audit_panels.py. No item keys are written."""
from audit_panels import *
import pandas as pd
def selection_mass(z,a,x):
    n,m,k=z.shape
    mass=np.zeros((m,k+1));mass[:,-1]=1
    wt=np.empty_like(z)
    for j in range(n-1,-1,-1):
        wt[j]=mass[:,1:]/n
        d=mass[:,1:]*a[j]
        mass[:,1:]-=d
        mass[:,:-1]+=d
    vals=[]
    for j in range(m):
        v=z[:,j,:].ravel(); ix=v.argsort(kind='stable')
        p=np.r_[0,wt[:,j,:].ravel()[ix].cumsum()]
        vals.append(p[np.searchsorted(v[ix],x,side='left')])
    return np.array(vals).T
def replay(c,x,y,cut,ps):
    cal=(c>cut).all(1);hi=(x>cut).all(1)
    w=np.where(hi[:,None],ps/hi.sum(),(1-ps)/(~hi).sum())
    h=np.zeros_like(w)
    for j in [0,1]:
        tr=tail(c[:,j],c[:,j],cal);ev=tail(x[:,j],y,hi)
        for k in [1,20]:
            v=np.zeros((len(ps),k+1));z=np.empty((10*k,len(ps),k))
            for row in z:
                row[:]=np.diff(v,axis=1)
                a,r=tr(row,ps[:,None]);v[:,1:]+=r-a*row
            a,_=ev(z,ps[None,:,None])
            h+=(-1 if (j==1)==(k==1) else 1)*selection_mass(z,a,x[:,j])
    return w*h*y[:,None]*10000
def run_clusters(args):
    fs=files(args);gr=grid(fs);rows=[];diagnostic=[]
    raw=pd.read_csv(root/'weekly_audit.csv').query("basis=='joint'")
    for name in ['DF','C']:
        ic=[];y0=[]
        q=gr[name];ps=np.array([.05,.15,.075,.085,q[1],q[3]])
        for file in fs:
            if key(file.name)!=name:continue
            c,x,cut=load_panel(file)
            with np.load(file,allow_pickle=False) as z:
                y=z['y'].astype(float);item=z['item']
            h=replay(c,x,y,cut,ps)
            expect=raw[(raw.group==file.stem[0])&(raw.week==file.stem[2:])].set_index('arm')
            np.testing.assert_allclose(h.sum(0),expect.loc[['low','high','left','right','q25','q75'],'AH'],rtol=0,atol=1.e-6)
            u=(x>cut).all(1)
            sep=np.min(x[u],axis=0)>np.max(x[~u],axis=0)
            top=(x[:,0]>cut[0])
            diagnostic.append([file.stem[0],file.stem[2:],int(sep[0]),int(sep[1]),u.mean(),top.mean(),np.mean((x[:,1]>cut[1])!=top)])
            unique,ix=np.unique(item,return_inverse=True)
            ic.append(unique)
            mat=np.c_[h[:,0]-h[:,1],h[:,2]-h[:,3],h[:,4]-h[:,5],h[:,0],h[:,1]]
            y0.append(np.column_stack([np.bincount(ix.ravel(),weights=v) for v in (mat-mat.mean(axis=0)).T]))
        keys,idx=np.unique(np.concatenate(ic),return_inverse=True)
        n=len(keys)
        for j,key0 in enumerate(['low','left','q25','loH','hiH']):
            z=np.bincount(idx.ravel(),weights=np.vstack(y0)[:,j]/len(y0))
            assert abs(z.sum())<1e-6
            var=(z*z).sum();se=np.sqrt(var*n/(n-1));contrib=np.sort(z*z/var)[::-1]
            sub=raw[raw.group.isin(list(name))].groupby('arm').AH.mean()
            mu=[sub.low-sub.high,sub.left-sub.right,sub.q25-sub.q75,sub.low,sub.high][j]
            rows.append([name,key0,n,mu,se,mu-1.959964*se,mu+1.959964*se,contrib[:5].sum(),1/(contrib**2).sum()])
        print(name,'done',flush=True)
    dd=pd.DataFrame(rows,columns='series contrast items estimate se low high top5variance inverse'.split())
    assert abs(dd.iloc[0].se-1.81344817184)<1e-6
    dd.to_csv(root/'cluster_check.csv',index=False,float_format='%.10f')
    print(dd.round(4).to_string(index=False))
    ds=pd.DataFrame(diagnostic,columns='group week separated_O separated_A jointShare Oshare differentTop'.split())
    ds.to_csv(root/'score_check.csv',index=False,float_format='%.10f')
    print(ds.groupby('group').mean(numeric_only=True))
if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('--new',type=Path,required=True);args.add_argument('--old',type=Path,required=True)
    run_clusters(args.parse_args())
