"""Optional regeneration of the exploratory sensitivity grid from local score caches.
No event rows or visit identifiers are written. Use the frozen .npz caches, with sc,xx,y,sig.
Replays use the common interior for all policies and lengths. No re-estimation on test data.
"""
import os,sys,time
from pathlib import Path
import numpy as np,pandas as pd
from numba import njit
from concurrent.futures import ThreadPoolExecutor
D=Path(__file__).resolve().parent
cache=Path(sys.argv[1]) if len(sys.argv)>1 else D.parent/'ASMBI_review1214'/'private_review'
ref=pd.read_csv(D/'inputs/records.csv')
@njit(nogil=True)
def cut(xs,cs,g,L,carry):
 k=L//g
 t=np.full((L,k+1),np.inf);v=np.zeros(k+1);n=len(xs)
 for j in range(L-1,-1,-1):
  b=j//g+1 if carry else k
  a=int(carry and j+1<L and (j+1)%g==0)
  tmp=v.copy()
  v[0]=tmp[a]
  for s in range(1,b+1):
   tau=tmp[s+a]-tmp[s+a-1];t[j,s]=tau
   ix=np.searchsorted(xs,tau,side='right')
   v[s]=tmp[s+a]+((cs[n]-cs[ix])-tau*(n-ix))/n
 return t
@njit(nogil=True)
def repeat(x,y,g,L,carry,t):
 # Traverse the stock vector by position. Count purchased selections by origin phase.
 n=len(y);m=n-798;k=L//g
 bal=np.zeros(n,np.int16);tally=np.zeros(n,np.int16)
 for j in range(L):
  gain=int(j%g==0) if carry else k*int(j==0)
  for i in range(400-L,n-399):
   b=bal[i]+gain
   take=x[i+j]>t[j,b]
   bal[i]=b-int(take)
   if i+j>=399 and i+j<n-399:tally[i]+=int(take)*y[i+j]
 return tally.sum()*10000./(m*L),tally
@njit(nogil=True)
def check(x,y,g,L,carry,t,orig):
 # Independent cycle-by-cycle simulation at each phase, including partially scored cycles.
 n=len(y);total=0
 for f in range(L):
  for st in range(f,n-L+1,L):
   if st+L<=399 or st>=n-399:continue
   b=0 if carry else L//g; h=0
   for j in range(L):
    if carry and j%g==0:b+=1
    if b and x[st+j]>t[j,b]:
     if 399<=st+j<n-399:h+=y[st+j]
     b-=1
    if not carry and b==0:break
   assert orig[st]==h
   total+=h
 return total*10000./((n-798)*L)
def calc(x,y,xs,cs,g,L,carry):
 t=cut(xs,cs,g,L,carry)
 a,tall=repeat(x,y,g,L,carry,t)
 b=check(x,y,g,L,carry,t,tall)
 assert a==b
 return a
def worker(name):
 with np.load(cache/(name+'.npz'),allow_pickle=False) as u:
  x,y,sc,sig=u['xx'],u['y'],u['sc'],str(u['sig'])
 sub=ref[ref.panel==name].set_index('rate')
 assert sub.sig.eq(sig).all() and sub.n.eq(len(y)-798).all() and sub.purchases.eq(y.sum()).all()
 out=[]
 prep=[]
 for j in (0,1):
  xs=np.sort(sc[:,j]);prep.append((np.ascontiguousarray(x[:,j]),y,xs,np.r_[0.,xs.cumsum()]))
 for rate,g in [(5,20),(10,10),(20,5)]:
  sh=[calc(*arg,g,g,False) for arg in prep]
  for L in range(20,201,20):
   r=dict(cohort=name[0],week=name[2:],rate=rate,L=L,n=len(y)-798)
   for j,s in enumerate('OA'):
    r[s+'S']=sh[j]
    for p in 'CP':r[s+p]=calc(*prep[j],g,L,p=='C')
    if L==200:
     for k in 'SCP':
      assert abs(r[s+k]-sub.at[rate,s+k])<1e-7,(s,k,name,r[s+k],sub.at[rate,s+k])
   for p in 'SCP':r['G'+p]=r['A'+p]-r['O'+p]
   r['carry']=r['GC']-r['GS'];r['early']=r['GP']-r['GC'];r['H']=r['GP']-r['GS']
   if L==g:assert abs(r['H'])<1e-8
   out.append(r)
 return out
if __name__=='__main__':
 t0=time.perf_counter();panels=sorted(ref.panel.unique());out=worker(panels[0])
 print('checked first',round(time.perf_counter()-t0,1),flush=True)
 with ThreadPoolExecutor(max_workers=6) as ex:
  for i,v in enumerate(ex.map(worker,panels[1:])):
   out+=v
   if (i+2)%5==0:print('checked',i+2,round(time.perf_counter()-t0,1),flush=True)
 r=pd.DataFrame(out)
 assert len(r)==1200
 r.to_csv(D/'inputs'/'replay.csv',index=False)
 print(r.groupby(['rate','L']).H.mean().unstack().round(3))
