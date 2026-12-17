"""Check Eq. (3) against the two earlier archives. Requires Python 3.11+ only.
The computed lower bound applies to the fitted nested calibration model.
The evaluation-week direction comparison is a retrospective diagnostic.
"""
from pathlib import Path
import csv,io,zipfile,math
P=Path(__file__).resolve().parent
def get(z,name):
 with zipfile.ZipFile(P/z) as b:
  return list(csv.DictReader(io.StringIO(b.read(name).decode('utf-8-sig'))))
def run():
 v=get('quota.zip','sign_bounds.csv')
 a,b=v
 proof=float(a['pool_lower'])-float(b['pool_upper'])-float(a['short_gain'])+float(b['short_gain'])
 exact=float(a['actual_change'])-float(b['actual_change'])
 assert abs(proof-2.1956530796)<1e-7 and 0 < proof <=exact
 model=get('quota.zip','tables/model.csv')
 for p in (.025,.05,.15):
  row=next(x for x in model if abs(float(x['share'])-p)<1e-10)
  print(p,float(row['P'])-float(row['S']))
 print('Theory',proof,exact)
 rows=[]
 for u in get('composition.zip','results/new.csv'):
  def value(key):return float(u['nest'+key])
  assert value('ordered')==1 and value('top')>value('upper')
  for tag,p in [('lo',.05),('hi',.15)]:
   cap=50*(value('upper')-value('lower'))*sum((20-j)*math.comb(200,j)*p**j*(1-p)**(200-j) for j in range(20))
   assert abs(cap-value(tag+'cap'))<1.e-7
   assert value(tag+'boundP')-1.e-7<=value(tag+'modelP')<=cap+1.e-7
  lo=value('loboundP');up=value('hicap')
  sd=value('lomodelS')-value('himodelS')
  lower=lo-up-sd
  actual=value('lomodelH')-value('himodelH')
  observed=value('loH')-value('hiH')
  assert abs(actual-value('modelD'))<1.e-7 and abs(observed-value('D'))<1.e-7
  assert lower<=actual+1.e-7
  rows.append([u['group'],u['week'],lo,up,sd,lower,actual,observed,int(lower>1.e-7),int(observed>0)])
 assert len(rows)==40 and sum(z[-2] for z in rows)==40 and sum(z[-1]for z in rows)==34
 for g in ('D','F'):
  x=[z for z in rows if z[0]==g]
  assert len(x)==20 and sum(z[-1]for z in x)==17
 print('Calibration and next-week comparisons',len(rows),sum(z[-1]for z in rows))
 with (P/'comparison.csv').open('w',newline='',encoding='utf-8') as h:
  writer=csv.writer(h);writer.writerow('cohort week B1 U2 g1minusg2 delta_lower fitted_delta evaluation_delta positive_lower positive_evaluation'.split());writer.writerows(rows)
if __name__=='__main__':run()
