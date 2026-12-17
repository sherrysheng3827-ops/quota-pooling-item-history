"""Draw Figures S1 and S2 from composition.py outputs. Needs reportlab."""
import argparse,csv,math
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
NAVY='#16344B';SLATE='#466173';TEAL='#006B60';RUST='#9F481D';GRID='#BBCBD1'
def txt(c,x,y,v,sz=8.6,col=NAVY,bold=False,side='left'):
    c.setFillColor(HexColor(col));c.setFont('Helvetica-Bold' if bold else 'Helvetica',sz)
    {'left':c.drawString,'right':c.drawRightString,'center':c.drawCentredString}[side](x,y,v)
def line(c,x,y,x2,y2,width=.45,col=GRID,dash=()):
    c.saveState();c.setStrokeColor(HexColor(col));c.setLineWidth(width);c.setDash(dash);c.line(x,y,x2,y2);c.restoreState()
def data(root,name):
    with (root/name).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def marker(c,x,y,col,shape=0,a=2.6):
    c.setStrokeColor(HexColor(col));c.setFillColor(HexColor('#FFFFFF' if shape==2 else col));c.setLineWidth(.85)
    if shape==1:
        p=c.beginPath();p.moveTo(x-a,y);p.lineTo(x,y+a);p.lineTo(x+a,y);p.lineTo(x,y-a);p.close()
        c.drawPath(p,fill=1,stroke=1)
    else:c.circle(x,y,a,stroke=1,fill=1)
def one(c,root):
    rows=data(root,'Figure_S1.csv')
    assert len(rows)==53 and sum(float(x['full_H'])>0 for x in rows)==50
    x=lambda v:86+(v+1.1)*30.1
    txt(c,0,138,'Full weeks',9.6,bold=True)
    txt(c,492,138,'Positive weeks',8.5,bold=True,side='right')
    for v in [-1,0,2,4,6,8,10]:
        line(c,x(v),27,x(v),128,.85 if v==0 else .35,SLATE if v==0 else GRID,(3,2) if v==0 else ())
        txt(c,x(v),15,str(v),8.3,side='center')
    for idx,(key,name) in enumerate(zip('ECRM',['Electronics','Cosmetics','Retailrocket','Multi-category'])):
        y=114-24*idx
        vals=sorted(float(r['full_H']) for r in rows if r['series']==key)
        txt(c,0,y-3,name,8.9)
        line(c,82,y,441,y,.35)
        seen=[]
        for v in vals:
            pos=x(v)
            dy=next(d for d in [0,5.35,-5.35,10.7,-10.7,16] if all(math.hypot(pos-u,y+d-w)>5.19 for u,w in seen))
            seen.append((pos,y+dy))
            marker(c,pos,y+dy,TEAL if v>0 else RUST,int(v<0),2.2 if v>0 else 2.65)
        txt(c,484,y-3,f'{sum(v>0 for v in vals)} / {len(vals)}',9,side='right')
    txt(c,263,1,'H (hits per 10,000 eligible visits)',8.8,side='center')
def two(c,root):
    rows=data(root,'Figure_S2.csv')
    assert len(rows)==30
    for j,(m,lab,b,t,ticks) in enumerate([('H','(a)  Total interaction, H',0,5.7,[0,1,2,3,4,5]),('early','(b)  Early release, G(P) minus G(C)',-.32,1.42,[-.2,0,.4,.8,1.2])]):
        left=j*254;ox=left+24
        x=lambda v:ox+(v-20)*1.128
        y=lambda v:30+100*(v-b)/(t-b)
        txt(c,left,170,lab,9.7,bold=True);txt(c,left,155,'Hits per 10,000 eligible visits',8.5,SLATE)
        for v in ticks:
            line(c,ox,y(v),x(200),y(v),.68 if v==0 else .36,SLATE if v==0 else GRID)
            txt(c,ox-5,y(v)-2.7,str(v),8,side='right')
        for v in (20,60,100,140,180,200):
            txt(c,x(v),16,str(v),8,side='center')
        txt(c,ox+100,1,'Pooling horizon (visits)',8.65,side='center')
        for idx,(rate,col,dash) in enumerate([(5,RUST,(2,2)),(10,TEAL,()),(20,NAVY,(5,2))]):
            vals=[(x(int(v['visits'])),y(float(v[m]))) for v in rows if int(v['quota_pct'])==rate]
            assert len(vals)==10
            for q1,q2 in zip(vals,vals[1:]):line(c,*q1,*q2,1.16,col,dash)
            for pt in vals:marker(c,*pt,col,[2,0,1][idx],1.8)
            a=left+25+idx*66
            line(c,a,143,a+18,143,1.15,col,dash);marker(c,a+9,143,col,[2,0,1][idx],1.75)
            txt(c,a+23,140,str(rate)+'%',8.35,col)
def draw(c,root,k):
    c.saveState();(one if k==1 else two)(c,root);c.restoreState()
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args();args.out.mkdir(exist_ok=True,parents=True)
    for k,h in [(1,151),(2,182)]:
        c=canvas.Canvas(str(args.out/f'Figure_S{k}.pdf'),pagesize=(495,h+4))
        c.setTitle(f'Figure S{k}');c.translate(1,2);draw(c,args.input,k);c.showPage();c.save()

