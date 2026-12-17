"""Recreate Figures 1–4 from the aggregate study package and its outputs.

python -B article_figures.py --input results --out results/figures [--tiff]
The embedded fonts default to Arial. All geometry is drawn from data.
"""
from pathlib import Path
from statistics import fmean
from zipfile import ZipFile
import argparse
import csv
import math
import os
import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

SRC = Path(__file__).resolve().parent / 'source'
K = '#1A2024'
GREY = '#525D65'
LIGHT = '#D5DFE3'
WHITE = '#FFFFFF'
BLUE = '#126793'
AZURE = '#347FA7'
ORANGE = '#C35222'
UNIT = 'hits per 10,000 eligible visits'

def fonts():
    for folder, normal, bold in [
        (Path(os.getenv('WINDIR', 'C:/Windows'))/'Fonts', 'arial.ttf', 'arialbd.ttf'),
        (Path('/Library/Fonts'), 'Arial.ttf', 'Arial Bold.ttf'),
        (Path('/System/Library/Fonts/Supplemental'), 'Arial.ttf', 'Arial Bold.ttf'),
        (Path('/usr/share/fonts/truetype/liberation2'), 'LiberationSans-Regular.ttf', 'LiberationSans-Bold.ttf'),
        (Path('/usr/share/fonts/truetype/liberation'), 'LiberationSans-Regular.ttf', 'LiberationSans-Bold.ttf'),
        (Path(reportlab.__file__).parent/'fonts', 'Vera.ttf', 'VeraBd.ttf')]:
        if all((folder/f).is_file() for f in [normal,bold]):
            pdfmetrics.registerFont(TTFont('Article', str(folder/normal)))
            pdfmetrics.registerFont(TTFont('ArticleBold', str(folder/bold)))
            print('Embedded:', normal, bold)
            return
    raise RuntimeError('Install Arial, Liberation Sans, or ReportLab with the bundled Vera fonts.')


def rows(root, name, count):
    with (root/name).open(encoding='utf-8-sig', newline='') as f:
        result = list(csv.DictReader(f))
    if len(result) != count:
        raise ValueError(f'{name}: expected {count} rows')
    return result



def text(c,x,y,s,size=7.5,side='l',color=K,b=False,vert=False):
    font = 'ArticleBold' if b else 'Article'
    s = str(s)
    w = pdfmetrics.stringWidth(s,font,size)
    u = {'l':0,'c':-.5,'r':-1}[side] * w
    if not vert:
        assert x+u>=-.02 and x+u+w<=c._pagesize[0]+.02, (x,y,s,w)
        assert y>=1.6 and y+size*.75<=c._pagesize[1]+.02,(x,y,s)
    c.saveState()
    c.setFillColor(HexColor(color))
    c.setFont(font,size)
    c.translate(x,y)
    if vert:
        c.rotate(90)
    c.drawString(u,0,s)
    c.restoreState()


def path(c,points):
    p=c.beginPath()
    p.moveTo(*points[0])
    for pt in points[1:]:
        p.lineTo(*pt)
    return p


def trace(c,seq,col=K,lw=.6,dash=()):
    c.saveState()
    c.setLineJoin(1)
    c.setLineWidth(lw)
    c.setDash(dash)
    c.setStrokeColor(HexColor(col))
    c.drawPath(path(c,seq),stroke=1,fill=0)
    c.restoreState()


def line(c,x,y,u,v,col=K,lw=.6,dash=()):
    trace(c,[(x,y),(u,v)],col,lw,dash)


def hatch(c,seq):
    """Fine linework within the confidence envelope for print."""
    c.saveState()
    p=path(c,seq)
    p.close()
    c.clipPath(p,stroke=0,fill=0)
    x,y=zip(*seq)
    for n in range(math.floor((min(x)-max(y))/3.25),math.ceil((max(x)-min(y))/3.25)+1):
        a=3.25*n
        line(c,a+min(y),min(y),a+max(y),max(y),'#417E9D',.36)
    c.restoreState()


def rect(c,x,y,w,h,col):
    c.setFillColor(HexColor(col))
    c.rect(x,y,w,h,stroke=0,fill=1)


def dot(c,x,y,r=2.15,fc=BLUE,ec=WHITE,style='o',lw=.55):
    c.setFillColor(HexColor(fc))
    c.setStrokeColor(HexColor(ec))
    c.setLineWidth(lw)
    if style=='o':
        c.circle(x,y,r,stroke=1,fill=1)
    elif style=='s':
        c.rect(x-r,y-r,r*2,r*2,stroke=1,fill=1)
    else:
        p=path(c,[(x-r,y),(x,y+r),(x+r,y),(x,y-r)])
        p.close()
        c.drawPath(p,fill=1,stroke=1)


def ci(c,x,y,lo,hi,mid,style='o'):
    assert lo<mid<hi
    line(c,x(lo),y,x(hi),y,BLUE,1.05)
    for v in (lo,hi):
        line(c,x(v),y-2.6,x(v),y+2.6,BLUE,.9)
    dot(c,x(mid),y,2.75,BLUE,WHITE,style,.55)


def subplot(c,x,y,k,title):
    text(c,x,y,k,10.7,b=True)
    text(c,x+14,y,title,8.7,b=True)


def fmt(n,dp=3):
    return f'{float(n):.{dp}f}'.replace('-','−')


def xaxis(c,x,y,ticks,title=None,short=False):
    line(c,x[0],y,x[1],y,K,.58)
    for a,label in ticks:
        line(c,a,y,a,y-2.8,K,.55)
        text(c,a,y-11.4,label,7.25,'c')
    if title:
        text(c,(x[0]+x[1])/2,y-(22 if short else 24),title,7.65,'c')


def yaxis(c,x,y,ticks,title=None):
    line(c,x,y[0],x,y[1],K,.58)
    for a,label in ticks:
        line(c,x,a,x-2.8,a,K,.55)
        text(c,x-5,a-2.45,label,7.25,'r')
    if title:
        text(c,x-20.5,sum(y)/2,title,7.55,'c',vert=True)


def figure1(c,root):
    vv=rows(root,'Figure_1.csv',1200)
    ids={(r['policy'],int(r['slot']),int(r['block_of_ten'])):int(r['available']) for r in vv}
    assert len(ids)==1200
    for j,(p,t) in enumerate(zip('SCP',['Short expiry (S)','Carryover (C)','Pooling (P)'])):
        a=25+j*167
        h=6.55
        width=h*20
        top=174
        low=top-width
        subplot(c,a-20,189,'abc'[j],t)
        for b in range(1,21):
            line(c,a+b*h,low,a+b*h,top,'#8C9AA3',.32)
            line(c,a,low+b*h,a+width,low+b*h,'#8C9AA3',.32)
        for i in range(20):
            for k in range(20):
                z=ids[p,i+1,k+1]
                assert z==int((k==i,k>=i,True)[j])
                if z:
                    rect(c,a+k*h,top-(i+1)*h,h,h,BLUE)
        for i in range(20):
            for k in range(20):
                if ids[p,i+1,k+1]:
                    q,y=a+k*h,top-i*h
                    if k<19 and ids[p,i+1,k+2]:
                        line(c,q+h,y-h,q+h,y,WHITE,.35)
                    if i<19 and ids[p,i+2,k+1]:
                        line(c,q,y-h,q+h,y-h,WHITE,.35)
        ticks=(1,5,10,15,20)
        xaxis(c,(a,a+width),low,[(a+h*(v-.5),v) for v in ticks])
        yaxis(c,a,(low,top),[(top-h*(v-.5),v) for v in ticks])
    text(c,6,108.5,'Slot',7.8,'c',vert=True)
    text(c,257,20,'Block of ten visits',7.9,'c')
    rect(c,167,4.2,8,6.5,BLUE)
    text(c,180,4.7,'Available if unused')
    trace(c,[(265,4.2),(273,4.2),(273,10.7),(265,10.7),(265,4.2)],'#8C9AA3',.58)
    text(c,278,4.7,'Unavailable')


def figure2(c,root):
    data=rows(root,'model/model.csv',30371)
    zero=rows(root,'model/roots.csv',121)
    grid={}
    for r in data:
        p,d,h=float(r['p_pct']),float(r['d_pp']),float(r['H'])
        assert abs(h-(float(r['GP'])-float(r['GS']))) < 2e-9
        assert -3 < h < 9
        grid[d,p]=h
    ps=[2.5+t/20 for t in range(251)]
    ds=[j/40 for j in range(121)]
    assert len(grid)==30371 and all((d,p) in grid for d in ds for p in ps)
    roots=[[],[]]
    for d,r in zip(ds,zero):
        assert d==float(r['d_pp'])
        brackets=[(a,b) for a,b in zip(ps,ps[1:]) if grid[d,a]*grid[d,b] < 0]
        points=[float(r[f]) for f in ('first_root_pct','second_root_pct') if r[f]]
        assert len(brackets)==len(points)>0
        for k,(p,(a,b)) in enumerate(zip(points,brackets)):
            assert a<=p<=b
            roots[k].append((p,d))
    # At the right edge a second crossing first enters the plotting window
    # between two d steps. Interpolate only that sub-grid display segment.
    dnew=roots[1][0][1]
    ja=ds.index(dnew)
    assert ja>0
    da,db=ds[ja-1:ja+1]
    u,v=grid[da,15],grid[db,15]
    assert u<0<v
    roots[1].insert(0,(15,da-u*(db-da)/(v-u)))

    subplot(c,2,196,'a','Complementarity by top-group share')
    subplot(c,257,196,'b','Boundary between the two regimes')
    x=lambda p:32+15.12*(p-2.5)
    X=lambda p:290+16*(p-2.5)
    y=lambda h:33+141*(h+3.4)/12.9
    Y=lambda d:33+47*d
    for f in (x,X):
        xaxis(c,(f(2.5),f(15)),33,[(f(p),f'{p:g}') for p in (2.5,5,7.5,10,12.5,15)],'Top-group share, p (%)')
    yaxis(c,32,(33,174),[(y(h),fmt(h,0)) for h in (-3,0,3,6,9)],'H ('+UNIT+')')
    line(c,32,y(0),x(15),y(0),'#83939C',.55)
    line(c,x(10),33,x(10),174,GREY,.7,(3,2))
    text(c,x(10)-5,164,'10% quota',7.2,'r',GREY)
    for d,col,stroke,lw in [(3,BLUE,(),1.32),(1.5,K,(4,2.6),1.12),(0,ORANGE,(1.4,1.8),1.21)]:
        trace(c,[(x(p),y(grid[d,p])) for p in ps],col,lw,stroke)
        text(c,227,y(grid[d,15])-2.6,f'd = {d:g}',7.45,color=col)
    for v,dx,dy,side in [(5,0,8,'c'),(10,-5,7,'r'),(15,-6,-3,'r')]:
        h=grid[3,v]
        dot(c,x(v),y(h),2.53)
        text(c,x(v)+dx,y(h)+dy,fmt(h,2),7.45,side,BLUE,True)
    # The boundaries are the two numerical H = 0 contours.
    left,right=[[(X(p),Y(d)) for p,d in arc] for arc in roots]
    line(c,X(10),33,X(10),174,GREY,.7,(3,2))
    cuts=[290]+[X(next(p for p,d in arc if d==1.5)) for arc in roots]+[490]
    for a,b,col in zip(cuts,cuts[1:],(BLUE,ORANGE,BLUE)):
        line(c,a,Y(1.5),b,Y(1.5),col,.92,(1.75,1.6))
    for arc in (left,right):
        trace(c,arc,K,1.13)
    for j,arc in enumerate(roots):
        a=next(p for p,d in arc if d==1.5)
        dot(c,X(a),Y(1.5),2.7,K)
        text(c,X(a)-8,Y(1.5)+5.5,fmt(a,2)+'%',7.55,'r',K,True)
    for u,v,sign,word,col in [(328,143,'H > 0','Complements',BLUE),(439,72,'H < 0','Substitutes','#A8431B')]:
        text(c,u,v,sign,8.25,'c',col,True)
        text(c,u,v-11,word,7.55,'c',col)
    text(c,468,151,'H > 0',7.8,'c',BLUE,True)
    yaxis(c,290,(33,174),[(Y(q),f'{q:g}') for q in [0,.5,1,1.5,2,2.5,3]],'Half-spread, d (percentage points)')


def paired():
    """Interiors only. Align dates across A and B, then give each cohort half weight."""
    with ZipFile(SRC/'quota.zip') as z:
        rec=csv.DictReader(z.read('review/all_weeks.csv').decode('utf-8-sig').splitlines())
        ab=[r for r in rec if r['series'] in ('A','B') and r['rate']=='10']
    dates=sorted({r['week'] for r in ab})
    ix={(r['week'],r['series']):r for r in ab}
    assert len(ab)==len(ix)==40 and len(dates)==20 and sum(int(r['n']) for r in ab)==1922538
    return [[fmean(float(ix[w,k][m]) for k in 'AB') for m in ('GS','GC','GP')] for w in dates]


def stack(values,x,mid,avg):
    """Keep the quantitative coordinate exact. Pack points vertically around the mean."""
    seen=[(x(avg),0,3.68)]
    for u in sorted([x(v) for v in values],key=lambda t:abs(t-x(avg))):
        options=[0]
        for a,b,r in seen:
            if abs(u-a)<r+2.06:
                gap=math.sqrt((r+2.06)**2-(u-a)**2)
                options.extend((b+gap,b-gap))
        feasible=[b for b in options if all(math.hypot(u-a,b-z)>=r+2.05999 for a,z,r in seen)]
        z=min(feasible,key=lambda t:abs(t))
        seen.append((u,z,2.06))
    assert max(abs(y) for _,y,_ in seen)<11.5
    return [(a,mid+b) for a,b,_ in seen[1:]]


def figure3(c,root):
    full=rows(root,'quota/Table_1_Figure_3ab.csv',6)
    wk=rows(root,'quota/Figure_S1_and_forecasts.csv',129)
    timing=rows(root,'quota/Figure_3c.csv',1)[0]
    cs=rows(root,'quota/Figure_3d.csv',3)
    subplot(c,2,395,'a','Sources of the combined gain')
    subplot(c,271,395,'b','Change in the value of item history')
    rect(c,76,376.4,9,6.5,BLUE)
    text(c,89,377,'Pooling with O',7.35)
    rect(c,146,376.4,9,6.5,ORANGE)
    text(c,159,377,'History under P',7.35)
    text(c,254,377,'Total',7.35,'r',b=True)
    dot(c,288,379.5,1.85,WHITE,BLUE,lw=.68)
    text(c,295,377,'Full week',7.35)
    dot(c,340,379.5,3.5,K,WHITE,'d',.6)
    text(c,347,377,'Mean',7.35)
    text(c,496,377,'Mean H',7.35,'r',b=True)
    ax=lambda v:76+v*2.41
    bx=lambda v:283+(v+1.3)*14.45
    yy=[359,337,315,293,266,239]
    for u in (280,252.5):
        line(c,3,u,255,u,LIGHT,.45)
        line(c,283,u,496,u,LIGHT,.45)
    line(c,bx(0),226,bx(0),370,GREY,.64,(2.5,2.5))
    line(c,76,226,76,370,K,.57)
    n=0
    for r,y in zip(full,yy):
        m=r['source']=='Four sources'
        a,p,s,h,t=[float(r[k]) for k in ('pooling_with_O','GP','GS','H','combined')]
        assert abs(a+p-t)<1e-8 and abs(p-s-h)<1e-8
        text(c,70,y-2.55,'Four-source mean' if m else r['source'],7.35,'r',K,m)
        rect(c,76,y-4.25,ax(a)-76,8.5,BLUE)
        rect(c,ax(a),y-4.25,ax(t)-ax(a),8.5,ORANGE)
        text(c,254,y-2.55,fmt(t),7.5,'r',K,m)
        if m:
            assert abs(fmean(float(row['H']) for row in full[:4])-h)<1e-8
        else:
            values=[float(z['H']) for z in wk if z['series']==r['source']]
            assert len(values)==int(r['weeks']) and abs(fmean(values)-h)<1e-8
            n+=len(values)
            for u,v in stack(values,bx,y,h):
                dot(c,u,v,1.85,WHITE,BLUE,lw=.68)
        dot(c,bx(h),y,3.47,K,WHITE,'d',.65)
        text(c,496,y-2.55,fmt(h),7.5,'r',K,m)
    assert n==69
    xaxis(c,(76,ax(60)),226,[(ax(t),t) for t in (0,15,30,45,60)],'Gain ('+UNIT+')')
    xaxis(c,(283,bx(11)),226,[(bx(t),t) for t in (0,2,4,6,8,10)],'H = G(P) − G(S) ('+UNIT+')')
    # Same 20 paired dates in each policy column. No interpolation across dates.
    subplot(c,2,178,'c','Gains across quota policies')
    subplot(c,271,178,'d','Carryover contribution')
    g=[float(timing[k]) for k in ('GS','GC','GP')]
    carry,early=[float(timing[k]) for k in ('carry','early')]
    assert abs(g[1]-g[0]-carry)<1e-8 and abs(g[2]-g[1]-early)<1e-8
    weeks=paired()
    assert max(abs(fmean(col)-ref) for col,ref in zip(zip(*weeks),g))<1e-8
    xx=[53,137,221]
    Y=lambda v:36+14.13*v
    line(c,32,162,48,162,'#96ABB5',.65)
    dot(c,40,162,1.55,WHITE,'#839FAB',lw=.52)
    text(c,52,159.5,'Paired weeks (n = 20)',7.25)
    line(c,139,162,155,162,BLUE,1.58)
    dot(c,147,162,2.48,BLUE)
    text(c,159,159.5,'Mean',7.25)
    yaxis(c,29,(36,Y(7)),[(Y(i),i) for i in range(8)],'G ('+UNIT+')')
    xaxis(c,(29,246),36,list(zip(xx,('Short expiry (S)','Carryover (C)','Pooling (P)'))))
    for x1,x2,z,desc in [(53,137,carry,'Carryover'),(137,221,early,'Early release')]:
        line(c,x1+1,142,x2-1,142,GREY,.47)
        for x0 in (x1+1,x2-1):
            line(c,x0,139.2,x0,142,GREY,.47)
        text(c,(x1+x2)/2,146,desc+' +'+fmt(z),7.02,'c')
    for vals in weeks:
        assert min(vals)>0 and max(vals)<7
        trace(c,list(zip(xx,map(Y,vals))),'#ADBFCA',.53)
    for vals in weeks:
        for xx0,v in zip(xx,vals):
            dot(c,xx0,Y(v),1.5,WHITE,'#839FAB',lw=.57)
    seq=list(zip(xx,map(Y,g)))
    trace(c,seq,WHITE,2.65)
    trace(c,seq,BLUE,1.62)
    for (u,v),m in zip(seq,g):
        dot(c,u,v,2.95,BLUE,WHITE,lw=.75)
        text(c,u,11,fmt(m),7.8,'c',BLUE,True)
    # Each interval reflects a different resampling or clustering unit.
    text(c,284,159.5,'G(C) − G(S) = '+fmt(carry),7.55)
    text(c,495,159.5,'Individual 95% CI',7.4,'r')
    X=lambda v:284+(v+1)*30.15
    for i,(r,y) in enumerate(zip(cs,[122,86,50])):
        tag={'paired_four_week_blocks':'Paired four-week blocks',
             'user_cluster':'Customer clusters','item_cluster':'Last-item clusters'}[r['method']]
        mid,lo,hi=[float(r[k]) for k in ('mean','low','high')]
        assert abs(mid-carry)<1e-8
        text(c,284,y+10,tag,7.7)
        text(c,495,y+10,f'[{fmt(lo)}, {fmt(hi)}]',7.5,'r')
        line(c,X(0),y-6,X(0),y+6,GREY,.68,(2,1.5))
        ci(c,X,y,lo,hi,mid)
    xaxis(c,(284,X(6)),36,[(X(t),fmt(t,0)) for t in range(-1,7)],'Carryover ('+UNIT+')')


def figure4(c,root):
    ab=rows(root,'composition/Figure_4ab.csv',34)
    intervals=rows(root,'composition/Figure_4c.csv',4)
    with (SRC/'weekly_audit.csv').open(encoding='utf-8-sig',newline='') as f:
        obs=[r for r in csv.DictReader(f) if r['basis']=='joint' and r['arm']=='low']
    subplot(c,2,351,'a','Multi-category store')
    subplot(c,257,351,'b','Cosmetics store')
    line(c,30,335,48,335,BLUE,1.5)
    text(c,53,332.4,'Full score',7.4)
    line(c,113,335,131,335,ORANGE,1.32,(4,2))
    text(c,136,332.4,'Hybrid score',7.4)
    hatch(c,[(210,331.4),(227,331.4),(227,338.7),(210,338.7)])
    text(c,232,332.4,'Pointwise 95% CI for the full score',7.4)
    for x in [375,378,379.5,383,386,388]:
        line(c,x,332,x,338,GREY,.62)
    text(c,394,332.4,'Observed weekly shares',7.4)
    levels={}
    for group,offset in [('DF',0),('C',255)]:
        data=sorted((r for r in ab if r['series']==group),key=lambda r:float(r['share']))
        assert len(data)==17
        x=lambda v:30+offset+2010*(v-.05)
        y=lambda v:188+19.35*v
        observed=[(r['group'],r['week'],float(r['observed'])) for r in obs if r['group'] in group]
        assert len(observed)==len(set((k,w) for k,w,_ in observed))==(40 if group=='DF' else 11)
        vs=[v for _,_,v in observed]
        for func,key in [(min,'observed_min'),(max,'observed_max')]:
            assert abs(func(vs)-float(data[0][key]))<1e-9
        for role,cy in ([('D',317.15),('F',312.5)] if group=='DF' else []):
            text(c,x(.05)-3,cy,role,5.8,'r',GREY)
        text(c,x(.10)+6,315,'Observed range',7.25,color=GREY)
        text(c,x(.15),315,f'{min(vs)*100:.2f}–{max(vs)*100:.2f}%',7.35,'r',GREY)
        for k,w,v in observed:
            # Two rows for the two cohorts at the multi-category store.
            h={'D':319.5,'F':315,'C':317}[k]
            line(c,x(v),h-1.9 if k!='C' else h-3.1,x(v),h+1.9 if k!='C' else h+3.1,GREY,.65)
        def points(key):
            return [(x(float(r['share'])),y(float(r[key]))) for r in data]
        hatch(c,points('full_pointwise_hi')+points('full_pointwise_lo')[::-1])
        for k in ['full_pointwise_lo','full_pointwise_hi']:
            trace(c,points(k),'#417E9D',.42)
        line(c,x(.10),188,x(.10),y(6),GREY,.62,(3,2.15))
        text(c,x(.10)+4,294,'10% quota',7.1,color=GREY)
        yaxis(c,30+offset,(188,y(6)),[(y(v),v) for v in range(7)],'H ('+UNIT+')')
        xaxis(c,(x(.05),x(.15)),188,[(x(v/100),f'{v:g}') for v in [5,7.5,10,12.5,15]],
              'Share of visits rated highly by both scores (%)')
        trace(c,points('hybrid_H'),ORANGE,1.25,(4,2.4))
        trace(c,points('full_H'),BLUE,1.44)
        for r in data:
            p=float(r['share'])
            h=float(r['full_H'])
            assert abs(float(r['GP'])-float(r['GS'])-h)<1e-8
            assert 0<float(r['full_pointwise_lo'])<h<float(r['full_pointwise_hi'])<6
            levels[group,p]=h
            if p in (.075,.085):
                dot(c,x(p),y(h),2.5,BLUE,WHITE,lw=.7)
    subplot(c,2,141,'c','Change in complementarity as the share rises')
    text(c,493,141,'* Simultaneous 95% CI',7.25,'r',GREY)
    for u,s,side in [(5,'Store','l'),(80,'Share comparison','l'),(253,'Difference in H','c'),(405,'Δ','r'),(469,'95% CI','c')]:
        text(c,u,122,s,7.5,side,b=True)
    X=lambda v:147+(v+2.3)*26.9
    line(c,X(0),34,X(0),115,GREY,.66,(2.7,2.1))
    line(c,5,74.5,493,74.5,LIGHT,.5)
    for i,(r,u) in enumerate(zip(intervals,[104,85,64,45])):
        group=r['series']
        a,b,v,lo,hi=[float(r[k]) for k in ('share_low','share_high','delta','lower','upper')]
        assert abs(levels[group,a]-levels[group,b]-v)<1e-8 and lo<v<hi
        if i%2==0:
            text(c,5,u-2.5,{'DF':'Multi-category','C':'Cosmetics'}[group],7.65)
        sim=r['coverage']=='simultaneous'
        assert sim==(group=='DF' and (a,b)==(.05,.15))==(i==0)
        text(c,80,u-2.5,f'{100*a:g}% to {100*b:g}%',7.5)
        ci(c,X,u,lo,hi,v,'s' if sim else 'o')
        text(c,405,u-2.5,fmt(v),7.52,'r')
        text(c,490,u-2.5,f'[{fmt(lo)}, {fmt(hi)}]',7.55,'r')
        if sim:
            text(c,491,u-.75,'*',8.75,b=True)
    xaxis(c,(X(-2.3),X(6.1)),34,[(X(v),fmt(v,0)) for v in (-2,0,2,4,6)],'Δ ('+UNIT+')')


def tiff(pdf):
    from PIL import Image, TiffImagePlugin
    import pypdfium2 as pdfium
    with pdfium.PdfDocument(pdf) as doc:
        page=doc[0]
        bitmap=page.render(scale=800/72)
        im=bitmap.to_pil().convert('RGB')
        meta=TiffImagePlugin.ImageFileDirectory_v2()
        meta[274]=1
        meta[269]=pdf.stem.replace('_',' ')
        meta[270]=meta[269]+'. Top is at the upper edge.'
        out=pdf.with_suffix('.tiff')
        im.save(out,format='TIFF',compression='tiff_lzw',dpi=(800,800),tiffinfo=meta)
        with Image.open(out) as f:
            assert f.info['dpi']==(800,800) and f.mode=='RGB'
            assert f.n_frames==1 and f.tag_v2[274]==1 and f.tobytes()==im.tobytes()
        print(out.name,im.size,'RGB 800 dpi, lossless LZW')


def write_figure(path,name,w,h,func,root):
    c=Canvas(str(path),pagesize=(w,h),invariant=1,pageCompression=1,initialFontName='Article')
    c.setTitle(name)
    c.setCreator('Python / ReportLab')
    c.setAuthor('Shirui Sheng, Xin Zhou, Shuyao Li, Wenyue Guan')
    func(c,root)
    c.showPage()
    c.save()
    print('Drawn:',path.name)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--tiff',action='store_true')
    args=p.parse_args()
    if not __debug__:
        raise RuntimeError('Run without Python optimization.')
    fonts()
    args.out.mkdir(exist_ok=True,parents=True)
    for i,(h,f) in enumerate([(201,figure1),(208,figure2),(407,figure3),(363,figure4)],1):
        file=args.out/f'Figure_{i}.pdf'
        write_figure(file,f'Figure {i}',500,h,f,args.input)
        if args.tiff:
            tiff(file)
