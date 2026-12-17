"""Draw Figures S1 and S2 directly from the composition results."""
import argparse
from datetime import date
from pathlib import Path
from article_figures import (text, trace, line, dot, rows, subplot, xaxis, yaxis,
                             K, WHITE, GREY, BLUE, ORANGE, UNIT, write_figure, fonts)


def one(c,root):
    wk=rows(root,'Figure_S1.csv',53)
    assert sum(float(r['full_H'])>0 for r in wk)==50
    yy=lambda h:31+(h+1.45)*7.68
    text(c,8,78,'H ('+UNIT+')',7.3,'c',vert=True)
    for j,(key,title) in enumerate(zip('ECRM',['Electronics','Cosmetics','Retailrocket','Multi-category'])):
        rr=sorted((r for r in wk if r['series']==key),key=lambda r:r['week'])
        vals=[float(r['full_H']) for r in rr]
        dates=[date.fromisoformat(r['week']) for r in rr]
        n=len(vals)
        assert all((d-dates[0]).days==7*i for i,d in enumerate(dates))
        a=29+120*j
        x=lambda i:a+3+(i-1)*93/(n-1)
        text(c,a,145,title,8.25,b=True)
        text(c,a,134.5,f'{sum(v>0 for v in vals)}/{n} positive weeks',7.3,color=GREY)
        yaxis(c,a,(31,yy(11)),[(yy(i),i if not j else '') for i in (0,2,4,6,8,10)])
        line(c,a,yy(0),a+99,yy(0),GREY,.55,(2,1.7))
        ticks=(1,5,10,15,20) if n==20 else (1,5,n)
        xaxis(c,(a,a+99),31,[(x(i),i) for i in ticks])
        ps=[(x(i+1),yy(v)) for i,v in enumerate(vals)]
        trace(c,ps,'#7997A7',.76)
        for (u,h),v in zip(ps,vals):
            if v<0:
                dot(c,u,h,2.95,ORANGE,WHITE,'d',.47)
            else:
                dot(c,u,h,1.96,BLUE,WHITE,lw=.43)
    text(c,258,5.3,'Week within each source',7.75,'c')


def two(c,root):
    data=rows(root,'Figure_S2.csv',30)
    rates=[(5,ORANGE,'#E0A482','d',(1.6,1.75)),(10,BLUE,'#8DAFC3','o',()),(20,K,'#989FA3','s',(4,2.15))]
    subplot(c,2,175,'a','Total interaction, H')
    subplot(c,255,175,'b','Early release, G(P) − G(C)')
    text(c,30,159,'Quota',7.5,b=True)
    for idx,(rate,col,tint,mk,dash) in enumerate(rates):
        a=61+idx*53
        line(c,a,161.6,a+16,161.6,col,1.06,dash)
        dot(c,a+8,161.6,2.05 if mk!='d' else 2.55,col,WHITE,mk,.46)
        text(c,a+20,159,str(rate)+'%',7.4)
    for t in (-3.5,3.5):
        line(c,284,161.5+t,289,161.5+t,GREY,.66)
    line(c,286.5,158,286.5,165,GREY,.66)
    text(c,295,159,'Pointwise 95% CI',7.45)
    for idx,(field,lo,hi,ticks) in enumerate([('H',-.2,7.1,range(8)),('early',-.4,1.7,(-.4,0,.4,.8,1.2,1.6))]):
        a=29+idx*253
        x=lambda v:a+5+191*(v-20)/180
        y=lambda v:30+115*(v-lo)/(hi-lo)
        yaxis(c,a,(30,145),[(y(t),f'{t:g}'.replace('-','−')) for t in ticks],'Hits per 10,000 eligible visits')
        xaxis(c,(a,a+201),30,[(x(t),t) for t in (20,60,100,140,180,200)],'Pooling horizon (visits)')
        if idx:
            line(c,a,y(0),a+201,y(0),GREY,.5,(2,1.8))
        layers=[]
        for rate,col,tint,mk,dash in rates:
            rr=sorted((r for r in data if int(r['quota_pct'])==rate),key=lambda r:int(r['visits']))
            assert [int(r['visits']) for r in rr]==list(range(20,201,20))
            pts=[]
            for r in rr:
                u=x(int(r['visits']))
                lower,mid,upper=[float(r[field+s]) for s in ('_pointwise_lo','','_pointwise_hi')]
                assert lo<lower<=mid<=upper<hi
                pts.append((u,y(mid)))
                if lower<upper:
                    line(c,u,y(lower),u,y(upper),tint,.67)
                    for h in [lower,upper]:
                        line(c,u-1.88,y(h),u+1.88,y(h),tint,.67)
            layers.append((pts,col,rate,mk,dash))
        for pts,col,rate,mk,dash in layers:
            trace(c,pts,col,1.16 if rate==10 else 1.03,dash)
            for u,v in pts:
                dot(c,u,v,{'d':2.43,'o':2.03,'s':1.78}[mk],col,WHITE,mk,.45)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    if not __debug__:
        raise RuntimeError('Run without Python optimization.')
    fonts()
    args.out.mkdir(exist_ok=True,parents=True)
    for i,h,fn in [(1,155,one),(2,186,two)]:
        write_figure(args.out/f'Figure_S{i}.pdf',f'Figure S{i}',495,h,fn,args.input)
