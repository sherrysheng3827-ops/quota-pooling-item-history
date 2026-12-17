"""Draw the four static article figures from reproduce.py output.

    python article_figures.py --input results --out results/figures [--tiff]

PDFs are vector plots with embedded text. Figures use Arial if available,
then Liberation Sans or Bitstream Vera. TIFF export additionally needs
Pillow and the pdftoppm program from Poppler. No prior artwork is read.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

NAVY='#172F44'
TEAL='#00695F'
BLUE='#486474'
RUST='#A8441B'
GRID='#DAE2E5'
WHITE='#FFFFFF'
UNIT='hits per 10,000 eligible visits'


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


def label(c,x,y,value,size=8,align='l',color=NAVY,bold=False,limit=None):
    text=str(value)
    family='ArticleBold' if bold else 'Article'
    width=pdfmetrics.stringWidth(text,family,size)
    span={'l':500-x,'r':x,'c':2*min(x,500-x)}[align]
    if limit is not None:
        span=min(limit,span)
    c.saveState()
    c.setFillColor(HexColor(color))
    c.setFont(family,size)
    c.translate(x,y)
    if width > span:
        c.scale(span/width,1)
    {'l':c.drawString, 'c':c.drawCentredString, 'r':c.drawRightString}[align](0,0,text)
    c.restoreState()


def fmt(z, digits=3):
    return f'{float(z):.{digits}f}'.replace('-', '−')


def title(c,x,y,value,limit=None):
    label(c,x,y,value,9.35,bold=True,limit=limit)


def shape(c,points):
    path=c.beginPath()
    path.moveTo(*points[0])
    for point in points[1:]:
        path.lineTo(*point)
    return path


def curve(c,points,color=NAVY,width=.6,dash=()):
    c.saveState()
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(width)
    c.setDash(dash)
    c.setLineJoin(1)
    c.drawPath(shape(c,points),fill=0,stroke=1)
    c.restoreState()


def line(c,x,y,x2,y2,color=NAVY,width=.6,dash=()):
    curve(c,[(x,y),(x2,y2)],color,width,dash)


def bar(c,x,y,w,h,color=TEAL,edge=None,lw=.6):
    c.setFillColor(HexColor(color))
    c.setStrokeColor(HexColor(edge or color))
    c.setLineWidth(lw)
    c.rect(x,y,w,h,fill=1,stroke=int(edge is not None))


def marker(c,x,y,r=2.6,solid=True,color=TEAL):
    c.setFillColor(HexColor(color if solid else WHITE))
    c.setStrokeColor(HexColor(WHITE if solid else color))
    c.setLineWidth(.7)
    c.circle(x,y,r,fill=1,stroke=1)


def interval(c,y,lo,hi,mid=None,color=TEAL,r=2.1,h=3):
    line(c,lo,y,hi,y,color,1.12)
    for u in [lo,hi]:
        line(c,u,y-h,u,y+h,color,1)
    if mid is not None:
        marker(c,mid,y,r,True,color)


def hatch(c,polygon):
    # A clipped diagonal hatch stays visible in grayscale and in print.
    c.saveState()
    clip=shape(c,polygon)
    clip.close()
    c.clipPath(clip,stroke=0,fill=0)
    xs,ys=zip(*polygon)
    a,b=math.floor(min(ys))-1,math.ceil(max(ys))+1
    for u in range(math.floor(min(xs))-(b-a),math.ceil(max(xs))+4,4):
        line(c,u,a,u+(b-a),b,TEAL,.30)
    c.restoreState()


def figure1(c,root):
    data=rows(root,'Figure_1.csv',1200)
    cells={(r['policy'],int(r['slot']),int(r['block_of_ten'])):int(r['available']) for r in data}
    assert len(cells)==1200
    for j,(policy,name) in enumerate(zip('SCP',['(a) Short expiry','(b) Carryover','(c) Pooling'])):
        x=23+169*j
        title(c,x,157,name)
        label(c,x,144,'One slot per block' if j<2 else 'All 20 slots at the outset',8.2,color=BLUE,limit=135)
        for i in range(20):
            for b in range(20):
                available=cells[policy,i+1,b+1]
                assert available==int((i==b,i<=b,True)[j])
                bar(c,x+b*6.64,132.44-i*4.30,5.88,3.56,TEAL if available else WHITE,None if available else NAVY,.31)
        for t in (1,5,10,15,20):
            label(c,x+2.94+(t-1)*6.64,39,t,8,'c')
            label(c,x-4,131.35-(t-1)*4.3,t,8,'r')
        label(c,x+66,25,'Block of ten visits',8.2,'c')
        c.saveState()
        c.translate(x-15,93)
        c.rotate(90)
        c.setFont('Article',8.1)
        c.setFillColor(HexColor(NAVY))
        c.drawCentredString(0,0,'Slot')
        c.restoreState()
    bar(c,153,5.5,11,7.5)
    label(c,169,6,'Available if unused',8.3,limit=90)
    bar(c,266,5.5,11,7.5,WHITE,NAVY,.31)
    label(c,282,6,'Unavailable',8.3)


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
    title(c,0,198,'(a) Complementarity by top-group share',260)
    title(c,265,198,'(b) Complementarity and substitution')
    label(c,27,183,'H ('+UNIT+')',8.2)
    label(c,294,183,'Half-spread d (percentage points)',8)
    x=lambda p:27+16*(p-2.5)
    X=lambda p:293+16*(p-2.5)
    y=lambda h:75.25+10.75*h
    Y=lambda d:40+44*d
    for tick in [-3,0,3,6,9]:
        line(c,27,y(tick),227,y(tick),GRID if tick else NAVY,.6)
        label(c,21,y(tick)-2.7,fmt(tick,0),8,'r')
    for a in [27,293]:
        line(c,a+120,40,a+120,172,BLUE,.72,(4,2))
        line(c,a,40,a+200,40)
        line(c,a,40,a,172)
        for tick in (2.5,5,7.5,10,12.5,15):
            label(c,min(a+16*(tick-2.5),491),27,f'{tick:g}%',7.8,'c')
        label(c,a+100,8,'Top-group share, p',8.5,'c')
    label(c,141,160,'10% quota',8,'r',BLUE)
    for d,color,dash in [(3,TEAL,()),(1.5,BLUE,(4,2)),(0,RUST,(2,2))]:
        curve(c,[(x(p),y(grid[d,p])) for p in ps],color,1.55,dash)
        label(c,232,y(grid[d,15])-3,f'd = {d:g}',7.7,'l',color,True,34)
    for p,dx,dy,align in [(5,-4,9,'l'),(10,-6,6,'r'),(15,-7,-9,'r')]:
        h=grid[3,p]
        marker(c,x(p),y(h),2.45)
        label(c,x(p)+dx,y(h)+dy,fmt(h,2),8,align)
    for tick in (0,1,1.5,2,3):
        label(c,287,Y(tick)-2.8,f'{tick:g}',8,'r')
    for arc in roots:
        curve(c,[(X(p),Y(d)) for p,d in arc],NAVY,1.14)
    line(c,293,Y(1.5),493,Y(1.5),BLUE,.7,(2,2))
    for arc in roots:
        p=next(p for p,d in arc if d==1.5)
        marker(c,X(p),Y(1.5),2.55,True,NAVY)
        label(c,X(p)-6,112,fmt(p,2)+'%',8.1,'r')
    for x0,y0,sign,desc,color in [(327,135,'H > 0','Complements',TEAL),(438,78,'H < 0','Substitutes',RUST)]:
        label(c,x0,y0,sign,9,'c',color,True)
        label(c,x0,y0-11,desc,7.9,'c',color)
    label(c,470,157,'H > 0',8,'c',TEAL,True)


def figure3(c,root):
    full=rows(root,'quota/Table_1_Figure_3ab.csv',6)
    timing=rows(root,'quota/Figure_3c.csv',1)[0]
    ci=rows(root,'quota/Figure_3d.csv',3)
    title(c,0,298,'(a) Sources of the combined gain',255)
    title(c,277,298,'(b) Value of item history by quota policy')
    bar(c,83,281,9,7,WHITE,NAVY)
    label(c,95,281,'Pooling with O',7.8,limit=60)
    bar(c,158,281,9,7)
    label(c,170,281,'History under P',7.8)
    marker(c,286,284,2.45,False)
    label(c,293,281,'Short expiry',7.8)
    marker(c,356,284,2.45)
    label(c,363,281,'Pooling',7.8)
    label(c,489,281,'H',8.2,'r',bold=True)
    for k in range(5):
        for x,tick in [(83+35*k,15*k),(285+41*k,5*k)]:
            line(c,x,274,x,169,GRID)
            label(c,x,157,tick,7.8,'c')
    for y in (207,186):
        line(c,0,y,499,y,GRID)
    for r,y in zip(full,[266,250,234,218,197,176]):
        name=r['source']
        mean=name=='Four sources'
        a,b,s,total,h=[float(r[v]) for v in ('pooling_with_O','GP','GS','combined','H')]
        assert abs(a+b-total)<1e-8 and abs(b-s-h)<1e-8
        label(c,77,y-2.7,'Four-source mean' if mean else name,7.9,'r',bold=mean,limit=76)
        bar(c,83,y-4,35*a/15,8,WHITE,NAVY)
        bar(c,83+35*a/15,y-4,35*b/15,8)
        bar(c,86+35*total/15,y-4,28,8.7,WHITE)
        label(c,87+35*total/15,y-2.5,fmt(total))
        x1,x2=285+8.2*s,285+8.2*b
        line(c,x1,y,x2,y,TEAL,1.1)
        marker(c,x1,y,2.95,False)
        marker(c,x2,y,3.1)
        label(c,493,y-2.7,fmt(h),8,'r')
    label(c,250,143,'Full weeks ('+UNIT+')',8.3,'c',BLUE)
    line(c,0,134,500,134,GRID)
    title(c,0,118,'(c) Carryover and early release',245)
    title(c,255,118,'(d) Carryover contribution and 95% CIs')
    gs,gc,gp,carry,early=[float(timing[v]) for v in ('GS','GC','GP','carry','early')]
    assert max(abs(gc-gs-carry),abs(gp-gc-early))<1e-8
    y=lambda g:36+16*g
    for k,(name,base,value) in enumerate([('Short expiry',0,gs),('Carryover',gs,carry),
                                          ('Early release',gc,early),('Pooling',0,gp)]):
        x=13+59*k
        bar(c,x,y(base),32,16*value,TEAL if base else BLUE)
        label(c,x+16,y(base+value)+5,('+' if base else '')+fmt(value),8,'c')
        label(c,x+16,23,name,7.8,'c',limit=56)
        if k<3:
            line(c,x+32,y(base+value),x+59,y(base+value),BLUE,.6,(2,2))
    line(c,0,36,238,36)
    x=lambda v:362+24*v
    line(c,x(0),107,x(0),36,BLUE,.75,(2,2))
    methods={'paired_four_week_blocks':'Paired four-week blocks',
             'user_cluster':'Customer clusters','item_cluster':'Last-item clusters'}
    for r,y in zip(ci,[94,71,48]):
        label(c,349,y-2.5,methods[r['method']],8.05,'r',limit=103)
        mid,lo,hi=[float(r[v]) for v in ('mean','low','high')]
        assert lo < mid < hi and abs(mid-carry)<1e-8
        interval(c,y,x(lo),x(hi),x(mid),r=3.45)
    for tick in range(6):
        label(c,x(tick),23,tick,8,'c')
    label(c,250,4,'Cohorts A and B ('+UNIT+' in the common interior)',8.3,'c',BLUE)


def figure4(c,root):
    data=rows(root,'composition/Figure_4ab.csv',34)
    ci=rows(root,'composition/Figure_4c.csv',4)
    assert [r['coverage'] for r in ci]==['simultaneous']+['pointwise']*3
    title(c,1,365,'(a) Multi-category store')
    title(c,262,365,'(b) Cosmetics store')
    line(c,1,350,19,350,TEAL,1.75)
    line(c,85,350,103,350,BLUE,1.5,(4,2))
    hatch(c,[(181,345.8),(195,345.8),(195,354.3),(181,354.3)])
    interval(c,350,294,313,color=BLUE,h=2.5)
    marker(c,410,350,2.55)
    for x,value,limit in [(23,'Full score',58),(107,'Hybrid score',70),
                          (199,'Pointwise 95% CI',91),(317,'Observed range',85),(418,'7.5% and 8.5%',80)]:
        label(c,x,347,value,8.3,limit=limit)
    levels={}
    for key,left in [('DF',17),('C',278)]:
        rr=[r for r in data if r['series']==key]
        assert len(rr)==17
        x=lambda v:left+2100*(v-.05)
        y=lambda v:199+19*v
        label(c,left,327,'H ('+UNIT+')',8.2,color=BLUE)
        for tick in [0,2,4,6]:
            line(c,left,y(tick),left+210,y(tick),GRID)
            label(c,left-6,y(tick)-3,tick,8.4,'r')
        a,b=x(float(rr[0]['observed_min'])),x(float(rr[0]['observed_max']))
        for xx in (a,b):
            line(c,xx,319,xx,199,'#9DB5C5',.6,(1,2))
        interval(c,319,a,b,color=BLUE,h=2.5)
        line(c,x(.10),316,x(.10),199,BLUE,.7,(4,2))
        label(c,x(.10)+5,302,'10% quota',8,color=BLUE)
        def path(name):
            return [(x(float(r['share'])),y(float(r[name]))) for r in rr]
        hatch(c,path('full_pointwise_lo')+path('full_pointwise_hi')[::-1])
        curve(c,path('full_H'),TEAL,1.65)
        curve(c,path('hybrid_H'),BLUE,1.52,(4,2))
        for r in rr:
            share,val=float(r['share']),float(r['full_H'])
            assert abs(float(r['GP'])-float(r['GS'])-val)<1e-8
            assert 0<float(r['full_pointwise_lo'])<val<float(r['full_pointwise_hi'])<6
            levels[key,share]=val
            if share in (.075,.085):
                marker(c,x(share),y(val),2.7)
        line(c,left,199,left+210,199)
        for tick in [5,7.5,10,12.5,15]:
            xx=x(tick/100)
            line(c,xx,199,xx,196)
            label(c,xx,186,f'{tick:g}%',8.1,'c')
        label(c,left+105,172,'Share of visits rated highly by both scores',8.35,'c')
    line(c,0,161,500,161,GRID)
    title(c,1,145,'(c) Changes in complementarity')
    label(c,1,126,'Store',8.35,bold=True)
    label(c,77,126,'Share comparison',8.35,bold=True,limit=88)
    label(c,265,126,'Difference in H ('+UNIT+')',8.3,'c',bold=True,limit=193)
    label(c,410,126,'Δ',8.5,'c',bold=True)
    label(c,461,126,'[95% CI]',8.4,'c',bold=True)
    line(c,0,121,500,121)
    line(c,0,75,500,75,GRID)
    x=lambda v:207+29*v
    for v in (-2,0,2,4,6):
        line(c,x(v),119,x(v),32,GRID if v else BLUE,.55 if v else .9,() if v else (3,2))
        label(c,x(v),19,fmt(v,0),8.3,'c')
    for i,(r,y) in enumerate(zip(ci,[108,87,63,42])):
        key=r['series']
        a,b,delta,lo,hi=[float(r[k]) for k in ('share_low','share_high','delta','lower','upper')]
        assert abs(levels[key,a]-levels[key,b]-delta)<1e-8 and lo<delta<hi
        if i%2==0:
            label(c,1,y-3,{'DF':'Multi-category','C':'Cosmetics'}[key],8.55,limit=73)
        star='*' if r['coverage']=='simultaneous' else ''
        assert bool(star)==(key=='DF' and (a,b)==(.05,.15))
        label(c,77,y-3,f'{a*100:g}% to {b*100:g}%'+star,8.5,limit=68)
        interval(c,y,x(lo),x(hi),x(delta))
        label(c,420,y-3,fmt(delta),8.5,'r',limit=32)
        label(c,461,y-3,f'[{fmt(lo)}, {fmt(hi)}]',8.45,'c',limit=74)
    label(c,1,19,'* Simultaneous 95% CI',8,color=BLUE,limit=125)
    label(c,175,5,'Stronger',8,'c',BLUE)
    label(c,294,5,'Weaker',8,'c',BLUE)


def tiff(pdf):
    from PIL import Image, TiffImagePlugin
    if not shutil.which('pdftoppm'):
        raise RuntimeError('TIFF output needs Poppler pdftoppm on PATH.')
    with tempfile.TemporaryDirectory() as folder:
        prefix=Path(folder)/'plot'
        subprocess.run(['pdftoppm','-r','800','-singlefile',str(pdf),str(prefix)],check=True)
        with Image.open(prefix.with_suffix('.ppm')) as img:
            meta=TiffImagePlugin.ImageFileDirectory_v2()
            meta[274]=1
            meta[269]=pdf.stem.replace('_',' ')
            meta[270]=meta[269]+'. Top is at the upper edge.'
            file=pdf.with_suffix('.tiff')
            img.save(file,format='TIFF',compression='tiff_lzw',dpi=(800,800),tiffinfo=meta)
            with Image.open(file) as final:
                assert final.info['dpi']==(800,800) and final.mode=='RGB'
                assert final.n_frames==1 and final.tag_v2[274]==1
                assert final.tobytes()==img.tobytes()
                print(file.name, final.size, 'RGB 800 dpi, LZW lossless')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--tiff',action='store_true')
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Do not run with -O or -OO.')
    fonts()
    args.out.mkdir(exist_ok=True,parents=True)
    for i,(height,plot) in enumerate(zip([167,208,308,377],[figure1,figure2,figure3,figure4]),1):
        pdf=args.out/f'Figure_{i}.pdf'
        c=Canvas(str(pdf),pagesize=(500,height),invariant=1,pageCompression=1,initialFontName="Article")
        c.setTitle(f'Figure {i}')
        c.setCreator('Python / ReportLab / article_figures.py')
        c.setAuthor('Shirui Sheng, Xin Zhou, Shuyao Li, Wenyue Guan')
        plot(c,args.input)
        c.showPage()
        c.save()
        print('Drawn from calculated data:',pdf.name)
        if args.tiff:
            tiff(pdf)


if __name__=='__main__':
    main()

