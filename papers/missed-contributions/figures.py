"""Vector illustrations generated from the rational path and the signed bounds."""
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path[:0]=[str(root/'replication'/p) for p in ['threshold','manual']]
from verify import band_data, path, play, F
from manual_rule import choose
ink='#152d43';jade='#086c65';rust='#a64923';grey='#5c6a75';light='#d5dde0'
def start(name,height):
    global f
    f=canvas.Canvas(str(root/(name+'.pdf')),pagesize=(492,height),invariant=1)
    f.setAuthor(''); f.setTitle('Figure')
def txt(x,y,s,color=ink,font=10,b=False,align='left'):
    f.setFont('Helvetica-Bold' if b else 'Helvetica',font)
    f.setFillColor(HexColor(color))
    {'left':f.drawString,'right':f.drawRightString,'mid':f.drawCentredString}[align](x,y,str(s))
def bar(x,y,w,h,c):
    f.setFillColor(HexColor(c));f.rect(x,y,w,h,stroke=0,fill=1)
def line(x,y,X,Y,c=light,w=.6):
    f.setStrokeColor(HexColor(c));f.setLineWidth(w);f.line(x,y,X,Y)
start('bounds',155)
txt(1,141,"Policy",grey,10,True);txt(133,141,'Additional cash',grey,10,True);txt(490,141,'Sufficient',grey,10,True,'right')
for i,(name,num,lab) in enumerate([('Fixed schedule',1123.533132,'1,123.54'),('Budget threshold',1101.70717,'1,101.71'),('Four phases, grid 125',362.50,'362.50'),('Four phases, grid 25',348.13,'348.13'),('Monthly table, grid 25',329.6,'329.60')]):
    y=117-i*23
    txt(1,y,name);bar(133,y-1,num*.237,9,grey if i<2 else jade);txt(490,y,lab,ink,10,True,'right')
for n in [0,300,600,900,1200]:
    x=133+.237*n;line(x,16,x,12,grey);txt(x,1,f'{n:,}',grey,9,False,'mid')
line(133,16,417.4,16,grey);f.save()
start('path',252)
a,b,s,_,_=band_data(10);q=path(a,b,s)
th=[float(x*1875) for x in play(q,F(12)-F(18330,1875))[0]]
p=[100/float(x) for x in q];c=18330;g=18000;card=[]
for t,v in enumerate(q,1):
    x=choose(t,g/float(v),c,25,True)
    card.append(x);c-=x;g-=float(v)*x
assert abs(c-181.43839409)<1e-6
X=lambda i:55+37*i
Y=lambda y:143+1.1*(y-80)
txt(2,240,'A    Price index at each decision',ink,11,True)
for val in [80,100,120,140,160]:
    y=Y(val);line(35,y,483,y);txt(28,y-3,val,grey,9,False,'right')
for i,v in enumerate(p):
    if i:line(X(i-1),Y(p[i-1]),X(i),Y(v),ink,1.5)
    f.setFillColor(HexColor(ink));f.circle(X(i),Y(v),2.4,fill=1,stroke=0)
txt(112,182,'106.83',ink,9,True,'mid');txt(240,134,'85.98',ink,9,True,'mid');txt(458,229,'152.31',ink,9,True,'mid')
txt(2,109,'B    Catch-up payments',ink,11,True)
for x,col,n in [(225,rust,'Budget threshold'),(368,jade,'Monthly table')]:
    bar(x,109,10,8,col);txt(x+15,109,n,col,10,True)
for v in [0,1000,1875]:
    y=24+v*.036;line(35,y,483,y);txt(29,y-3,f'{v:,}',grey,9,False,'right')
for i in range(12):
    bar(X(i)-11,24,10,th[i]*.036,rust);bar(X(i)+1,24,10,card[i]*.036,jade)
    txt(X(i),9,i+1,ink,9,False,'mid')
txt(2,9,'Month',grey,9);f.save()
