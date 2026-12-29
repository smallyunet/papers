"""Rebuild the vector figure from the published estimates, using ReportLab."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
import csv
rows=[r for r in csv.DictReader(open('expected/joint.csv')) if r['block']=='12' and r['q']!='pooled']
c=Canvas('../joint-intervals.pdf',pagesize=(500,210),invariant=1)
c.setTitle('Relative terminal tracking error across 18 calendars')
c.setAuthor('Yu Wang')
def x(q):return 39+(q-3)*26
def y(t):return 115+t*16
def line(x1,y1,x2,y2,color,width):
    c.setLineWidth(width);c.setStrokeColor(HexColor(color));c.line(x1,y1,x2,y2)
def label(x,y,t,align='mid',size=9):
    c.setFont('Helvetica',size);c.setFillColor(HexColor('#23364A'))
    {'mid':c.drawCentredString,'r':c.drawRightString,'l':c.drawString}[align](x,y,t)
for v in (-4,-2,0,2,4):
    label(22,y(v)-3,str(v),'r')
    line(27,y(v),492,y(v),'#394F63' if not v else '#D7DFE3',.9 if not v else .5)
for r in rows:
    q=int(r['q']);X=x(q)
    line(X,y(float(r['simlo'])),X,y(float(r['simhi'])),'#ABBDC8',1.1)
    for k in ['simlo','simhi']:
        H=y(float(r[k]));line(X-3,H,X+3,H,'#ABBDC8',1.1)
    line(X,y(float(r['lo'])),X,y(float(r['hi'])),'#11767C',3.4)
    c.setFillColor(HexColor('#162C47'));c.circle(X,y(float(r['mean'])),2.8,stroke=0,fill=1)
    label(X,27,str(q))
label(259,9,'Trading dates per quarter (q)',size=10)
label(26,198,'Change in MSE (%)','l',10)
line(180,201,195,201,'#ABBDC8',1.2);label(199,198,'Simultaneous','l')
line(287,201,302,201,'#11767C',3.4);label(306,198,'Pointwise','l')
c.setFillColor(HexColor('#162C47'));c.circle(390,201,2.8,stroke=0,fill=1);label(398,198,'Estimate','l')
c.showPage();c.save()
