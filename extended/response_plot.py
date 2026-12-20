import csv,sys
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
import os, argparse, reportlab
parser=argparse.ArgumentParser(description='Produce the two-panel error and bound comparison from the supplied CSVs.')
parser.add_argument('output',type=Path,help='New output PDF')
parser.add_argument('--mechanics',type=Path,help='Folder with design_contrasts.csv and c005_rectangles.csv')
parser.add_argument('--bounds',type=Path,help='Path to bound_comparison.csv')
parser.add_argument('--regular',type=Path,help='Regular TrueType font')
parser.add_argument('--bold',type=Path,help='Bold TrueType font')
args=parser.parse_args()
fld=Path(__file__).resolve().parent
mechanics=args.mechanics or fld/'mechanics/results'
bounds=args.bounds or fld/'bound_comparison.csv'
if args.output.resolve().is_relative_to(fld.parent):
 raise ValueError('Choose an output PDF outside the data package.')
args.output.resolve().parent.mkdir(parents=True,exist_ok=True)
if bool(args.regular)!=bool(args.bold):raise ValueError('Supply both fonts or neither.')
fontfolder=Path(os.environ.get('WINDIR',os.environ.get('SystemRoot','')))/'Fonts'
regular,bold=(args.regular,args.bold) if args.regular else (fontfolder/'times.ttf',fontfolder/'timesbd.ttf')
if not args.regular and not (regular.is_file() and bold.is_file()):
 fontfolder=Path(reportlab.__file__).resolve().parent/'fonts'
 regular,bold=fontfolder/'Vera.ttf',fontfolder/'VeraBd.ttf'
def rows(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
def points(file):return sorted(float(r['ProductErrorPct']) for r in rows(mechanics/file) if r['Segments']=='8' and r['Angle'] in ('30','60') and r['Field']=='Equilibrium')
main=points('design_contrasts.csv')
ref=points('c005_rectangles.csv')
mid=[r for r in rows(bounds) if r['Segments']=='8']
assert len(main)==96 and len(ref)==400 and len(mid)==192
pdfmetrics.registerFont(TTFont('AR',str(regular)))
pdfmetrics.registerFont(TTFont('AB',str(bold)))
g=Canvas(str(args.output),pagesize=(633,265))
g.setTitle('Stiffness interaction and common-field bounds')
ink='#152938';grid='#CFD9E1';blue='#007F6D';red='#765389'
def line(x,y,u,v,c=ink,w=.7):
 g.setStrokeColor(HexColor(c));g.setLineWidth(w);g.line(x,y,u,v)
def label(x,y,t,s=11,c=ink,al='L',f='AR'):
 g.setFillColor(HexColor(c));g.setFont(f,s)
 {'L':g.drawString,'R':g.drawRightString,'C':g.drawCentredString}[al](x,y,t)
for idx,(x0,xmax,ylo,yhi,step,ylabel,xlabel,heading) in enumerate([(48,100,-60,20,20,'Product error (%)','Percentile within each series','(a)'),(370,40,0,80,20,'Midpoint bound (%)','Four-corner bound (%)','(b)')]):
 g.setDash()
 X=lambda u:x0+244*u/xmax
 Y=lambda v:45+202*(v-ylo)/(yhi-ylo)
 label(x0-46,251,heading,13,ink,'L','AB')
 for y in range(ylo,yhi+1,step):
  line(X(0),Y(y),X(xmax),Y(y),grid,.6);label(X(0)-7,Y(y)-3.5,str(y).replace('-','−'),11,ink,'R')
 for xi in range(5):
  val=int(xmax*xi/4);line(X(val),45,X(val),41);label(X(val),28,str(val),11,ink,'C')
 line(x0,45,x0,247);line(x0,45,x0+244,45)
 label(x0+122,9,xlabel,12,ink,'C')
 g.saveState();g.translate(x0-36,146);g.rotate(90);label(0,0,ylabel,12,ink,'C');g.restoreState()
 if not idx:
  g.setDash(3,2);line(x0,Y(0),x0+244,Y(0),ink,.65);g.setDash()
  for vals,col in [(ref,red),(main,blue)]:
   g.setStrokeColor(HexColor(col));g.setLineWidth(1.35);g.setDash(4,2) if col==red else g.setDash();p=g.beginPath()
   for i,v in enumerate(vals):(p.moveTo if i==0 else p.lineTo)(X(100*(i+.5)/len(vals)),Y(v))
   g.drawPath(p)
  for i,(name,co) in enumerate([('48 designs (96)',blue),('C005 (400)',red)]):
   g.setDash(4,2) if co==red else g.setDash();yy=232-i*16;line(x0+8,yy,x0+25,yy,co,1.5);label(x0+31,yy-3.4,name,11)
 else:
  g.setDash(3,2);line(X(0),Y(0),X(40),Y(40),'#687784',.9);g.setDash()
  for r in mid:
   x=X(float(r['CornerLower']));y=Y(float(r['MidLower']))
   if r['Field']=='2500':
    g.setStrokeColor(HexColor(blue));g.setLineWidth(.8);g.circle(x,y,2.55,stroke=1,fill=0)
   else:
    g.setFillColor(HexColor(red));g.rect(x-1.3,y-1.3,2.6,2.6,fill=1,stroke=0)
  g.setStrokeColor(HexColor(blue));g.setLineWidth(.8);g.circle(x0+12,232,2.55,stroke=1,fill=0)
  g.setFillColor(HexColor(red));g.rect(x0+10.4,214.4,3.2,3.2,fill=1,stroke=0)
  label(x0+21,228.5,'LL forces',11);label(x0+21,212.5,'HH forces',11)
g.showPage();g.save()

