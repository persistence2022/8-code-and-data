"""Draw the graphical abstract from the V03 centreline and projection data with Microsoft PowerPoint."""
from pathlib import Path
import sys,os,csv,math,win32com.client as win
def draw(folder,target):
 def data(name):
  with open(folder/(name+'.csv'),encoding='utf-8-sig',newline='') as f:
   return [r for r in csv.DictReader(f) if r['CaseID']=='V03_N04_T4']
 rows=data('centerlines')
 states={r['Setting']:r for r in data('states')}
 path=data('path')
 assert len(path)==21
 navy='173B60';orange='C65318';teal='007970';violet='754699';ink='162E43';steel='96A6B1';gray='C8D2D9'
 def rgb(c):return int(c[4:6]+c[2:4]+c[0:2],16)
 app=win.Dispatch('PowerPoint.Application')
 prs=app.Presentations.Add(0)
 prs.PageSetup.SlideWidth=1240
 prs.PageSetup.SlideHeight=560
 prs.SaveAs(str(target),24)
 assert Path(prs.FullName).resolve()==target
 try:
  sl=prs.Slides.Add(1,12)
  sh=sl.Shapes
  def text(x,y,content,size=19,color=ink,bold=False,width=144,rot=0):
   obj=sh.AddTextbox(1,x-width/2,y-15,width,30)
   f=obj.TextFrame
   f.AutoSize=0;f.WordWrap=0;f.VerticalAnchor=3
   f.MarginBottom=f.MarginLeft=f.MarginTop=f.MarginRight=0
   t=f.TextRange;t.Text=content;t.ParagraphFormat.Alignment=2
   t.Font.Name='Times New Roman';t.Font.Size=size;t.Font.Bold=-int(bold);t.Font.Color.RGB=rgb(color)
   if rot:obj.Rotation=rot
   if content.endswith(', t'):t.Characters(len(content),1).Font.Italic=-1
   if content.startswith('λ'):t.Characters(1,1).Font.Italic=-1
   return obj
  def style(o,c,w,dash):
   o.Line.ForeColor.RGB=rgb(c);o.Line.Weight=w
   if dash:o.Line.DashStyle=4
   return o
  def line(x,y,x1,y1,c=ink,w=1.45,dash=0):return style(sh.AddLine(x,y,x1,y1),c,w,dash)
  def trace(points,col,wd,name):
   u=sh.BuildFreeform(1,*points[0])
   for x,y in points[1:]:u.AddNodes(0,0,x,y)
   shape=u.ConvertToShape();shape.Name=name;shape.Fill.Visible=0
   return style(shape,col,wd,0)
  def block(x,y,ww,h,c,k=1):
   g=sh.AddShape(k,x,y,ww,h);g.Line.Visible=0;g.Fill.Solid();g.Fill.ForeColor.RGB=rgb(c)
   return g
  def mark(x,y,c,k=9):return block(x-3.3,y-3.3,6.6,6.6,c,k)
  def panel(x,y,letter):text(x,y,'('+letter+')',23,ink,True,41)
  keys=['LH','M','HL']
  for j,(key,c) in enumerate(zip(keys,[navy,navy,navy])):
   x0=149+300*j

   line(x0-82,18,x0-50,18,c,3)
   text(x0-23,18,key,20,c,True,46)
   text(x0+63,18,'λ = %.4f'%float(states[key]['Factor']),19,ink,False,109)
   ids={}
   for r in rows:
    if r['Setting']==key:ids.setdefault(int(r['Member']),[]).append(r)
   assert len(ids)==80
   def pt(r,scale):
    x,y,z=[float(r[k+'_m'])+scale*float(r['U'+k]) for k in 'XYZ']
    return (x0+4.07*(0.35*x-0.93675*y),384-4.07*(0.98367*z-0.18*(0.93675*x+0.35*y)))
   dom=int(states[key]['DominantMember'])
   for i,rs in ids.items():
    line(*pt(rs[0],0),*pt(rs[-1],0),steel,1.45,1).Name=key+' reference '+str(i)
   for i in sorted(ids,key=lambda i:i==dom):
    rs=ids[i];high=i==dom
    mag=max(math.sqrt(sum(float(r['U'+k])**2 for k in 'XYZ')) for r in rs)
    pts=[pt(r,7.) for r in rs]
    label=key+' '+rs[0]['Class']+' '+str(i)
    if high or mag>1.e-7:trace(pts,orange if high else c,3.8 if high else (2.0 if mag>0.05 else 1.2),label)
    else:line(*pts[0],*pts[-1],c,1.1).Name=label
   mid=pt(ids[dom][16],7.)
   side=1 if mid[0]>x0 else -1
   label='Leg 5' if dom==5 else 'Brace 73'
   line(mid[0],mid[1],x0+side*78,mid[1]-11,orange,1.4)
   text(x0+side*95,mid[1]-24,label,18,orange,True,83)
  for x,lab,col,dash in [(174,'Undeformed',steel,1),(383,'First mode',navy,0),(588,'Dominant member',orange,0)]:
   line(x-33,422,x+3,422,col,2.6,dash);text(x+(86 if col==orange else 65),422,lab,18,ink,False,169)
  line(903,19,903,423,gray,1.6)
  text(1070,45,'V03 chevron tower',29,navy,True,320)
  text(1070,87,'Fixed axial forces at LL',22,ink,False,320)
  text(1070,117,'Load case 3 at 30°',22,ink,False,310)
  line(936,153,1204,153,gray,1.6)
  text(1070,202,'0.0102%',42,teal,True,320)
  text(1070,248,'Difference in critical factors',21,ink,False,320)
  text(1070,282,'between LH and HL',21,ink,False,300)
  text(1070,341,'26.59%',42,orange,True,320)
  text(1070,385,'Lower bound on the larger',21,ink,False,320)
  text(1070,413,'error of a shared field',21,ink,False,320)
  line(24,453,1216,453,teal,2.3)
  text(620,487,'The same brace governs both endpoints. A leg governs at the midpoint.',30,navy,True,1210)
  text(620,532,'Spring stiffness about local axes 2 and 3 (MN·m/rad)     L = 2.5     H = 25     M = 13.75 on both axes',22,ink,False,1210)
  prs.Save()

  prs.SaveAs(str(target.with_suffix('.pdf')),32)
  print('Figure elements:',sh.Count)
 finally:
  if Path(prs.FullName).resolve() in [target,target.with_suffix('.pdf')]:prs.Close()
if __name__=='__main__':
 target=Path(sys.argv[2]).resolve()
 if target.suffix!='.pptx' or target.exists():raise FileExistsError(target)
 draw(Path(sys.argv[1]).resolve(),target)
