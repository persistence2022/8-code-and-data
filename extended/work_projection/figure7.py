"""Draw Fig. 7 from the V03 centreline and projection data with Microsoft PowerPoint."""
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
 prs.PageSetup.SlideWidth=900
 prs.PageSetup.SlideHeight=710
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
   panel(x0-125,18,'abc'[j])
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
  panel(24,460,'d');panel(472,460,'e')
  for x,col,lab in [(126,teal,'Axis 2'),(282,violet,'Axis 3')]:
   block(x,452,20,14,col);text(x+60,459,lab,19,ink,False,78)
  for idx,(x,col,lab) in enumerate([(536,orange,'Two modes'),(725,navy,'Three modes')]):
   line(x,459,x+37,459,col,2.3,idx)
   mark(x+18,459,col,[9,1][idx]);text(x+103,459,lab,19,ink,False,124)
  bot=644;top=491
  def ax(x0,x1,vals,title):
   for v in vals:
    y=bot-(bot-top)*v/max(vals)
    line(x0,y,x1,y,gray,0.85)
    text(x0-25,y,str(v),18,ink,False,46)
   line(x0,top,x0,bot);line(x0,bot,x1,bot)
   text(x0-64,568,title,18,ink,False,211,270)
  ax(90,423,[0,25,50,75,100],'Bending energy (%)')
  for i,key in enumerate(keys):
   x=146+i*110;share=float(states[key]['M2Pct'])/100
   h=share*(bot-top)
   if h>0.1:block(x-27,bot-h,54,h,teal)
   if bot-h-top>0.1:block(x-27,top,54,bot-h-top,violet)
   text(x,662,key,19,ink,False,62)
  text(256,690,'Spring setting',19)
  ax(540,874,[0,2,4,6,8],'Factor error (%)')
  for v in range(6):text(540+334*v/5,662,'%.1f'%(v/5),18,ink,False,40)
  text(707,690,'Interpolation weight, t',19,ink,False,240)
  for j,(k,c) in enumerate([('TwoModeErrorPct',orange),('ThreeModeErrorPct',navy)]):
   pts=[(540+334*float(r['t']),bot-(bot-top)*float(r[k])/8) for r in path]
   o=trace(pts,c,2.5,k)
   if j:o.Line.DashStyle=4
   for x,y in pts:mark(x,y,c,[9,1][j])
  prs.Save()
  sl.Export(str(target.with_suffix('.emf')),'EMF')
  prs.SaveAs(str(target.with_suffix('.pdf')),32)
  print('Figure elements:',sh.Count)
 finally:
  if Path(prs.FullName).resolve() in [target,target.with_suffix('.pdf')]:prs.Close()
if __name__=='__main__':
 target=Path(sys.argv[2]).resolve()
 if target.suffix!='.pptx' or target.exists():raise FileExistsError(target)
 draw(Path(sys.argv[1]).resolve(),target)
