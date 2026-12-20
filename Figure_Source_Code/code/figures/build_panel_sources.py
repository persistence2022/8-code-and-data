from pathlib import Path
from collections import defaultdict
import math,csv,json,sys
W=Path(__file__).resolve().parent
def rows(path):
 with path.open(encoding='utf-8-sig') as stream:return list(csv.DictReader(stream))
ink='17242E';ref='475E6C';pale='C7D0D5';blue='0072B2';orange='D55E00';teal='007F66';plum='77558E'
def proj(p,elev):
 az=math.radians(25);el=math.radians(elev)
 X,Y,Z=p
 return (math.cos(az)*X+math.sin(az)*Y,-math.sin(el)*math.sin(az)*X+math.sin(el)*math.cos(az)*Y+math.cos(el)*Z)
def stroke(E,n,x,y,xx,yy,c,b,g='',dash=False,arrow=False):
 E.append(dict(kind='line',name=n,x=x,y=y,x2=xx,y2=yy,color=c,width=b,group=g,dash=dash,arrow=arrow))
def txt(E,n,t,x,y,w,fs=29,c=ink,bold=False,al='left',omml=None,g=''):
 e=dict(kind='text',name=n,x=x,y=y,w=w,h=math.ceil(1.5*fs),text=t,size=fs,color=c,bold=bold,align=al,group=g)
 if omml is not None:e['math']=omml
 E.append(e)
def m(t,s='p'):
 return '<m:r><m:rPr><m:sty m:val="'+s+'"/></m:rPr><m:t>'+str(t)+'</m:t></m:r>'
def sub(t,ind):return '<m:sSub><m:e>'+m(t,'i')+'</m:e><m:sub>'+m(ind)+'</m:sub></m:sSub>'
def exponent(s):return '<m:sSup><m:e>'+m('10')+'</m:e><m:sup>'+m('−'+str(s))+'</m:sup></m:sSup>'
def area(E,n,x,y,w,h,c,g='',kind='rect'):
 E.append(dict(kind=kind,name=n,x=x,y=y,w=w,h=h,stroke='none',fill=c,width=0,group=g))
def save(p,W,H,E,notes):
 assert len(set(e['name'] for e in E))==len(E)
 p.mkdir(parents=True,exist_ok=True)
 data=dict(width=W,height=H,elements=E,notes=notes)
 (p/'scene.json').write_text(json.dumps(data,ensure_ascii=False,separators=(',',':')),encoding='utf8')
 print(p.name,len(E),sum(len(e.get('points',[])) for e in E),sum('math' in e for e in E))
def geometry(base,p):
 d=base/'figures/F02_geometry_coverage/data'
 datum=rows(d/'geometry_members_angles.csv')
 cases=rows(d/'geometry_case_angles.csv')
 E=[];members=[]
 for code,C,xc,n in [('C006_T1',blue,179,196),('C006_T4',orange,537,120)]:
  subset=[r for r in datum if r['CaseID']==code];assert len(subset)==n
  for r in subset:
   v=[tuple(float(r[ax+q])/1000 for ax in 'XYZ') for q in 'ij']
   assert abs(math.dist(*v)-float(r['Length_mm'])/1000)<1e-9
   members.append((code,C,xc,r,[proj(x,16)for x in v]))
 ys=[y for *_,points in members for x,y in points]
 scale=795/(max(ys)-min(ys))
 for code,C,xc,r,points in members:
  (x,y),(u,v)=[(xc+scale*i,137+scale*(max(ys)-j))for i,j in points]
  stroke(E,code+'_member_'+r['ElementID'],x,y,u,v,C,2.75 if r['MemberClass']=='1' else 1.85,code)
 txt(E,'Panel_a','(a)',20,6,68,38,bold=True)
 txt(E,'Family','C006,',75,62,95,31)
 txt(E,'Geometry_controls','Parameters',138,58,492,31,omml=sub('D','b')+m(' = 24 m, ')+m('η','i')+m(' = 0.5, ')+m('N','i')+m(' = 6'))
 txt(E,'Height','Lattice height',168,965,199,31)
 txt(E,'Numerical_height','Height',369,963,128,31,omml=m('81.9 m'))
 for code,label,col,y in [('C006_T1','X3',blue,1020),('C006_T4','Λ',orange,1070)]:
  r=next(x for x in cases if x['CaseID']==code)
  lo=float(r['FaceAngleMin_deg']);hi=float(r['FaceAngleMax_deg'])
  assert abs(hi-lo)<1e-8 and int(r['Nseg'])==6
  txt(E,code+'_angle','Angle',42,y,638,32,col,omml=m(label+',  ')+sub('θ','face')+m(' = %.4f°'%lo))
 save(p,716,1136,E,'C006 geometry for Fig. S2(a). Coordinates and member classes come from geometry_members_angles.csv. Face angles come from geometry_case_angles.csv. Both orthographic projections use 25° azimuth, 16° elevation and a common length scale. Only the supplied member endpoints define joints. The blue and vermilion models contain 196 and 120 physical members, respectively. Stated angles are projections on the lattice face.')
def modes(base,p):
 d=base/'figures/F15_comparison_modes/data'
 cm=[list(map(float,s.split()))for s in (base/'code/figures/colormaps/batlow.txt').read_text('utf8').splitlines()if s.strip()]
 def col(v):
  u=v*(len(cm)-1);i=min(int(u),len(cm)-2);t=u-i
  return ''.join(f'{round(255*(a*(1-t)+b*t)):02X}'for a,b in zip(cm[i],cm[i+1]))
 def norm(x):return min(1,max(0,(math.log10(max(x,1e-7))+7)/(math.log10(.3)+7)))
 E=[];allsets=[];ys=[];count=0;caseinfo=[]
 for k,xc in [(0,259),(2500,784),(25000,1309)]:
  key='D01_N06_T1_k'+str(k)
  en={int(row['MemberID']):float(row['BendingEnergyFraction']) for row in rows(d/(key+'_member_energy.csv'))}
  assert abs(sum(en.values())-1)<1e-11 and len(en)==196
  raw=rows(d/(key+'_mode_samples.csv'))
  bymember=defaultdict(list)
  for row in raw:bymember[int(row['PhysicalMember'])].append(row)
  assert len(bymember)==196 and all(len(t)==132 for t in bymember.values())
  peak=max(math.sqrt(sum(float(r['Mode'+ax])**2 for ax in 'XYZ')) for r in raw)
  assert abs(peak-1)<1e-12
  for member,points in bymember.items():
   basepts=[];defpts=[]
   for rr in points:
    xyz=[float(rr[ax+'_mm'])/1000 for ax in 'XYZ']
    moved=[v+3*float(rr['Mode'+ax])for v,ax in zip(xyz,'XYZ')]
    a=proj(xyz,13);b=proj(moved,13)
    if basepts and float(rr['Station'])==0:
     assert math.dist(a,basepts[-1])<1e-8 and math.dist(b,defpts[-1])<1e-8
     continue
    basepts.append(a);defpts.append(b)
   assert len(defpts)==129
   ys.extend(y for a,y in basepts+defpts)
   allsets.append((key,xc,member,basepts,defpts,en[member]))
  caseinfo.append(key)
 high=max(ys)
 scale=507/(high-min(ys))
 for key,xc,member,orig,dep,fraction in allsets:
  def xy(point):return (xc+point[0]*scale,82+(high-point[1])*scale)
  a,b=xy(orig[0]),xy(orig[-1])
  dev=max(math.dist(xy(pt),(a[0]+(b[0]-a[0])*j/128,a[1]+(b[1]-a[1])*j/128))for j,pt in enumerate(orig))
  assert dev<1e-7
  stroke(E,key+'_reference_'+str(member),*a,*b,pale,1.33,key+'_undeformed')
 for key,xc,member,orig,dep,fraction in sorted(allsets,key=lambda x:x[-1]):
  pts=[(xc+a*scale,82+(high-b)*scale) for a,b in dep]
  v=norm(fraction)
  E.append(dict(kind='polyline',name=key+'_member_'+str(member),points=pts,stroke=col(v),fill='none',width=(.55+.8*v)*1600/(170*72/25.4),group=key+'_deformed'))
 txt(E,'Panel_a','(a)',21,6,72,38,bold=True)
 stroke(E,'Undeformed_key',122,32,197,32,pale,2.7)
 txt(E,'Undeformed','Undeformed',214,11,272,30)
 for j in range(8):stroke(E,'Def_key_'+str(j),593+11*j,32,604+11*j,32,col(j/7),4.6,'Mode_key')
 txt(E,'Deformed','Deformed',696,11,234,30)
 txt(E,'Spring_label','Stiffness',1110,11,131,30,ref)
 txt(E,'Units','Units',1245,9,169,30,ref,omml=m('(kN m/rad)'))
 for j,(x,name) in enumerate([(444,'Original'),(969,'2500'),(1494,'25 000')]):
  if j<2:stroke(E,'Series_key_'+str(j),x-44,458,x+44,458,ink,3.55,dash=(j==1))
  else:
   for ii,(a,b) in enumerate([(-44,-21),(-13,-9),(-1,21),(29,33),(41,46)]):stroke(E,'Series_key_2_'+str(ii),x+a,458,x+b,458,ink,3.55,'Third_key')
  txt(E,'Setting_'+str(j),name,x-89,477,178,30,ink,False,'center')
 txt(E,'Energy_fraction','Energy fraction',24,600,236,30)
 x0=263;span=1295
 for j in range(256):area(E,'Scale_'+str(j),x0+j*span/256,617,span/256+.15,13,col(j/255),'Energy_scale')
 for j,(u,stri) in enumerate([(1e-7,m('≤')+exponent(7)),(1e-5,exponent(5)),(1e-3,exponent(3)),(.1,m('0.1')),(.3,m('0.3'))]):
  x=x0+span*norm(u)
  stroke(E,'Tick_'+str(j),x,631,x,638,ink,1.9)
  txt(E,'Energy_tick_'+str(j),'Value',x-(46 if j==0 else 87 if j==4 else 66),640,132,28,ink,False,'center',stri)
 save(p,1600,701,E,'Comparison modes for D01 with six panels and X3 bracing. The source files are D01_N06_T1_k0, D01_N06_T1_k2500 and D01_N06_T1_k25000 with suffixes _mode_samples.csv and _member_energy.csv. Original, 2500 and 25000 kN m/rad restraints are shown from left to right. Each panel uses the same projection with 25° azimuth and 13° elevation. The scaled displacement is 3 m times the normalized nodal mode. Each physical member retains the 129 unique sample positions along four numerical subsegments. The shared batlow colour map and line widths use logarithmic fractions from 0.0000001 to 0.3 of total material bending energy. See colormaps for the colour table and licence. Each comparison mode is calculated using a componentwise compression envelope.')

def catalogue(base,p):
 root=base/'figures/F03_mass_certificates/data'
 f,=[r for r in rows(root/'C002_first_loss.csv') if r['Criterion']=='one_percent']
 g,=rows(root/'C002_first_loss_groups.csv')
 assert (g['EventID'],int(g['GroupID']))==(f['EventID'],1)
 s=9.3;E=[]
 txt(E,'Panel_c','(c)',14,2,60,38,bold=True)
 for j,(lab,dim,x) in enumerate([('Before','Old',20),('After','New',60)]):
  D=float(g[dim+'D_mm']);t=float(g[dim+'T_mm'])
  d=s*15.1*D/1175;di=d*(1-2*t/D);X=x*s;Y=16*s
  area(E,dim+'_outer',X-d/2,Y-d/2,d,d,orange,dim+'_section','ellipse')
  area(E,dim+'_inner',X-di/2,Y-di/2,di,di,'FFFFFF',dim+'_section','ellipse')
  txt(E,dim+'_label',lab,X-69,Y-18,138,28,al='center')
  txt(E,dim+'_diameter','Diameter',X-174,25.2*s,348,30,omml=m('D','i')+m(f' = {int(D)} mm'),al='center')
  txt(E,dim+'_wall','Thickness',X-174,30.7*s,348,30,omml=m('t','i')+m(f' = {int(t)} mm'),al='center')
 stroke(E,'Event',30.5*s,16*s,49.5*s,16*s,ink,3.5,arrow=True)
 mass=float(g['GroupMassChange_kg'])/1000
 txt(E,'Delta','Mass decrement',4*s,38*s,72*s,33,orange,al='center',omml=m('Δ')+sub('L','Λ')+m(f' = −{abs(mass):.4f} t'))
 stroke(E,'Rule',4*s,44.4*s,76*s,44.4*s,pale,1.85)
 txt(E,'Contrast','Upper contrast (%)',4*s,46.7*s,72*s,31,ref,al='center')
 a=float(f['BeforeContrastUpper_percent']);b=float(f['AfterContrastUpper_percent'])
 assert a<0<b
 txt(E,'Before_contrast','First',8*s,54*s,24*s,36,teal,al='center',omml=m('−%.4f'%abs(a)))
 txt(E,'After_contrast','Second',48*s,54*s,24*s,36,ink,al='center',omml=m('%+.4f'%b))
 stroke(E,'Move',32*s,56.6*s,48*s,56.6*s,ref,3.1,arrow=True)
 save(p,80*s,62*s,E,'Catalogue threshold for C002, first panel leg group 1 of the Λ topology. The section rings share one length scale and use the outside diameters and wall thicknesses in C002_first_loss_groups.csv. Group mass change is converted from kilograms to tonnes. The percentage endpoints come from the one_percent record in C002_first_loss.csv. The event changes the necessary catalogue screen. The qualified X3 upper mass remains fixed.')
def partition(base,p):
 checks=rows(base/'figures/F19_efficiency/data/fatigue_kernel_checks.csv')
 assert sum(int(r['Values'])for r in checks)==4890
 E=[];s=9.3
 txt(E,'Panel_c','(c)',9,0,60,38,bold=True)
 area(E,'Ground',8,77,85*s,46*s,'F2F7FA')
 stroke(E,'Sequence',69,133,69,449,teal,2.75)
 for j,yy in enumerate([133,212,291,370,449]):
  area(E,'Node_'+str(j+1),44,yy-25,50,50,teal,'Step_'+str(j+1),'ellipse')
  txt(E,'Number_'+str(j+1),str(j+1),44,yy-20,50,31,'FFFFFF',True,'center',g='Step_'+str(j+1))
 txt(E,'Pool','Pool identical positive ranges',124,112,642,32)
 txt(E,'Estimate','Estimate',124,191,125,32)
 idx=lambda c,i: '<m:sSub><m:e>'+m(c,'i')+'</m:e><m:sub>'+m(i,'i')+'</m:sub></m:sSub>'
 txt(E,'Partition','Split',241,189,61,32,omml=idx('p','j'))
 txt(E,'Bin','by compiled binning',309,191,436,32)
 txt(E,'Test','Test',124,270,71,32)
 knee='<m:sSub><m:e>'+m('S','i')+'</m:e><m:sub>'+m('k,')+m('j','i')+'</m:sub></m:sSub>'
 txt(E,'Rule','Criterion',192,266,191,32,omml=idx('u','b')+idx('z','j')+m(' &lt; ')+knee)
 txt(E,'At_boundary','at the split',394,270,205,32)
 txt(E,'Correct','Adjust the split if needed',124,349,408,32)
 txt(E,'Sum','Sum both branches or use direct bins',124,428,652,32)
 stroke(E,'Return_1',516,370,733,370,teal,3,dash=True)
 stroke(E,'Return_2',733,370,733,291,teal,3)
 stroke(E,'Return_3',733,291,600,291,teal,3,arrow=True)
 txt(E,'Recheck','Recheck',554,307,154,29,teal,al='center')
 save(p,812,518,E,'Partition for the fatigue kernel. Supplementary Information, Section S6 and equations (S58) to (S60) define the normalized range, pointwise scale and knee stress. The partition counts products strictly below the knee. Equality belongs to the high range branch. Both adjacent products are checked where defined. An unusable assignment invokes the original binary partition. The direct bin sum provides the numerical fallback. Numerical checks are supplied in fatigue_kernel_checks.csv and envelope_equivalence.csv.')
def change_test(base,p):
 d=base/'figures/F13_mass_decision_geometry/data'
 items=rows(d/'decision_geometry.csv')
 E=[];q=1.99/2.01
 txt(E,'Panel_c','(c)',23,8,63,38,bold=True)
 txt(E,'Target_mass','Reduce X3 mass',144,14,325,30)
 txt(E,'Target_bound','Raise the Λ bound',499,14,306,30)
 txt(E,'Limit_check','Compatible with the current Λ witness',895,14,694,30)
 low=sub('L','Λ');up=sub('U','X3')
 txt(E,'Mass_test','Mass condition',126,81,290,39,blue,False,'center',up+m(' ≤ ')+m('q','i')+low)
 txt(E,'Bound_test','Bound condition',475,81,310,39,teal,False,'center',low+m(' ≥ ')+up+m(' / ')+m('q','i'))
 stroke(E,'Divider',812,9,812,173,pale,2.0)
 for j,name in enumerate(['A1','A2']):
  relevant=[z for z in items if z['Level']==name];n=len(relevant)
  hits=[float(z['UpperX3OverUpperLambda'])<=q for z in relevant]
  assert all(b==(z['LowerOnlyClosureCompatible']=='True')for b,z in zip(hits,relevant))
  tally=sum(hits)
  g=name+'_block';y=77+58*j
  txt(E,name+'_label',name,896,y-3,70,30,g=g)
  area(E,name+'_total',993,y+2,380,28,'ECF2F6',g)
  area(E,name+'_compatible',993,y+2,380*tally/n,28,teal,g)
  txt(E,name+'_count','Total',1399,y-5,166,31,ink,False,'left',m(f'{tally} / {n}'),g)
 save(p,1600,193,E,'Decision conditions for a 1 % symmetric X3 mass advantage. The source table is F13_mass_decision_geometry/data/decision_geometry.csv. U denotes a qualified upper mass and L a necessary lower mass. At q = 1.99/2.01 the two equivalent tests hold the opposite bound fixed. Raising the Λ lower bound alone is compatible with the existing Λ witness if the required lower bound does not exceed that witness. A1 covers 24 matched panel counts and A2 covers eight blocks after panel selection. Each bar represents the number of compatible targets divided by its own denominator.')
def partition_rows(base,p):
 d=base/'figures/F14_directional_partition/data'
 a=rows(d/'selected_positive_trials.csv')
 st=next(z for z in rows(d/'n4_conditions.csv') if z['Method']=='angle partition')
 assert int(st['Trials'])==len(a)==41 and round(float(st['Alpha']),4)==3.0274
 labels=[(1,),(2,),(3,5),(4,),(6,),(7,),(8,),(9,13),(10,),(11,),(12,),(14,),(15,),(16,)]
 assert sorted(i for lab in labels for i in lab)==list(range(1,17))
 E=[]
 txt(E,'Panel_b','(b)',18,6,62,38,bold=True)
 area(E,'Key_full',153,21,46,26,teal,'Full_circle_key')
 txt(E,'Full_circle_text','Full circle',210,13,150,30,g='Full_circle_key')
 area(E,'Key_quadrants',426,21,46,26,blue,'Sector_key')
 txt(E,'Sector_size','Width',483,15,79,30,ink,False,'center',m('90°'),'Sector_key')
 txt(E,'Sector_name','sectors',557,13,157,30,g='Sector_key')
 x0=189;span=498;top=89;pitch=32.5
 def passing(i):
  return [(int(z['Left_deg']),int(z['Right_deg']),int(z['Level'])) for z in a if int(z['LoadCase_0All'])==i and z['Pass']=='1']
 txt(E,'Rows','Source load row IDs',0,0,312,31,ink,False,'center')
 E[-1].update(x=-115,y=top+7*pitch-22,rotation=270)
 for j,lab in enumerate(labels):
  y=top+j*pitch
  nm='Row_'+'_'.join(str(k) for k in lab)
  txt(E,nm+'_id',','.join(f'{k:02d}' for k in lab),73,y-3.5,108,28,ink,False,'center')
  match=passing(lab[0])
  assert all(passing(k)==match for k in lab)
  assert sum(v-u for u,v,_ in match)==360
  for index,(left,right,lev) in enumerate(match):
   area(E,nm+'_portion_'+str(index+1),x0+left/360*span+1.2,y+3,span*(right-left)/360-2.4,pitch-6,teal if lev==1 else blue,nm+'_sectors' if lev==2 else 'Full_rows')
 bottom=top+pitch*14+1
 stroke(E,'Vertical_axis',x0,top,x0,bottom,ink,2.15)
 stroke(E,'Horizontal_axis',x0,bottom,x0+span,bottom,ink,2.15)
 for index,deg in enumerate(range(0,361,90)):
  x=x0+span*deg/360
  txt(E,'Axis_'+str(index),str(deg),x-46,bottom+6,92,29,ink,False,'center',g='Angle_scale')
 txt(E,'Angle_axis','Wind direction (°)',x0,bottom+52,span,31,ink,False,'center')
 txt(E,'Sample_size','16 rows, 14 load vectors',x0,bottom+107,span,29,ref,False,'left')
 save(p,748,706,E,'D01 X3 with six panels and four subsegments per member. Both springs have stiffness 2500 kN m/rad. At a comparison factor of approximately 3.0274, rows 3, 4, 5, 9, 10 and 13 require subdivision into quadrants. Pairs 3 and 5, and 9 and 13 have identical input load vectors. Source row identifiers remain visible. The plotted intervals are the passing leaves in F14_directional_partition/data/selected_positive_trials.csv. The multiplier and conditions come from n4_conditions.csv. The ID grouping follows build_figure14_directional_partition.m.')
def fatigue_sites(base,p):
 d=base/'figures/F20_fatigue_sampling/data'
 a=rows(d/'sampling_results.csv')
 grids={z['MaterialPointGrid']:(int(z['Stations']),int(z['Fibres'])) for z in a}
 before=grids['inherited'];after=grids['joint-refined']
 assert before==(5,24) and after==(9,48)
 E=[]
 txt(E,'Panel_a','(a)',17,8,67,38,bold=True)
 def site(tag,x,y,old,g):
  r=5.1 if old else 2.9
  E.append(dict(kind='ellipse',name=tag,x=x-r,y=y-r,w=2*r,h=2*r,fill='FFFFFF' if old else teal,stroke=ref if old else 'none',width=1.95 if old else 0,group=g))
 site('Baseline_symbol',183,31,True,'Grid_key')
 txt(E,'Baseline_label','Baseline sites',203,12,211,30,g='Grid_key')
 site('Added_symbol',511,31,False,'Grid_key')
 txt(E,'Added_label','Added sites',534,12,202,30,g='Grid_key')
 x0=143;rg=579;y0=564;span=466
 stroke(E,'Fibre_axis',x0-27,y0-span-13,x0-27,y0+10,ink,2.15,'Fibre_scale')
 stroke(E,'Station_axis',x0-27,y0+10,x0+rg+25,y0+10,ink,2.15,'Station_scale')
 txt(E,'Fibre_angle','Fibre angle (°)',0,0,251,31,ink,False,'center')
 E[-1].update(x=-100.5,y=y0-span/2-22,rotation=270)
 for deg in range(0,361,90):
  y=y0-deg*span/360
  stroke(E,'Angle_tick_'+str(deg),x0-35,y,x0-27,y,ink,1.9,'Fibre_scale')
  txt(E,'Angle_label_'+str(deg),str(deg),44,y-19,65,28,ink,False,'center',g='Fibre_scale')
 for i in range(after[0]):
  x=x0+i*rg/(after[0]-1)
  if i in [0,4,8]:
   stroke(E,'Station_tick_'+str(i),x,y0+10,x,y0+19,ink,1.9,'Station_scale')
   txt(E,'Station_pos_'+str(i),f'{i/(after[0]-1):g}',x-48,y0+23,96,28,ink,False,'center',g='Station_scale')
  for k in range(after[1]):
   old=i%2==0 and k%2==0
   site('Station_'+str(i)+'_fibre_'+str(k),x,y0-k*span/after[1],old,'Station_'+str(i))
 txt(E,'Station_fraction','Station fraction,',242,628,212,31)
 txt(E,'Station_ratio','Position',420,628,136,32,ink,False,'left',m('x','i')+m(' / ')+m('L','i'))
 save(p,795,681,E,'The nested material point grids use five stations and 24 fibres for the baseline and nine stations and 48 fibres for joint refinement. The horizontal coordinate is the station distance divided by physical member length. Fibre angles start at zero and advance in steps of 7.5 degrees for the refined grid. Open circles mark 120 original sites. Filled points identify the 312 additional sites. Grid sizes come from F20_fatigue_sampling/data/sampling_results.csv. The angular and station indexing follow build_figure20_fatigue_sampling.m.')


if __name__=='__main__':
 base=W.parents[1]
 out=Path(sys.argv[1]) if len(sys.argv)>1 else Path.cwd()/'panel_scenes'
 geometry(base,out/'F02a')
 catalogue(base,out/'F03c')
 modes(base,out/'F15a')
 partition(base,out/'F19c')

 change_test(base,out/'F13c')
 partition_rows(base,out/'F14b')
 fatigue_sites(base,out/'F20a')
