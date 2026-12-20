from pathlib import Path
import csv, math, statistics as st, sys
import argparse
parser=argparse.ArgumentParser(description='Assemble the additional numerical tables. Python 3.12, standard library.')
parser.add_argument('root',type=Path,nargs='?',default=Path(__file__).resolve().parents[1])
parser.add_argument('--inputs',type=Path,default=Path(__file__).resolve().parent,help='Parent of midpoint, budget and polygon')
parser.add_argument('--output',type=Path,required=True,help='New comparison folder outside the data package')
args=parser.parse_args()
b=args.inputs.resolve()
d=args.root.resolve()
dest=args.output.resolve()
if dest.is_relative_to(d):raise ValueError('Choose a destination outside the data archive.')
dest.mkdir(parents=True,exist_ok=True)
def read(f):
 with f.open(encoding='utf-8-sig') as h:return list(csv.DictReader(h))
def output(name,data):
 with (dest/name).open('w',encoding='utf8',newline='') as h:
  wr=csv.DictWriter(h,fieldnames=data[0]);wr.writeheader();wr.writerows(data)
def stats(v):return tuple(round(f(v),6) for f in (min,st.median,max))
factors=read(d/'results/mechanics/common_restraint/common_factors.csv')
f={tuple([r['CaseID']]+[int(r[x]) for x in ['Segments','Angle_deg','K2_kNm','K3_kNm','ForceK2_kNm','ForceK3_kNm']]):(float(r['AlphaLower']),float(r['AlphaUpper'])) for r in factors}
comp=[]
for file in sorted((b/'midpoint').glob('m*.csv')):
 for r in read(file):
  i=r['CaseID'];n=int(r['Segments']);t=int(r['Angle_deg']);k=int(r['ForceK']);L,H=2500,25000
  a,x,y,z=[f[i,n,t,u,v,k,k] for u,v in [(L,L),(H,L),(L,H),(H,H)]]
  m=(float(r['Lower']),float(r['Upper']))
  def gm(q):return 100*(2*m[q]/(x[1-q]+y[1-q])-1)
  def g(q):return 100*((a[q]+z[q])/(x[1-q]+y[1-q])-1)
  assert gm(1)>=g(0)>0
  comp.append(dict(CaseID=i,Segments=n,Angle=t,Field=k,CornerLower=g(0),CornerUpper=g(1),MidLower=gm(0),MidUpper=gm(1),GainLowerPP=gm(0)-g(1),GainUpperPP=gm(1)-g(0),Residual=float(r['StaticResidual'])))
if comp:
 output('bound_comparison.csv',comp)
 for n in [4,8]:
  v=[r for r in comp if r['Segments']==n]
  if v:
   print('mid',n,len(v),*(stats([r[key] for r in v]) for key in ['CornerLower','MidLower','GainLowerPP']),sum(r['GainLowerPP']>0 for r in v),'resid',max(r['Residual'] for r in v))
   for k in [2500,25000]:print('force',k,stats([r['MidLower'] for r in v if r['Field']==k]))
  if len(v)==192:assert len({(r['CaseID'],r['Angle'],r['Field']) for r in v})==192
 if len(comp)==384:
  dif=[abs(r['MidLower']-s['MidLower']) for r in comp if r['Segments']==4 for s in comp if s['Segments']==8 and all(r[z]==s[z] for z in ['CaseID','Angle','Field'])]
  assert len(dif)==192;print('mesh delta',max(dif))
p={}
for file in sorted((b/'polygon').glob('p*.csv')):
 r=read(file)[0];k=r['CaseID'],int(r['Segments'])
 x=(float(r['OuterLower']),float(r['InnerUpper']))
 assert x[1]>=x[0]>0
 p.setdefault(k,{})[int(r['K2']),int(r['K3'])]=x
env=[]
for (i,n),u in p.items():
 if len(u)!=4:continue
 a,x,y,z=[u[c] for c in [(2500,2500),(25000,2500),(2500,25000),(25000,25000)]]
 def pc(r):return 100*(r-1)
 def err(q):return pc(x[q]*y[q]/(a[1-q]*z[1-q]))
 row=dict(CaseID=i,Segments=n)
 for v,key in zip([a,x,y,z],['LL','HL','LH','HH']):
  for j,label in enumerate(['Lo','Hi']):row[key+label]=v[j]
  row[key+'WidthPct']=pc(v[1]/v[0])
 for j,label in enumerate(['Lo','Hi']):
  row['ProdError'+label]=err(j);row['Gain'+label]=pc(z[j]/a[1-j])
  row['Axis2'+label]=pc(x[j]/a[1-j]);row['Axis3'+label]=pc(y[j]/a[1-j])
 env.append(row)
 print('env',i,n,*[round(v,5) for v in list(row.values())[2:]])
if env:output('envelope_comparison.csv',env)
budget=[]
for file in sorted((b/'budget').glob('*.csv')):
 cases=[q for q in read(file) if int(q['ChargedCall'])]
 i,order=file.stem.rsplit('_',1)
 orig=read(next((d/'results/mass').glob('formal_*/'+i+'/commonRoleSmall_trace.csv')))
 orig=[x for x in orig if int(x['ChargedCall'])]
 if order=='forward':
  assert len(orig)==32
  for v,w in zip(orig,cases[:32]):assert v['SectionIDs']==w['SectionIDs'] and math.isclose(float(v['Mass_kg']),float(w['Mass_kg']),rel_tol=1e-10)
 best=lambda n:min(float(v['Mass_kg']) for v in cases[:n] if int(v['Feasible']))
 budget.append(dict(CaseID=i,Order=order,Calls=len(cases),Mass32=best(32),Mass64=best(64),MassEnd=best(128),ReductionPct=100*(1-best(128)/best(32))))
if budget:output('budget_comparison.csv',budget)
print('Counts',len(comp),len(env),len(budget))


if (len(comp),len(env),len(budget))!=(384,8,8):
 raise ValueError('Incomplete campaign. The distributed comparison requires 384 midpoint records, 8 directional envelopes and 8 sizing runs.')
