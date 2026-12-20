from pathlib import Path
from math import pi, sqrt, fsum, isclose, dist
from csv import DictReader,DictWriter
from collections import defaultdict
import argparse,json,tempfile
root=Path(__file__).resolve().parents[2]
def data(p):
 with p.open('r',encoding='utf-8-sig',newline='')as f:return list(DictReader(f))
def csvfile(p,rows):
 with p.open('w',encoding='utf8',newline='') as f:
  tab=DictWriter(f,list(rows[0]));tab.writeheader();tab.writerows(rows)
def derive(out):
 out.mkdir(exist_ok=True,parents=True)
 cfg=json.loads((root/'inputs/archive_selection.json').read_text(encoding='utf-8-sig'))
 src=root/'inputs/mass'
 cat={int(a['ID']):a for a in data(src/'catalogue.csv')}
 assert len(cat)==763
 area={};radius={}
 for i,c in cat.items():
  d,t=float(c['D_mm']),float(c['T_mm'])
  area[i]=pi*t*(d-t);radius[i]=sqrt(d*d+(d-2*t)**2)/4
  assert isclose(area[i],float(c['Area_mm2']),rel_tol=2e-13) and isclose(radius[i],float(c['RadiusGyration_mm']),rel_tol=2e-13)
 groups=defaultdict(dict);spans=defaultdict(list);nodes={}
 for n in data(src/'nodes.csv'):
  nodes[n['CaseID'],int(n['NodeID'])]=[float(n[ax+'_mm'])for ax in 'XYZ']
 for g in data(src/'groups_and_bounds.csv'):groups[g['CaseID']][int(g['GroupID'])]=g
 for e in data(src/'physical_members.csv'):
  k=e['CaseID'];j=int(e['GroupID']);a,b=[nodes[k,int(e['Node'+p])]for p in 'IJ']
  length=dist(a,b);assert isclose(length,float(e['Length_mm']),rel_tol=1e-11)
  spans[k,j].append(length)
 density=7.85e-6
 cases=[];sets=[];comparisons=[];windows={};vec=defaultdict(dict)
 for p in sorted((root/cfg['MassDirectory']).glob('*/completed.json')):
  a=json.loads(p.read_text(encoding='utf-8-sig'));k=a['CaseID'];assert k==p.parent.name and a['CommonQualified']
  n=len(groups[k]);assert n==len(a['CommonIDs'])==len(a['NominalIDs'])
  lm=[];cm=[];nm=[]
  for j in range(1,n+1):
   g=groups[k][j];length=fsum(spans[k,j]);L=max(spans[k,j]);limit=150 if int(g['MemberClass'])==1 else 180
   assert isclose(length,float(g['TotalMemberLength_mm']),rel_tol=1e-11) and isclose(L,float(g['MaximumMemberLength_mm']),rel_tol=1e-11)
   r=L/(limit*0.8*(1+1e-4+1e-12))
   sec=min((i for i in cat if radius[i]>=r),key=lambda i:(area[i],i))
   assert isclose(area[sec],float(g['LowerArea_mm2']),rel_tol=1e-11)
   c,m=a['CommonIDs'][j-1],a['NominalIDs'][j-1]
   lm.append(length*density*area[sec]);cm.append(length*density*area[c]);nm.append(length*density*area[m])
   sets.append(dict(CaseID=k,GroupID=j,Panel=g['Panel'],Class=g['MemberClass'],CommonID=c,NominalID=m,CommonGroupMass_kg=cm[-1],NominalGroupMass_kg=nm[-1]))
  low=fsum(lm);low-=1e-12*max(1,low)
  for target,val in [('LowerBound_kg',low),('CommonMass_kg',fsum(cm)),('NominalMass_kg',fsum(nm))]:
   assert isclose(a[target],val,rel_tol=1e-11),(target,k,val,a[target])
  cases.append({v:a[v]for v in ['CaseID','BlockID','Partition','Topology','Nseg','LowerBound_kg','CommonMass_kg','NominalMass_kg','CommonQualified']} |
  dict(GroupCount=n,CommonIDs=' '.join(map(str,a['CommonIDs'])),NominalIDs=' '.join(map(str,a['NominalIDs'])),Input=p.relative_to(root).as_posix(),Refined=('results/mass_sampling/full_witness_sampling/'+k+'/')))
  for level,key in [('A1',a['FamilyID']),('A2',a['BlockID'])]:
   vec[level,key].setdefault(int(a['Topology']),[]).append(a)
 assert len(cases)==48 and len(sets)==714 and len(vec)==32
 threshold=0.01;r=(2-threshold)/(2+threshold)
 old={(x['Level'],x['Key'],x['Domain']):x for x in data(root/'results/mass_analysis/contrast_intervals.csv')}
 for (level,key),t in sorted(vec.items()):
  assert {v['Nseg']for v in t[1]}=={v['Nseg']for v in t[4]}
  for domain in ['Common','Nominal']:
   lx,ux,ly,uy=[min(w[f]for w in t[top])for top in [1,4]for f in ['LowerBound_kg',domain+'Mass_kg']]
   deltaL=2*(lx-uy)/(lx+uy);deltaU=2*(ux-ly)/(ux+ly)
   a=old[level,key,domain.lower()]
   assert all(isclose(x,float(a[name]),rel_tol=1e-11,abs_tol=1e-12)for x,name in zip([deltaL,deltaU,lx,ux,ly,uy],['DeltaLower','DeltaUpper','L_X3_kg','U_X3_kg','L_Lambda_kg','U_Lambda_kg']))
   if domain=='Nominal':continue
   conservative=max(0,ux-r*ly);mandatory=max(0,ux-r*uy)
   assert 0<=mandatory<=conservative and lx<=r*ly and deltaL<=-threshold<deltaU
   comparisons.append(dict(Level=level,Case=key,L_X3_kg=lx,U_X3_kg=ux,L_Lambda_kg=ly,U_Lambda_kg=uy,Threshold=threshold,Ratio=r,MinReduction_kg=mandatory,MinReduction_pct=100*mandatory/ux,FixedLowerReduction_pct=100*conservative/ux,Target_Lambda_kg=ux/r))
 csvfile(out/'qualified_designs.csv',cases);csvfile(out/'section_vectors.csv',sets);csvfile(out/'mass_targets.csv',comparisons)
 for level in ['A1','A2']:
  q=[a for a in comparisons if a['Level']==level and a['MinReduction_kg']>0]
  print(level,len(q),[(v,min(a[v]for a in q),max(a[v]for a in q)) for v in ['MinReduction_pct','MinReduction_kg','FixedLowerReduction_pct']])
  if level=='A2':print([(a['Case'],a['MinReduction_pct']) for a in q])
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path)
 derive(parser.parse_args().output or Path(tempfile.mkdtemp(prefix='mass_targets_')))
