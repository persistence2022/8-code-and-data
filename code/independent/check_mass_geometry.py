


from pathlib import Path
import csv,json,math,hashlib,datetime,collections
import argparse,tempfile
parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path);args=parser.parse_args()
ROOT=Path(__file__).resolve().parents[2];INP=ROOT/'inputs/mass';OUT=args.output or Path(tempfile.mkdtemp(prefix='mass_geometry_'));OUT.mkdir(exist_ok=True,parents=True)
def read(name):
 with (INP/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def num(r,k):return float(r[k])
metrics=collections.defaultdict(float);counts=collections.Counter();failures=[]
def check(name,actual,expected,rtol=1e-9,atol=1e-7):
 err=abs(actual-expected);metrics[name]=max(metrics[name],err/max(1,abs(expected)));counts[name]+=1
 if err>atol+rtol*abs(expected):failures.append(dict(check=name,actual=actual,expected=expected))
cat=read('catalogue');reg=read('geometry_registry');members=read('physical_members');groups=read('groups_and_bounds');nodes=read('nodes')
for s in cat:
 d=num(s,'D_mm');t=num(s,'T_mm');a=math.pi/4*(d*d-(d-2*t)**2);i=math.pi/64*(d**4-(d-2*t)**4)
 for key,val in [('Area_mm2',a),('I_mm4',i),('J_mm4',2*i),('W_mm3',2*i/d),('RadiusGyration_mm',math.sqrt(i/a)),('MassPerLength_kg_per_mm',7850e-9*a)]:check('section_'+key,num(s,key),val)
nd={(r['CaseID'],int(r['NodeID'])):[num(r,k) for k in ['X_mm','Y_mm','Z_mm']] for r in nodes}
bygroup=collections.defaultdict(list);bycase=collections.defaultdict(list)
for m in members:
 a=nd[(m['CaseID'],int(m['NodeI']))];b=nd[(m['CaseID'],int(m['NodeJ']))];dv=[b[j]-a[j] for j in range(3)];length=math.sqrt(sum(v*v for v in dv));angle=math.degrees(math.atan2(abs(dv[2]),math.hypot(dv[0],dv[1])))
 check('member_length',num(m,'Length_mm'),length);check('member_angle',num(m,'Angle3D_deg'),angle)
 for keys,xyz in [(['Xi','Yi','Zi'],a),(['Xj','Yj','Zj'],b)]:
  for k,v in zip(keys,xyz):check('member_node_coordinates',num(m,k),v)
 bygroup[(m['CaseID'],m['GroupID'])].append(m);bycase[m['CaseID']].append(m)
mass=collections.defaultdict(float);bounds=[]
for g in groups:
 ms=bygroup[(g['CaseID'],g['GroupID'])];length=sum(num(m,'Length_mm') for m in ms);longest=max(num(m,'Length_mm') for m in ms)
 check('group_total_length',num(g,'TotalMemberLength_mm'),length);check('group_maximum_length',num(g,'MaximumMemberLength_mm'),longest)
 possible=[]
 for j,s in enumerate(cat,1):
  ratio=max(num(m,'Length_mm')/num(s,'RadiusGyration_mm')/(150 if int(m['MemberClass'])==1 else 180)/.8 for m in ms)
  if ratio<=1.0001+1e-12:possible.append((num(s,'Area_mm2'),j))
 a,j=min(possible);gm=7850e-9*a*length;mass[g['CaseID']]+=gm
 check('minimum_area',num(g,'LowerArea_mm2'),a);check('minimum_section_row',num(g,'LowerSectionRow'),j,0,0);check('group_lower_mass',num(g,'LowerGroupMass_kg'),gm)
 bounds.append(dict(CaseID=g['CaseID'],GroupID=g['GroupID'],IndependentSectionRow=j,IndependentArea_mm2=a,IndependentMass_kg=gm))
for r in reg:
 raw=mass[r['CaseID']];check('case_mass_lower_bound',num(r,'LowerBound_kg'),raw-1e-12*max(1,raw));check('physical_member_count',num(r,'PhysicalMembers'),len(bycase[r['CaseID']]),0,0)

 m=next(x for x in bycase[r['CaseID']] if int(x['MemberClass'])==2);a=[num(m,k) for k in ['Xi','Yi','Zi']];b=[num(m,k) for k in ['Xj','Yj','Zj']];edge=int(r['Edge']);db=num(r,'Db_mm');eta=num(r,'Eta');top=max(num(x,'Z_mm') for x in nodes if x['CaseID']==r['CaseID'])
 faces=[]
 for f in range(1,edge+1):
  phi=(2*f-1)*math.pi/edge;n=[math.cos(phi),math.sin(phi)];t=[-n[1],n[0]]

  error=max(abs(x[0]*n[0]+x[1]*n[1]-(db/2+(db*eta-db)/2*x[2]/top)*math.cos(math.pi/edge)) for x in [a,b])
  faces.append((error,abs((b[0]-a[0])*t[0]+(b[1]-a[1])*t[1])))
 error,along=min(faces);angle=math.degrees(math.atan2(abs(b[2]-a[2]),along));check('face_angle',num(r,'ActualFaceAngle_deg'),angle)
pair=collections.defaultdict(list)
for r in reg:pair[r['FamilyID']].append(r)
for fam,rr in pair.items():
 if len(rr)!=2 or {int(x['Topology']) for x in rr}!={1,4}:failures.append({'pair':fam})
 for key in ['Db_mm','Eta','Edge','Nseg']:
  check('matched_'+key,num(rr[0],key),num(rr[1],key),0,0)
with (OUT/'mass_geometry_independent_groups.csv').open('w',newline='',encoding='utf-8') as f:w=csv.DictWriter(f,fieldnames=list(bounds[0]));w.writeheader();w.writerows(bounds)
receipt=dict(UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),Pass=not failures,Cases=len(reg),Families=len(pair),OuterBlocks=len({r['BlockID'] for r in reg}),Members=len(members),Groups=len(groups),Sections=len(cat),Checks=sum(counts.values()),Counts=dict(counts),MaximumScaledErrors=dict(metrics),Failures=failures,InputsSHA256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in INP.glob('*.csv')},Scope='Independent deterministic model/lower-bound reconstruction; neither feasible design certification nor iid statistical inference.')
(OUT/'mass_geometry_receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(receipt,indent=2))
assert not failures
