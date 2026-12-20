


from pathlib import Path
import csv,math,json,collections,hashlib,datetime
import numpy as np
import argparse,tempfile
parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path);args=parser.parse_args()
root=Path(__file__).resolve().parents[2];out=args.output or Path(tempfile.mkdtemp(prefix='axes_'));out.mkdir(parents=True,exist_ok=True)
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
mem=read(root/'inputs/mass/physical_members.csv');rel=read(root/'checks/independent/geometry_release_input.csv');registry={r['CaseID']:r for r in read(root/'inputs/mass/geometry_registry.csv')};lookup={(r['CaseID'],int(r['PhysicalMember'])):r for r in rel};rows=[];endrows=[]
for r in mem:
 case=r['CaseID'];m=int(r['ElementID']);release=lookup[(case,m)];v=np.array([float(r[k]) for k in ['Xj','Yj','Zj']])-np.array([float(r[k]) for k in ['Xi','Yi','Zi']]);x=v/np.linalg.norm(v);zcomponent=abs(float(x[2]));switched=zcomponent>.95;reference=np.array([1.,0,0] if switched else [0.,0,1.]);y=np.cross(reference,x);y/=np.linalg.norm(y);z=np.cross(x,y);z/=np.linalg.norm(z);R=np.vstack([x,y,z]);assert np.linalg.norm(R@R.T-np.eye(3))<1e-12 and np.linalg.det(R)>.999999999999


 y0=np.cross(np.array([0.,0,1.]),x);deviation=math.nan
 if np.linalg.norm(y0)>1e-12:y0/=np.linalg.norm(y0);deviation=math.degrees(math.acos(min(1,max(0,abs(float(y@y0))))))
 base=dict(CaseID=case,BlockID=registry[case]['BlockID'],Partition=registry[case]['Partition'],Topology=int(registry[case]['Topology']),Nseg=int(registry[case]['Nseg']),MemberID=m,MemberClass=int(r['MemberClass']),Panel=int(r['Panel']),AbsLocalXGlobalZ=zcomponent,SwitchThreshold=.95,SignedDistanceFromSwitch=zcomponent-.95,ReferenceAxis='global-X' if switched else 'global-Z',Inclination3D_deg=float(r['Angle3D_deg']),M2AxisDeviationFromZReference_deg=deviation,M2AxisX=float(y[0]),M2AxisY=float(y[1]),M2AxisZ=float(y[2]),M3AxisX=float(z[0]),M3AxisY=float(z[1]),M3AxisZ=float(z[2]),M2ReleaseI=int(release['M2ReleaseI']),M2ReleaseJ=int(release['M2ReleaseJ']))
 rows.append(base)
 for end,dof in [('I',5),('J',11)]:
  if release['M2Release'+end]=='1':endrows.append(dict(**base,End=end,LocalM2DOF=dof,OriginalM3Released=int(release['M3Release'+end]),OriginalTorsionReleased=int(release['TorsionRelease'+end])))
def write(name,rs):
 with (out/name).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
write('local_axes_all_members.csv',rows);write('local_axes_connection_endpoints.csv',endrows)
summary=[]
for case,reg in registry.items():
 ms=[x for x in rows if x['CaseID']==case];es=[x for x in endrows if x['CaseID']==case];switch=[x for x in es if x['ReferenceAxis']=='global-X']
 summary.append(dict(CaseID=case,BlockID=reg['BlockID'],Partition=reg['Partition'],Topology=reg['Topology'],Nseg=reg['Nseg'],Members=len(ms),ConnectionEndpoints=len(es),SwitchedConnectionEndpoints=len(switch),SwitchedBraceEndpoints=sum(x['MemberClass']==2 for x in switch),SwitchedCrossbarEndpoints=sum(x['MemberClass']==3 for x in switch),MinEndpointAbsZ=min(x['AbsLocalXGlobalZ'] for x in es),MaxEndpointAbsZ=max(x['AbsLocalXGlobalZ'] for x in es),MinEndpointDistanceToSwitch=min(abs(x['SignedDistanceFromSwitch']) for x in es),MaxM2AxisDeviation_deg=max(x['M2AxisDeviationFromZReference_deg'] for x in es)))
write('local_axes_case_summary.csv',summary)
switchedcases=[x['CaseID'] for x in summary if x['SwitchedConnectionEndpoints']]
rec=dict(RecordedUTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),Cases=len(summary),Members=len(rows),ConnectionEndpoints=len(endrows),SwitchedConnectionEndpoints=sum(x['ReferenceAxis']=='global-X' for x in endrows),CasesWithSwitchedConnectionEndpoints=switchedcases,MinEndpointDistanceToThreshold=min(abs(x['SignedDistanceFromSwitch']) for x in endrows),SwitchInclination_deg=math.degrees(math.asin(.95)),AllEndpointOriginalM3Rigid=all(x['OriginalM3Released']==0 for x in endrows),Scope='Input geometry and release verification. The global-X branch includes leg members whose M2 endpoints remain unchanged. Isotropic two-axis springs are invariant under transverse-axis rotation. The original M2-release/M3-rigid scenario is anisotropic.',InputsSHA256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [root/'inputs/mass/physical_members.csv',root/'checks/independent/geometry_release_input.csv']})
(out/'local_axes_receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2))
