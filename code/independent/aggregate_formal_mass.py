


from pathlib import Path
import csv,json,math,hashlib,datetime,collections,argparse
root=Path(__file__).resolve().parents[2]
parser=argparse.ArgumentParser()
parser.add_argument('--input',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
parser.add_argument('--comparison',type=Path,default=root/'results/mass_analysis')
args=parser.parse_args()
source=args.input.resolve();out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
selection=json.loads((root/'inputs/archive_selection.json').read_text())
run=root/selection['MassDirectory']
audit=json.loads((source/'formal_mass_record_receipt.json').read_text(encoding='utf-8-sig'))
assert audit['Pass'] and audit['Cases']==48 and audit['FailureCount']==0
assert audit['Context']==selection['MassContext'] and audit['Run']==run.name
if not audit.get('ArchivedInput', True):
 assert (run/'evaluation_receipt.json').exists(), 'Incomplete run'

def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
src=read(source/'formal_mass_independent_summary.csv');rows=[];panels=[]
assert len(src)==len({v['CaseID'] for v in src})==48
assert len({v['BlockID'] for v in src if v['Partition']=='evaluation'})==4
ledger={row['RelativePath']:row['SHA256'] for row in read(root/'package_files.csv')}
for v in src:
 case=(run/v['CaseID']/'completed.json').resolve()
 assert case.is_relative_to(run.resolve())
 assert hashlib.sha256(case.read_bytes()).hexdigest()==ledger[case.relative_to(root).as_posix()]
 rec=json.loads(case.read_text(encoding='utf-8-sig'))
 assert all(v[t]==rec[t] for t in ['CaseID','Partition','BlockID','FamilyID'])
 assert rec['Context']==audit['Context']
 for t in ('Topology','Nseg','LowerBound_kg','NominalMass_kg','CommonMass_kg','CommonQualified','SearchCalls','NominalValidationCalls','QualificationEnvelopeCalls'):
  assert math.isclose(float(v[t]),float(rec[t]),rel_tol=1e-12,abs_tol=1e-10), (t,v[t],rec[t])
def upper(r,domain):return float(r['NominalMass_kg'] if domain=='nominal' else r['CommonMass_kg']) if domain=='nominal' or r['CommonQualified']=='1' else math.inf
def contrast(level,key,block,partition,domain,lx,ux,ll,ul,nx,nl):
 low=-2. if math.isinf(ul) else 2*(lx-ul)/(lx+ul)
 high=2. if math.isinf(ux) else 2*(ux-ll)/(ux+ll)
 witnessed=math.isfinite(ux) and math.isfinite(ul)
 point=2*(ux-ul)/(ux+ul) if witnessed else math.nan
 decision='unresolved' if not witnessed else 'supported' if high<=-.01 else 'refuted' if low>-.01 else 'unresolved'
 return dict(Level=level,Key=key,BlockID=block,Partition=partition,Domain=domain,N_X3=nx,N_Lambda=nl,L_X3_kg=lx,U_X3_kg=ux,L_Lambda_kg=ll,U_Lambda_kg=ul,DeltaLower=low,DeltaUpper=high,IncumbentDelta=point,BothFeasible=witnessed,Decision=decision)
families=collections.defaultdict(list);blocks=collections.defaultdict(list)
for r in src:families[r['FamilyID']].append(r);blocks[r['BlockID']].append(r)
for family,rr in sorted(families.items()):
 assert len(rr)==2;x=next(r for r in rr if r['Topology']=='1');l=next(r for r in rr if r['Topology']=='4')
 assert x['Nseg']==l['Nseg']
 for domain in ['nominal','common']:rows.append(contrast('A1',family,x['BlockID'],x['Partition'],domain,float(x['LowerBound_kg']),upper(x,domain),float(l['LowerBound_kg']),upper(l,domain),int(x['Nseg']),int(l['Nseg'])))
for block,rr in sorted(blocks.items()):
 for domain in ['nominal','common']:
  values={}
  for topo in ['1','4']:
   tt=[r for r in rr if r['Topology']==topo];assert len(tt)==3
   low=min(tt,key=lambda r:float(r['LowerBound_kg']));up=min(tt,key=lambda r:upper(r,domain));values[topo]=(float(low['LowerBound_kg']),upper(up,domain),int(up['Nseg']))
   panels.append(dict(BlockID=block,Partition=rr[0]['Partition'],Domain=domain,Topology=int(topo),LowerMinN=int(low['Nseg']),UpperWitnessN=int(up['Nseg']),Lower_kg=float(low['LowerBound_kg']),Upper_kg=upper(up,domain),WitnessCaseID=up['CaseID'],AllowedCounts=';'.join(str(n) for n in sorted(int(r['Nseg']) for r in tt))))
  assert sorted(r['Nseg'] for r in rr if r['Topology']=='1')==sorted(r['Nseg'] for r in rr if r['Topology']=='4')
  x=values['1'];l=values['4'];rows.append(contrast('A2',block,block,rr[0]['Partition'],domain,x[0],x[1],l[0],l[1],x[2],l[2]))
def write(name,rs):
 with (out/name).open('w',newline='',encoding='utf-8-sig') as f:w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
write('formal_mass_independent_contrasts.csv',rows);write('formal_mass_independent_panel_choices.csv',panels)
truth=read(args.comparison/'contrast_intervals.csv');lookup={(r['Level'],r['Key'],r['Domain']):r for r in truth};errors=[];maximum=0
for r in rows:
 q=lookup[(r['Level'],r['Key'],r['Domain'])]
 for name in ['L_X3_kg','U_X3_kg','L_Lambda_kg','U_Lambda_kg','DeltaLower','DeltaUpper','IncumbentDelta']:
  actual=r[name];target=float(q[name]);err=abs(actual-target);maximum=max(maximum,err/max(1,abs(target)))
  if err>1e-8+1e-12*abs(target):errors.append(dict(key=r['Key'],domain=r['Domain'],field=name,actual=actual,target=target))
 for name in ['Decision','Partition','BlockID']:
  if str(r[name])!=q[name]:errors.append(dict(key=r['Key'],field=name))
 assert r['BothFeasible']==(q['BothFeasible']=='True')
assert len(lookup)==len(rows)
paneltruth=read(args.comparison/'panel_choices.csv');pl={(r['BlockID'],r['Domain'],int(r['Topology'])):r for r in paneltruth}
for r in panels:
 q=pl[(r['BlockID'],r['Domain'],r['Topology'])]
 for name in ['LowerMinN','UpperWitnessN']:
  if r[name]!=int(q[name]):errors.append(dict(key=r['BlockID'],field=name))
 if r['AllowedCounts']!=q['AllowedCounts'] or r['WitnessCaseID']!=q['WitnessCaseID']:errors.append(dict(key=r['BlockID'],field='allowed-set/witness'))
decisions=[]
for level in ['A1','A2']:
 for domain in ['nominal','common']:
  rr=[r for r in rows if r['Level']==level and r['Domain']==domain and r['Partition']=='evaluation'];counts=collections.Counter(r['Decision'] for r in rr)
  uniform='supported' if all(r['Decision']=='supported' for r in rr) else 'refuted' if any(r['Decision']=='refuted' for r in rr) else 'unresolved'
  decisions.append(dict(Level=level,Domain=domain,EvaluationComparisons=len(rr),OuterUnits=len({r['BlockID'] for r in rr}),Supported=counts['supported'],Refuted=counts['refuted'],Unresolved=counts['unresolved'],UniformDecision=uniform))
write('formal_mass_independent_decisions.csv',decisions)

inputs=[source/'formal_mass_independent_summary.csv',args.comparison/'contrast_intervals.csv',args.comparison/'panel_choices.csv',Path(__file__)]
manifest={str(p.resolve()):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
rec=dict(RecordedUTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),Pass=not errors,Contrasts=len(rows),PanelChoices=len(panels),MaximumScaledDifferenceFromRoot=maximum,Errors=errors,EvaluationDecisions=decisions,InputSHA256=manifest,FreshFiniteElementCalls=0,OriginalExecutionSourcesRevalidated=False,Scope='Independent interval reconstruction from native record audit values and comparison with retained interval tables.')
(out/'formal_mass_aggregation_receipt.json').write_text(json.dumps(rec,indent=2),encoding='utf-8');print(json.dumps(rec,indent=2));assert rec['Pass']
