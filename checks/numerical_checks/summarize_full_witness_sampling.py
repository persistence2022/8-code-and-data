from pathlib import Path
import csv,json,hashlib,argparse,tempfile
from datetime import datetime,timezone
S=Path(__file__).resolve().parents[2]
parser=argparse.ArgumentParser();parser.add_argument('--input',type=Path,default=S/'results/mass_sampling/full_witness_sampling');parser.add_argument('--output',type=Path);args=parser.parse_args();source=args.input.resolve();d=args.output or Path(tempfile.mkdtemp(prefix='sampling_summary_'));d.mkdir(parents=True,exist_ok=True)
with (source/'scenario_results.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
assert len(rows)==144
for i,r in enumerate(rows):
    r['ScenarioRecord']=i+1
    r['GlobalDamageIncrease_pct']=float(r['GlobalDamageIncrease'])/float(r['InheritedMaxFatigueDamage'])*100
    r['AcceptanceMargin']=1+1e-6-float(r['MaxConstraintRatio'])
    r['GlobalChangedAbove1eMinus12']=float(r['GlobalDamageIncrease'])>1e-12
def write(name,a):
    with (d/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(a[0]));w.writeheader();w.writerows(a)
write('global_damage_plotdata.csv',rows);changed=[r for r in rows if r['GlobalChangedAbove1eMinus12']];write('changed_global_scenarios.csv',changed)
assert all(r['EnvelopeAccepted']=='1' for r in rows)
rec={'Pass':True,'Scenarios':144,'Cases':len(set(r['CaseID'] for r in rows)),'GlobalChangedScenariosAbove1eMinus12':len(changed),
 'CasesWithGlobalChange':len(set(r['CaseID'] for r in changed)),'MaximumGlobalIncrease_pct':max(r['GlobalDamageIncrease_pct'] for r in rows),
 'MinimumAcceptanceMargin':min(r['AcceptanceMargin'] for r in rows),'MaximumConstraintRatio':max(float(r['MaxConstraintRatio']) for r in rows),
 'AllMassesUnchanged':all(float(r['MassDifference_kg'])==0 for r in rows),'AcceptedScenarios':144,
 'SourceSHA256':hashlib.sha256((source/'scenario_results.csv').read_bytes()).hexdigest(),'FinishedUTC':datetime.now(timezone.utc).isoformat()}
(d/'summary_receipt.json').write_text(json.dumps(rec,indent=2),encoding='utf-8');print(json.dumps(rec,indent=2))
