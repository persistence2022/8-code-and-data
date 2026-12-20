from pathlib import Path
import json,csv,hashlib,argparse,tempfile
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];SOURCE=ROOT/'checks/independent'
parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path);args=parser.parse_args();OUT=args.output or Path(tempfile.mkdtemp(prefix='beam_comparison_'));OUT.mkdir(parents=True,exist_ok=True);rows=[]
for folder in sorted((SOURCE/'beam_jobs').iterdir()):
    if not folder.is_dir():continue
    e=json.loads((folder/'expected.json').read_text());job=e['job'];d=json.loads((folder/(job+'_fields.json')).read_text())['steps']['LINEAR'][-1]['fields']
    get=lambda field,node: next(x['data'] for x in d[field] if x['node']==node)
    if not e['rigid_rotation_check']:
        for ax,dof,key,k in [('k2',1,'expected_k2_global_z',e['k2_kNm_per_rad']),('k3',2,'expected_k3_global_y',e['k3_kNm_per_rad'])]:
            disp=abs(get('U',13)[2 if ax=='k2' else 1]);target=e[key]['mid_displacement_magnitude_mm']
            mom=abs(k*1e6*(get('UR',11)[dof]-get('UR',1)[dof]));mt=e[key]['end_moment_magnitude_Nmm']
            er=abs(disp-target)/target;em=abs(mom-mt)/mt
            rows.append({'job':job,'check':ax,'measured_displacement_mm':disp,'expected_displacement_mm':target,'displacement_relative_error':er,'moment_Nmm':mom,'expected_moment_Nmm':mt,'moment_relative_error':em,'pass':er<1e-5 and em<1e-5})
    else:
        err=max(abs(a-b) for a,b in zip(get('U',13),e['expected_mid_U_mm']))
        rel=max(abs(get('UR',n)[i]-get('UR',j)[i]) for n,j in [(11,1),(12,2)] for i in (1,2))
        force=max(abs(x) for field in ('RF','RM','SF','SM') for v in d.get(field,[]) for x in v['data'])
        rows.append({'job':job,'check':'common_rigid_rotation','measured_displacement_mm':get('U',13),'expected_displacement_mm':e['expected_mid_U_mm'],'displacement_relative_error':err,'moment_Nmm':force,'expected_moment_Nmm':0,'moment_relative_error':rel,'pass':err<1e-7 and rel<1e-10 and force<1e-4})
with (OUT/'independent_beam_checks.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
r={'created_utc':datetime.now(timezone.utc).isoformat(),'pass':all(x['pass'] for x in rows),'checks':len(rows),'results':rows,'method':'Analytical central-load displacement/end moment vs independent direct SPRING2/B33 Abaqus decks; common rigid rotation tests relative rather than absolute ground stiffness','warning_scope':'The supplied numerical fields contain beam displacements, forces and moments.'}
(OUT/'beam_verification_receipt.json').write_text(json.dumps(r,indent=2),encoding='utf-8');print(json.dumps(r,indent=2));assert r['pass']
