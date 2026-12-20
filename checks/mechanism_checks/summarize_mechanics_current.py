
import argparse
import csv, hashlib, json, math, statistics
from pathlib import Path
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
parser=argparse.ArgumentParser()
parser.add_argument('--input',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
SOURCE=args.input.resolve()
OUT=args.output.resolve()
OUT.mkdir(parents=True,exist_ok=True)
if SOURCE==OUT and SOURCE.name=='formal_f8a8b287a85ab3e6':
    raise ValueError('Choose a new output directory for retained evidence')
def selected(name):
    p=OUT/name
    return p if p.exists() else SOURCE/name

def read(name):
    with selected(name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def write(name, rows):
    with (OUT/name).open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows(rows)

def val(row, key): return float(row[key])

T=read('states.csv'); P=[r for r in T if r['Group']=='primary']
index={(r['CaseID'],val(r,'AngleDeg'),val(r,'K2_kNm'),val(r,'K3_kNm'),r['ForceField']):r for r in P}
ratios=[]
for field in ['own','P0']:
    for angle in [30,60]:
        for k2 in [250,1000,2500,10000,100000]:
            for k3 in [250,1000,2500,10000,100000]:
                x=index[('C005_T1',angle,k2,k3,field)]; l=index[('C005_T4',angle,k2,k3,field)]
                ratios.append(dict(AngleDeg=angle,K2_kNm=k2,K3_kNm=k3,ForceField=field,
                    X3Factor=val(x,'ExactLowerFactor'),LambdaFactor=val(l,'ExactLowerFactor'),
                    X3ToLambdaFactorRatio=val(x,'ExactLowerFactor')/val(l,'ExactLowerFactor'),
                    X3Class=int(x['ExactDominantClass']),LambdaClass=int(l['ExactDominantClass']),
                    X3M2Fraction=val(x,'ExactGlobalM2Fraction'),LambdaM2Fraction=val(l,'ExactGlobalM2Fraction')))
write('primary_topology_ratios.csv',ratios)

paths=read('spectral_path_modes.csv'); overlaps=read('spectral_path_correspondence.csv'); exchanges=[]
for case in ['C005_T1','C005_T4']:
    for angle in [30,60]:
        q=sorted([r for r in paths if r['CaseID']==case and val(r,'AngleDeg')==angle and r['OrderedRank']=='1'],key=lambda r:val(r,'PathIndex'))
        for a,b in zip(q[:-1],q[1:]):
            if a['DiscreteCorrespondenceLabel']==b['DiscreteCorrespondenceLabel']: continue
            o=next(r for r in overlaps if r['CaseID']==case and val(r,'AngleDeg')==angle and val(r,'NextIndex')==val(b,'PathIndex'))
            exchanges.append(dict(CaseID=case,AngleDeg=angle,K3Low=val(a,'K3_kNm'),K3High=val(b,'K3_kNm'),
                PreviousLabel=int(a['DiscreteCorrespondenceLabel']),NextLabel=int(b['DiscreteCorrespondenceLabel']),
                PreviousMember=int(a['DominantMember']),NextMember=int(b['DominantMember']),
                PreviousM2Fraction=val(a,'GlobalM2BendingFraction'),NextM2Fraction=val(b,'GlobalM2BendingFraction'),
                FirstToFirstMAC=val(o,'AdjacentFirstToFirstMAC'),MatchedCriticalModeMAC=val(o,'MatchedCriticalModeMAC'),
                FirstTwoSubspaceMinimumCosineSquared=val(o,'FirstTwoSubspaceMinimumCosineSquared')))
write('discrete_critical_mode_exchanges.csv',exchanges)

slice_rows=read('two_slice_upper_bound.csv'); gaps={}
for case in ['C005_T1','C005_T4']:
    q=[val(r,'RelativeUpperGap') for r in slice_rows if r['CaseID']==case and r['InteriorOfHighBoundary'].lower() in ('true','1')]

    gaps[case]=dict(Count=len(q),Minimum=min(q),Median=statistics.median(q),Maximum=max(q))

summary=dict(Schema=1,UTC=datetime.now(timezone.utc).isoformat(),
    Scope='Fixed-section LC3 physical-spring study at thirty and sixty degrees. Each design retains its qualified section assignment.',
    PrimaryStates=len(P),

    SliceUpperGaps=gaps,DiscreteCriticalExchanges=exchanges,
    PrimaryRatioRange={field:dict(Minimum=min(r['X3ToLambdaFactorRatio'] for r in ratios if r['ForceField']==field),Maximum=max(r['X3ToLambdaFactorRatio'] for r in ratios if r['ForceField']==field)) for field in ['own','P0']},
    CrossShapePairs=read('cross_shape_comparison.csv'))
if selected('local_sensitivity_counterfactual.csv').exists():
    summary['Posthoc']=True
    summary['LocalSensitivity']=read('local_sensitivity_counterfactual.csv')
    summary['NearMultipleModes']=read('near_multiple_mode_diagnostics.csv')
files=[p for p in OUT.glob('*.csv')]+[Path(__file__)]
summary['EvidenceHashes']={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
(OUT/'report_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'FormalStates':len(T),'PrimaryRatios':len(ratios),'DiscreteExchanges':len(exchanges),'PosthocComplete':'Posthoc' in summary,'SliceUpperGaps':gaps},indent=2))
