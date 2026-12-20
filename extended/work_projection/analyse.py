"""Compare work quotients with equilibrium-factor brackets. Standard Python 3.10+."""
from pathlib import Path
from statistics import median
import csv,sys
root=Path(__file__).resolve().parents[2]
inp=Path(sys.argv[1]).resolve()
out=Path(sys.argv[2]).resolve()
out.mkdir(exist_ok=True,parents=True)
def read(f):
    with f.open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))
def write(name,rows):
    with (out/name).open('w',encoding='utf-8',newline='') as s:
        writer=csv.DictWriter(s,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
c=read(root/'extended/mechanics/results/design_contrasts.csv')
c=[r for r in c if r['Segments']=='8' and r['Angle'] in ['30','60']]
eq={(r['CaseID'],r['Angle']):r for r in c if r['Field']=='Equilibrium'}
ll={(r['CaseID'],r['Angle_deg']):float(r['AlphaLower']) for r in read(root/'results/mechanics/common_restraint/common_factors.csv')
    if r['Segments']=='8' and all(r[x+'_kNm']=='2500' for x in ('K2','K3','ForceK2','ForceK3'))}
def key(r):return r['CaseID'],r['Angle'],r['Axis']
fixed={key(r):r for r in read(inp/'readapted.csv')}
orig={key(r):r for r in read(inp/'work.csv')}
assert fixed.keys()==orig.keys() and len(fixed)==192 and len(eq)==96
rows=[]
for k,f in sorted(fixed.items()):
    o=orig[k]
    b=ll[k[:2]]
    ref=eq[k[:2]]
    tgt='HL' if k[2]=='2' else 'LH'
    start=float(o['RitzLL'])
    assert abs(start/float(f['RitzLL'])-1)<1e-8
    first=start*(1+float(o['ElasticPct'])/100)/(1+float(o['GeometricPct'])/100)
    second=float(f['RitzFixed'])/(1+float(f['GeometricPct'])/100)
    assert abs(second/float(f['UpperFactor'])-1)<1e-9
    assert min(first,second)>=float(ref[tgt])-1e-7
    fall=int(float(ref['LLto'+tgt+'UpperPct'])<0)
    assert fall or float(ref['LLto'+tgt+'LowerPct'])>0
    rows.append(dict(CaseID=k[0],Angle=k[1],Target=tgt,AlphaLLLower=b,AlphaTarget=float(ref[tgt]),
                     ChangePct=float(ref['LLto'+tgt+'Pct']),LLModeQuotient=first,FixedModeQuotient=second,
                     LLModeMarginPct=100*(first/b-1),FixedModeMarginPct=100*(second/b-1),
                     FixedModeExcessPct=100*(second/float(ref[tgt])-1),Decrease=fall,
                     LLModeBelow=int(first<b),FixedModeBelow=int(second<b)))
write('screen.csv',rows)
for keyname in ('Decrease','LLModeBelow','FixedModeBelow'):
    print(keyname,sum(r[keyname] for r in rows))
miss=[r for r in rows if r['Decrease'] and not r['FixedModeBelow']]
print('Unresolved decreases',miss)
assert all(r['Decrease'] or not(r['LLModeBelow'] or r['FixedModeBelow']) for r in rows)
bands=read(root/'extended/bound_comparison.csv')
summary=[]
for end in ['T1','T4']:
    sample=[r for r in eq.values() if r['CaseID'].endswith(end)]
    falls=[-float(r[i+'Pct']) for r in sample for i in ['LLtoHL','LLtoLH','HLtoHH','LHtoHH'] if float(r[i+'UpperPct'])<0]
    diffs=[abs(100*(float(r['LH'])/float(r['HL'])-1)) for r in c if r['CaseID'].endswith(end) and r['Field'] in ('FixedLL','FixedHH')]
    bounds=[float(r['MidLower']) for r in bands if r['Segments']=='8' and r['CaseID'].endswith(end)]
    assert len(diffs)==len(bounds)==96 and len(sample)==48
    summary.append(dict(Layout=sample[0]['Layout'],Steps=4*len(sample),Falls=len(falls),MedianFallPct=median(falls),LargestFallPct=max(falls),
                        OverHalfPct=sum(x>0.5 for x in falls),OverOnePct=sum(x>1 for x in falls),
                        MaxAbsMixedDiffPct=max(diffs),MinMidBoundPct=min(bounds),MedianMidBoundPct=median(bounds),MaxMidBoundPct=max(bounds)))
write('layout.csv',summary)
print(summary)
print('Product and additive errors within 0.01 percentage point',sum(abs(float(r['ProductErrorPct'])-float(r['AdditiveErrorPct']))<.01 for r in eq.values()))
for src in ['members','readapted_members']:
    take=[r for r in read(inp/(src+'.csv')) if key(r)==('D02_N06_T1','30','2')]
    for cls in ('1','2','3'):
        print(src,cls,*(sum(float(r[col]) for r in take if r['Class']==cls) for col in ('BendingPct','WorkPct')))
p=read(root/'extended/modal_study/path.csv')
test=[v for v in p if float(v['t']) not in (0,.5,1)]
assert len(test)==72
for size in ['Two','Three']:
    errors=[float(v[size+'ModeErrorPct']) for v in test]
    print(size,median(errors),max(errors),sum(v>5 for v in errors))
print('Improved',sum(float(v['TwoModeErrorPct'])>float(v['ThreeModeErrorPct']) for v in test))
refined=read(inp/'refined.csv')
for r in refined:
    print(r['RitzSegments'],r['UpperFactor'],float(r['UpperFactor'])<ll[(r['CaseID'],r['Angle'])])
