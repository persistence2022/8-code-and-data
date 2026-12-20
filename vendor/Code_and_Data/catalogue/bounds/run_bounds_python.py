




from pathlib import Path
from collections import defaultdict
from datetime import datetime, timezone
import argparse, csv, hashlib, json, math, platform, sys, time
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
PROTOCOL=HERE.parent/'protocol/bounds_protocol_initial.json'
BASE=ROOT/'research/data/reference_results/bound_decomposition_initial'

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def write(p,rows):
    with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
def num(r,k): return float(r[k])
def delta(a,b): return 2*(a-b)/(a+b)
def relative(a,b): return abs(a-b)/max(1,abs(a),abs(b))

def catalogue():

    rows=[]
    for D in range(50,3751,25):
        n=3 if D<=500 else 6
        thickness=sorted(set(max(1,math.floor(D/50+(D/35-D/50)*j/(n-1)+.5)) for j in range(n)))
        for t in thickness:
            if t<D/2 and 35-1e-12<=D/t<=50+1e-12:
                d=D-2*t; A=math.pi/4*(D*D-d*d); I=math.pi/64*(D**4-d**4)
                rows.append((A,I,D,t,math.sqrt(I/A)))
    rows.sort()
    return [dict(CatalogueRow=i+1,D_mm=s[2],T_mm=s[3],Area_mm2=s[0],I_mm4=s[1],RadiusGyration_mm=s[4]) for i,s in enumerate(rows)]

def run(out,compare=None):
    start=time.perf_counter(); started=datetime.now(timezone.utc).isoformat()
    p=json.loads(PROTOCOL.read_text(encoding='utf-8-sig')); out.mkdir(parents=True,exist_ok=True)
    protocol_sha=sha(PROTOCOL)
    reads=[PROTOCOL,BASE/'member_components.csv',BASE/'group_components.csv',BASE/'case_components.csv',ROOT/'research/data/derived/baseline_certificates.csv',ROOT.parents[1]/'inputs/inherited_prediction/results/confirmatory_initial/case_comparison.csv']
    hashes={str(x.relative_to(ROOT.parents[1])):sha(x) for x in reads}

    (out/'execution_start.json').write_text(json.dumps(dict(StartedUTC=started,ProtocolSHA256=protocol_sha,SourceSHA256=sha(__file__),InputSHA256=hashes,Status='started-not-yet-validated'),indent=2),encoding='utf-8')
    members=read(BASE/'member_components.csv'); group_ref=read(BASE/'group_components.csv'); case_ref=read(BASE/'case_components.csv')
    certs=read(ROOT/'research/data/derived/baseline_certificates.csv'); comp=read(ROOT.parents[1]/'inputs/inherited_prediction/results/confirmatory_initial/case_comparison.csv')
    reference={r['CaseID']:r for r in case_ref}; cases=sorted(reference); comparison={r['CaseID']:r for r in comp}
    cat=catalogue(); area=np.array([r['Area_mm2'] for r in cat]); radius=np.array([r['RadiusGyration_mm'] for r in cat])
    assert len(cat)==763 and len(cases)==80 and len(certs)==40
    rho=7850e-9; threshold=1+p['acceptance_tolerance']+p['lower_relaxation_ratio_slack']; guard=p['scalar_mass_guard_relative']
    gm=defaultdict(list)
    for r in members: gm[(r['CaseID'],int(r['GroupID']))].append(r)
    inputs=[]; casegroups=defaultdict(list)
    for (case,g),mm in sorted(gm.items()):
        row=dict(CaseID=case,GroupID=g,TotalLength_mm=sum(num(m,'Length_mm') for m in mm),Q_mm=max(num(m,'EffectiveLengthFactor')*num(m,'Length_mm')/num(m,'SlendernessLimit') for m in mm),Members=len(mm))
        inputs.append(row); casegroups[case].append(row)
    arrays={c:(np.array([r['TotalLength_mm'] for r in casegroups[c]]),np.array([r['Q_mm'] for r in casegroups[c]])) for c in cases}
    def bound(case,u):
        length,q=arrays[case]
        eligible=(q[:,None]/radius[None,:]/u)<=threshold
        assert np.all(np.any(eligible,axis=1))
        index=np.argmax(eligible,axis=1)
        group_mass=rho*length*area[index]
        raw=float(np.sum(group_mass)); lower=max(0,raw-guard*max(1,raw))
        return lower,raw,index,group_mass
    checks=[]
    def ck(name,ok,value=''):
        checks.append(dict(Check=name,Pass=bool(ok),Value=value))
        if not ok: raise AssertionError(name+': '+str(value))
    ck('record_counts',len(members)==9610 and len(gm)==825)
    group_ref={(r['CaseID'],int(r['GroupID'])):r for r in group_ref}
    witness=[]; baseline=[]
    for case in cases:
        r=reference[case]; cr=comparison[case]; L,raw,ix,mass=bound(case,.8)
        ck('baseline_lower_'+case,relative(L,num(r,'GuardedCatalogue_kg'))<1e-11,relative(L,num(r,'GuardedCatalogue_kg')))
        ck('baseline_upper_table_'+case,relative(num(r,'ObservedUpper_kg'),num(cr,'BestMass_kg'))<1e-12)
        ck('archived_qualification_flag_'+case,cr['Status']=='verified-budget-best' and int(cr['FineFeasibleStarts'])>=1)
        for j,g in enumerate(casegroups[case]):
            gr=group_ref[(case,g['GroupID'])]
            ck('catalogue_row_'+case+'_'+str(g['GroupID']),ix[j]+1==int(gr['SelectedCatalogueRow']))
        U=num(r,'ObservedUpper_kg'); selected=ROOT/'research/data/derived/selected_designs'/(case+'.mat')
        witness.append(dict(CaseID=case,FamilyID=r['FamilyID'],Topology=r['Topology'],ArchivedUpper_kg=U,UpperComparisonGuard_kg=guard*max(1,U),GuardedUpper_kg=U+guard*max(1,U),ArchivedStatus=cr['Status'],BestJobID=cr['BestJobID'],SelectedVectorSHA256=sha(selected),Qualification='fixed design qualified at the reference target'))
        hashes[str(selected.relative_to(ROOT.parents[1]))]=sha(selected)
        baseline.append(dict(CaseID=case,RebuiltRaw_kg=raw,ReferenceRaw_kg=num(r,'RawCatalogue_kg'),RebuiltLower_kg=L,ReferenceLower_kg=num(r,'GuardedCatalogue_kg'),RelativeError=relative(L,num(r,'GuardedCatalogue_kg'))))
    upper={r['CaseID']:r['GuardedUpper_kg'] for r in witness}
    grid=[]; lookup={}
    for u in p['parameter_grid']:
        for case in cases:
            L,raw,ix,mass=bound(case,u); U=upper[case]; r=reference[case]
            row=dict(CaseID=case,FamilyID=r['FamilyID'],Topology=int(r['Topology']),Nseg=int(r['Nseg']),u_g=u,RawLower_kg=raw,GuardedLower_kg=L,GuardedArchivedUpper_kg=U,UpperToLowerGap=U/L-1,LowerToUpperRatio=L/U,SelectedCatalogueRows=';'.join(str(i+1) for i in ix))
            grid.append(row); lookup[(case,u)]=row
    for case in cases:
        ll=[lookup[(case,u)]['GuardedLower_kg'] for u in p['parameter_grid']]
        ck('lower_monotone_'+case,all(b<=a+1e-6 for a,b in zip(ll,ll[1:])))
        ck('all_bounds_below_archived_upper_'+case,all(v<=upper[case] for v in ll))
    families=sorted(certs,key=lambda r:r['FamilyID']); pairgrid=[]; summary=[]; boundaries=[]; headroom=[]
    for r in families:
        f=r['FamilyID']; ca=f+'_T1'; cb=f+'_T4'; UA=upper[ca]; UB=upper[cb]; domain=int(r['InStableDomain'])
        for u in p['parameter_grid']:
            LA=lookup[(ca,u)]['GuardedLower_kg']; LB=lookup[(cb,u)]['GuardedLower_kg']; lo=delta(LA,UB); hi=delta(UA,LB)
            pairgrid.append(dict(FamilyID=f,Nseg=int(r['Nseg']),OriginalLowPanelDomain=domain,u_g=u,LowerContrast_percent=100*lo,UpperContrast_percent=100*hi,CertifiesStrictX3Direction=int(hi<0),CertifiesX3OnePercent=int(hi<=-.01),CertifiesStrictLambdaDirection=int(lo>0),Interpretation='fixed-archived-witness-certificate'))
        for name,h in [('strict_direction',0.),('one_percent',.01)]:
            def passed(u):
                LB=bound(cb,u)[0]
                return LB>UA if h==0 else (2-h)*LB >= (2+h)*UA
            if not passed(.8): status='not_certified_at_baseline'; low=None; high=.8
            elif passed(1.): status='certified_through_1'; low=1.; high=None
            else:
                low=.8; high=1.
                while high-low>p['bisection_bracket_tolerance']:
                    mid=(low+high)/2
                    if passed(mid): low=mid
                    else: high=mid
                status='boundary_bracketed'
                ck('boundary_'+f+'_'+name,passed(low) and not passed(high) and high-low<=p['bisection_bracket_tolerance'])
            boundaries.append(dict(FamilyID=f,Nseg=int(r['Nseg']),OriginalLowPanelDomain=domain,Criterion=name,Status=status,LastCertified_u_g=low,FirstUncertified_u_g=high,BracketWidth=None if low is None or high is None else high-low,UpperContrastAtLast_percent=None if low is None else 100*delta(UA,bound(cb,low)[0]),UpperContrastAtFirst_percent=None if high is None else 100*delta(UA,bound(cb,high)[0]),Meaning='boundary-of-sufficient-fixed-witness-certificate-not-true-ranking-change'))
        for u in [.8,1.]:
            LB=bound(cb,u)[0]
            ceiling=LB*1.99/2.01
            headroom.append(dict(FamilyID=f,Nseg=int(r['Nseg']),u_g=u,ArchivedX3Upper_kg=UA,LambdaNecessaryLower_kg=LB,MaxX3UpperForOnePercent_kg=ceiling,CertificateHeadroom_percent=100*(ceiling-UA)/UA,NeededUpperReduction_percent=max(0,100*(UA-ceiling)/UA)))
    for u in p['parameter_grid']:
        for label,predicate in [('all_40',lambda r:True),('original_low_panel_13',lambda r:r['OriginalLowPanelDomain']==1),('remaining_27',lambda r:r['OriginalLowPanelDomain']==0)]:
            rr=[r for r in pairgrid if r['u_g']==u and predicate(r)]
            summary.append(dict(u_g=u,Domain=label,Families=len(rr),StrictX3Certificates=sum(r['CertifiesStrictX3Direction'] for r in rr),OnePercentX3Certificates=sum(r['CertifiesX3OnePercent'] for r in rr),StrictLambdaCertificates=sum(r['CertifiesStrictLambdaDirection'] for r in rr)))
    files={'catalogue_rebuilt.csv':cat,'group_inputs.csv':inputs,'archived_witnesses.csv':witness,'baseline_reconstruction.csv':baseline,'case_grid.csv':grid,'paired_grid.csv':pairgrid,'certificate_boundaries.csv':boundaries,'certificate_counts.csv':summary,'witness_headroom.csv':headroom,'checks.csv':checks}
    for name,rr in files.items(): write(out/name,rr)
    comparisons=[]
    if compare:
        compare=Path(compare)
        for filename,keys,fields in [('case_grid.csv',['CaseID','u_g'],['RawLower_kg','GuardedLower_kg','GuardedArchivedUpper_kg']),('paired_grid.csv',['FamilyID','u_g'],['LowerContrast_percent','UpperContrast_percent']),('certificate_boundaries.csv',['FamilyID','Criterion'],['LastCertified_u_g','FirstUncertified_u_g'])]:
            other=read(compare/filename)
            def key(r): return tuple(format(float(r[k]),'.9g') if k=='u_g' else str(r[k]) for k in keys)
            dd={key(r):r for r in other}
            for r in files[filename]:
                s=dd[key(r)]
                for field in fields:
                    expected=r[field]; actual=s[field]
                    if expected is None: ok=actual in ['', 'NaN', 'nan']; diff=None
                    else: diff=abs(float(actual)-expected); ok=diff<=1e-8+1e-11*abs(expected)
                    comparisons.append(dict(File=filename,Key='|'.join(key(r)),Field=field,AbsoluteDifference=diff,Pass=ok))
        ck('independent_matlab_outputs_agree',all(r['Pass'] for r in comparisons))
        write(out/'matlab_comparison.csv',comparisons)
        write(out/'checks.csv',checks)
    unchanged=all(sha(ROOT.parents[1]/k)==v for k,v in hashes.items())
    ck('all_inputs_unchanged',unchanged)
    write(out/'checks.csv',checks)
    receipt=dict(Schema='exploratory-parameterized-bounds-python',Pass=True,StartedUTC=started,FinishedUTC=datetime.now(timezone.utc).isoformat(),ElapsedSeconds=time.perf_counter()-start,Python=sys.version,NumPy=np.__version__,Platform=platform.platform(),ProtocolSHA256=protocol_sha,SourceSHA256=sha(__file__),InputSHA256=hashes,OriginalCases=80,Groups=825,CatalogueEntries=763,ParameterValues=21,CaseGridRows=len(grid),PairGridRows=len(pairgrid),BoundaryRows=len(boundaries),ChecksPassed=len(checks),NewFiniteElementCalls=0,NewSearchCalls=0,NewAcceptanceClaims=0,AllInputsUnchanged=unchanged,MaximumBaselineRelativeError=max(r['RelativeError'] for r in baseline),IndependentMATLABComparisonRows=len(comparisons),OutputSHA256={name:sha(out/name) for name in files},KeyCounts=[r for r in summary if r['u_g'] in [.8,1.]],Scope=p['analysis_status'])
    (out/'execution_receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps({k:v for k,v in receipt.items() if k not in ['InputSHA256','OutputSHA256']},indent=2,allow_nan=False))
    return receipt

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('--output-dir',type=Path,default=HERE.parent/'results/bounds/python');ap.add_argument('--compare-matlab',type=Path)
    args=ap.parse_args();run(args.output_dir,args.compare_matlab)
