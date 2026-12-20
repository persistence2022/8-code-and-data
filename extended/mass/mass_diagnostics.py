from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
from math import asin, degrees, dist, hypot, isclose, pi, sqrt
from pathlib import Path
from statistics import median

STARTS = ('Small', 'Mid')
BUDGETS = (8, 16, 24, 32)
SCENARIOS = {'original', 'isotropic2500', 'isotropic25000'}


def check(cond, detail):
    if not cond:
        raise ValueError(detail)


def near(x, y, label):
    check(isclose(x, y, rel_tol=2e-10, abs_tol=1e-8), f'{label}: {x} != {y}')


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write(out, filename, rows):
    with (out / filename).open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def contrast(x, y):
    return 200 * (x-y) / (x+y)


def length(r):
    a = [float(r[t+'i']) for t in 'XYZ']
    b = [float(r[t+'j']) for t in 'XYZ']
    span = dist(a, b)
    near(span, float(r['Length_mm']), r['CaseID'])
    return span


def change_of_reference(r):
    dz = float(r['Zj']) - float(r['Zi'])
    dy = float(r['Yj']) - float(r['Yi'])
    flag = abs(dz)/length(r) > 0.95

    return flag, degrees(asin(dy/hypot(dy, dz))) if flag else 0.0


def mass_and_springs(root, out, cases):
    tables = root/'inputs/mass'
    tubes = read(tables/'catalogue.csv')
    sections = {}
    for r in tubes:
        check(r['LibraryMode']=='custom-parametric-extension', 'Catalogue mode')
        D, t = float(r['D_mm']), float(r['T_mm'])
        area = pi*(D-t)*t
        I = pi*(D**4-(D-2*t)**4)/64
        near(area, float(r['Area_mm2']), 'Area')
        near(I, float(r['I_mm4']), 'I')
        sections[int(r['ID'])] = area, I, sqrt(I/area), D, t
    check(len(sections) == 763, 'Catalogue size')
    maximum, total = defaultdict(float), defaultdict(float)
    braces = []
    for r in read(tables/'physical_members.csv'):
        case, g = r['CaseID'], int(r['GroupID'])
        L = length(r)
        maximum[case,g] = max(maximum[case,g], L)
        total[case,g] += L
        if r['MemberClass'] != '1':
            check(not change_of_reference(r)[0], 'Axis switch on non-leg: '+case)
        if r['MemberClass']=='2':
            sid = int(cases[case]['CommonIDs'].split()[g-1])

            kappa = 2.5e9*L / (206000*sections[sid][1])
            braces.append(dict(CaseID=case, ElementID=r['ElementID'], GroupID=g,
                               SectionID=sid, Length_mm=L, I_mm4=sections[sid][1],
                               KappaLow=kappa, KappaHigh=10*kappa))
    check(len(braces)==2952, 'Brace count')
    write(out,'brace_restraint.csv',braces)
    metrics=[]
    for layout in ['All','T1','T4']:
        subset = [r for r in braces if layout=='All' or r['CaseID'].endswith(layout)]
        for label, k in [('KappaLow',2.5), ('KappaHigh',25)]:
            values = [r[label] for r in subset]
            metrics.append(dict(Layout=layout, Spring_MNm_per_rad=k,
                                Braces=len(values), Min=min(values),
                                Median=median(values), Max=max(values)))
    write(out,'restraint_summary.csv',metrics)
    sums=defaultdict(float)
    thickness=defaultdict(list)
    for r in read(tables/'groups_and_bounds.csv'):
        case, g = r['CaseID'], int(r['GroupID'])
        near(maximum[case,g],float(r['MaximumMemberLength_mm']),'Maximum span')
        near(total[case,g],float(r['TotalMemberLength_mm']),'Total length')
        limit = 150 if r['MemberClass']=='1' else 180
        min_radius = maximum[case,g]/(limit*0.8*(1+1e-4+1e-12))
        area, sid = min((s[0],i) for i,s in sections.items() if s[2] >= min_radius)
        near(area, float(r['LowerArea_mm2']), 'Eligible tube area')
        thickness['Lower'].append(sections[sid][4])
        sums[case,'Lower'] += area*7.85e-6*total[case,g]
    vectors=read(root/'results/section_starts/start_vectors.csv')
    check(len(vectors)==1428 and len(maximum)==714,'Groups or assignments missing')
    for r in vectors:
        case,g,sid = r['CaseID'], int(r['GroupID']), int(r['SectionID'])
        tag=r['Start'].removeprefix('commonRole')
        if tag=='Small':
            check(int(cases[case]['CommonIDs'].split()[g-1]) == sid, case)
        mass=sections[sid][0]*total[case,g]*7.85e-6
        near(mass,float(r['Mass_kg']),'Group mass')
        sums[case,tag]+=mass
        thickness[tag].append(sections[sid][4])
    for case,r in cases.items():
        sums[case,'Lower'] -= max(1,sums[case,'Lower'])*1e-12
        near(sums[case,'Lower'], float(r['LowerBound_kg']), 'Lower bound')
        near(sums[case,'Small'], float(r['CommonMass_kg']), 'Common mass')
        check(r['CommonIDs']==r['NominalIDs'] and r['CommonQualified']=='True', case)
        near(sums[case,'Small'], float(r['NominalMass_kg']), 'Nominal mass')
        check(sums[case,'Small'] < sums[case,'Mid'], case)
    catalogue = [dict(Subset='Catalogue', Rows=len(sections),
                      MinT_mm=min(s[4] for s in sections.values()),
                      MaxT_mm=max(s[4] for s in sections.values()))]
    for key,values in sorted(thickness.items()):
        catalogue.append(dict(Subset=key, Rows=len(values), MinT_mm=min(values),
                              MaxT_mm=max(values)))
    write(out,'thickness_summary.csv',catalogue)
    return sums


def budgets_and_qualification(root, out, cases, sums):
    data = {}
    original=read(root/'results/mass_sampling/full_witness_sampling/scenario_results.csv')
    other=read(root/'results/section_starts/alternate_envelopes.csv')
    check(len(original)==144 and len(other)==150,'Incomplete response archive')
    traces, quals = [], []
    for case,r in sorted(cases.items()):
        folder=(root/r['Input']).parent
        n=int(r['GroupCount'])
        for start in STARTS:
            rows=read(folder/f'commonRole{start}_trace.csv')
            paid=[x for x in rows if int(x['ChargedCall'])==1]
            check([int(x['SolverCallIndex']) for x in paid]==list(range(1,33)),case)
            best=float('inf')
            touched=set()
            values=[]
            cov=[]
            for j,x in enumerate(paid,1):
                if int(x['Feasible']):
                    best=min(best,float(x['Mass_kg']))
                near(best,float(x['BestFeasibleMass_kg']),case)
                if x['Phase']=='coordinate':
                    touched.add(int(x['GroupID']))
                if j in BUDGETS:
                    data[case,start,str(j)]=best
                    cov.append(len(touched))
                values.append(best)
            check(touched <= set(range(1,n+1)), case)
            data[case,start,'Qualified']=sums[case,start]
            result=dict(CaseID=case,Start=start,Groups=n,Calls=len(paid),
                        FatigueCalls=sum(int(x['FatigueEvaluated']) for x in paid))
            for b, count in zip(BUDGETS,cov):
                result[f'Best{b}_kg']=values[b-1]
                result[f'CoordinateGroups{b}']=count
            result['LastImprovementCall']=values.index(values[-1])+1
            result['Drop24to32_pct']=100*(1-values[31]/values[23])
            result['Drop28to32_pct']=100*(1-values[31]/values[27])
            result['Qualified_kg']=sums[case,start]
            traces.append(result)
        sc=[v for v in original if v['CaseID']==case]
        alt=[v for v in other if v['CaseID']==case and v['Start']=='commonRoleMid']
        check({v['Scenario'] for v in sc}=={v['Scenario'] for v in alt}==SCENARIOS,case)
        for v in alt:
            near(sums[case,'Mid'],float(v['Mass_kg']),case)
            check(int(v['Accepted'])==1,case)
        for v in sc:
            near(sums[case,'Small'],float(v['Mass_kg']),case)
            check(all(int(v[h]) for h in ['EnvelopeAccepted','InheritedN4Pass','InheritedN8Pass']),case)
        counts={}
        for stage,nfiles in [('coarse',3),('final',6)]:
            logs=sorted(folder.glob(stage+'_*_box.csv'))
            check(len(logs)==nfiles,case)
            for f in logs:
                a=read(f)
                check(len(a)==1 and all(int(a[0][k])==v for k,v in
                    [('LoadCase_0All',0),('Left_deg',0),('Right_deg',360),('Pass',1),('Level',0)]),str(f))
            counts[stage]=len(logs)
        quals.append(dict(CaseID=case,SameSectionVector=int(r['NominalIDs']==r['CommonIDs']),
                          Lower_kg=sums[case,'Lower'],Nominal_kg=float(r['NominalMass_kg']),
                          Common_kg=sums[case,'Small'],Mid_kg=sums[case,'Mid'],
                          CoarseCombinedPass=counts['coarse'],FinalCombinedPass=counts['final'],
                          PeakRatio=max(float(v['MaxConstraintRatio']) for v in sc),
                          PeakDamage=max(float(v['MaxFatigueDamage']) for v in sc)))
    write(out,'trace_checkpoints.csv',traces)
    write(out,'qualification.csv',quals)
    groups=[]
    for tag in (*STARTS,'Both'):
        subset=[r for r in traces if r['Start']==tag or tag=='Both']
        g=dict(Start=tag,Traces=len(subset),Calls=sum(r['Calls'] for r in subset),
               FatigueCalls=sum(r['FatigueCalls'] for r in subset))
        for b in BUDGETS:
            g[f'MedianCoverage{b}_pct']=100*median(r[f'CoordinateGroups{b}']/r['Groups'] for r in subset)
        g['AllGroupsAt32']=sum(r['CoordinateGroups32']==r['Groups'] for r in subset)
        for left in [24,28]:
            pct=[r[f'Drop{left}to32_pct'] for r in subset]
            for stat in [min,median,max]:
                g[f'{stat.__name__}Drop{left}to32_pct']=stat(pct)
            g[f'ImprovedAfter{left}']=sum(x>0 for x in pct)
            g[f'ImprovedOver1pctAfter{left}']=sum(x>1 for x in pct)
        groups.append(g)
    write(out,'budget_summary.csv',groups)
    return data

def rankings(root, out, cases, sums, data):
    order=read(root/'results/section_starts/start_order.csv')
    ref=read(root/'results/mass_analysis/contrast_intervals.csv')
    allrows,summary,intervals=[],[],[]
    for level in ['A1','A2']:
        units=defaultdict(list)
        for case in cases:
            key=case.rsplit('_',1)[0] if level=='A1' else cases[case]['BlockID']
            units[key].append(case)
        for stage in ['8','16','24','32','Qualified']:
            rows=[]
            for key,ids in sorted(units.items()):
                row=dict(Comparison=level,Unit=key,Stage=stage)
                for start in STARTS:
                    for label,tag in [('X3','T1'),('Lambda','T4')]:
                        value,idx=min((data[i,start,stage],i) for i in ids if i.endswith(tag))
                        row[start+label+'_kg']=value
                        row[start+label+'Case']=idx
                    pct=contrast(row[start+'X3_kg'],row[start+'Lambda_kg'])
                    row[start+'Contrast_pct']=pct
                    row[start+'LighterX3']=int(pct<0)
                    row[start+'OnePercent']=int(pct<=-1)
                    if stage=='Qualified':
                        matching=next(r for r in order if r['Comparison']==level and
                            (r['SmallX'].rsplit('_',1)[0] if level=='A1' else r['Block'])==key)
                        near(pct,float(matching[start+'Contrast_pct']),'Final contrast')
                row['RankChange']=int(row['SmallLighterX3']!=row['MidLighterX3'])
                row['ThresholdChange']=int(row['SmallOnePercent']!=row['MidOnePercent'])
                rows.append(row)
                if stage=='Qualified':
                    lx,ll=[min(sums[i,'Lower'] for i in ids if i.endswith(t)) for t in ['T1','T4']]
                    ux,ul=row['SmallX3_kg'],row['SmallLambda_kg']
                    lo,hi=contrast(lx,ul),contrast(ux,ll)
                    for domain in ['nominal','common']:
                        rec=next(r for r in ref if r['Domain']==domain and r['Key']==key)
                        near(lo,float(rec['DeltaLower'])*100,'Low endpoint')
                        near(hi,float(rec['DeltaUpper'])*100,'High endpoint')
                    intervals.append(dict(Comparison=level,Unit=key,LowerX3_kg=lx,UpperX3_kg=ux,
                        LowerLambda_kg=ll,UpperLambda_kg=ul,DeltaLow_pct=lo,DeltaHigh_pct=hi,
                        MinimumReduction_pct=max(0.,100*(1-(199/201)*ul/ux))))
            allrows.extend(rows)
            fields=['SmallLighterX3','MidLighterX3','SmallOnePercent','MidOnePercent',
                    'RankChange','ThresholdChange']
            summary.append(dict(Comparison=level,Stage=stage,Units=len(rows),
                                **{k:sum(r[k] for r in rows) for k in fields}))
    write(out,'rankings_by_stage.csv',allrows)
    write(out,'ranking_summary.csv',summary)
    write(out,'mass_intervals.csv',intervals)
    print('Intersection of all contrast intervals (%)',
          max(r['DeltaLow_pct'] for r in intervals), min(r['DeltaHigh_pct'] for r in intervals))


def axis_check(root, out):
    meta=read(root/'inputs/inherited_prediction/results/confirmatory_initial/case_comparison.csv')
    members=read(root/'Figure_Source_Code/figures/F02_geometry_coverage/data/geometry_members_angles.csv')
    trans=read(root/'results/catalogue_designs/tolerance_transitions.csv')
    primary=read(root/'inputs/mass/geometry_registry.csv')
    train=read(root/'inputs/inherited_prediction/results/prediction_training_initial/training_pair_table.csv')
    def signature(r):
        return (int(r['Edge']),int(r['Nseg']),float(r['Db_mm']),float(r['Eta']))
    check(not ({signature(r) for r in primary} & {signature(r) for r in meta+train}),
          'Matching auxiliary geometry')
    check(len(meta)==80,'Auxiliary case count')
    entries=[]
    for r in sorted(meta,key=lambda r:r['CaseID']):
        case=r['CaseID']
        braces=[m for m in members if m['CaseID']==case and m['MemberClass']=='2']
        check(bool(braces),'Missing braces '+case)
        changed=[]
        for b in braces:
            flag,angle=change_of_reference(b)
            if flag:
                changed.append((int(b['ElementID']),angle))
        entries.append(dict(CaseID=case,Family=r['FamilyID'],Faces=int(r['Edge']),
                            Panels=int(r['Nseg']),Braces=len(braces),ChangedBraces=len(changed),
                            FirstChanged=changed[0][0] if changed else '',
                            FirstTilt_deg=changed[0][1] if changed else '',
                            MaxAbsTilt_deg=max((abs(a[1]) for a in changed),default=0.)))
    write(out,'auxiliary_axes.csv',entries)
    stats=[]
    for tol in [1e-4,1e-6]:
        for faces in [4,6,0]:
            sub=[r for r in entries if not faces or r['Faces']==faces]
            fam={r['Family'] for r in sub}
            flags={r['Family'] for r in sub if r['ChangedBraces']>0}
            xflags={r['Family'] for r in sub if r['ChangedBraces']>0 and r['CaseID'].endswith('T1')}
            row=dict(Tolerance=tol,Faces=faces or 'All',Families=len(fam),Cases=len(sub),
                     Braces=sum(r['Braces'] for r in sub),AffectedBraces=sum(r['ChangedBraces'] for r in sub),
                     AffectedCases=sum(r['ChangedBraces']>0 for r in sub),AffectedFamilies=len(flags),
                     AffectedX3=len(xflags))
            eligible=[r for r in trans if float(r['Tolerance'])==tol and r['FamilyID'] in fam]
            check(len(eligible)==len(fam),'Tolerance table coverage')
            for label in ['SupportAt08','SupportAt1']:
                passing={r['FamilyID'] for r in eligible if int(r[label])}
                row[label]=len(passing)
                row[label+'AffectedX3']=len(passing & xflags)
            stats.append(row)
    write(out,'axis_summary.csv',stats)


def main():
    parser=ArgumentParser(description='Post-processing of archived mass, sizing, spring and axis records.\n\nRun with Python >= 3.10 (standard library only). See README.md for scope.')
    parser.add_argument('--root',type=Path,default=Path.cwd(),
                        help='Root of the Data and Code archive (default: current directory)')
    parser.add_argument('--output',type=Path,required=True,help='Directory for regenerated CSV tables')
    args=parser.parse_args()
    root,out=args.root.resolve(),args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    cases={r['CaseID']:r for r in read(root/'results/mass_analysis/qualified_designs.csv')}
    check(len(cases)==48,'Missing case')
    sums=mass_and_springs(root,out,cases)
    data=budgets_and_qualification(root,out,cases,sums)
    rankings(root,out,cases,sums,data)
    axis_check(root,out)
    print('All archive comparisons passed.')


if __name__=='__main__':
    main()

