import argparse
import csv
from pathlib import Path


def read(path):
    with path.open(encoding='utf-8-sig',newline='') as fp:
        return list(csv.DictReader(fp))


def main():
    ap=argparse.ArgumentParser(description='Inspect member-level checks of the principal and extended V03 Lambda designs.')
    ap.add_argument('--root',type=Path,default=Path.cwd(),help='Data and Code root')
    ap.add_argument('--checks',type=Path,required=True,help='Directory containing the two fatigue location tables')
    ap.add_argument('--output',type=Path,required=True,help='Directory for the group summary')
    args=ap.parse_args()
    members=read(args.checks/'fatigue_by_member.csv')
    peaks=read(args.checks/'peak_sites.csv')
    if len(members)!=720 or len(peaks)!=9:
        raise ValueError('Incomplete output from fatigue_locations')
    geometry=read(args.root/'inputs/mass/physical_members.csv')
    levels={r['ElementID']:float(r['Zi']) for r in geometry if r['CaseID']=='V03_N04_T4' and r['GroupID']=='11'}
    if len(levels)!=16 or len(set(levels.values()))!=2:
        raise ValueError('Expected two rings in group 11')
    lower=min(levels.values())
    rows=[]
    for peak in peaks:
        sel=[r for r in members if (r['Order'], r['Scenario'])==(peak['Order'],peak['Scenario'])]
        cross=[r for r in sel if int(r['GroupID'])==11]
        if len(sel)!=80 or len(cross)!=16 or any(int(r['MemberClass'])!=3 or int(r['Panel'])!=4 for r in cross):
            raise ValueError('Unexpected fourth-panel crossbar geometry')
        dmax=max(float(r['PeakDamage']) for r in sel)
        tied=[r for r in sel if abs(float(r['PeakDamage'])-dmax)<1e-10]
        if not peak in tied or len({r['GroupID'] for r in tied})!=1:
            raise ValueError('No unique governing group')
        if any(abs(float(r['PeakDamage'])-float(r['DamageMy'])-float(r['DamageMz']))>1e-10 for r in sel):
            raise ValueError('Mismatch in marginal damage sum')
        rows.append(dict(Order=peak['Order'],Scenario=peak['Scenario'],
            PeakGroup=peak['GroupID'],PeakDamage=dmax,PeakFibre_deg=peak['Fibre_deg'],
            StationFraction=peak['StationFraction'],TiedPeaks=len(tied),
            CriticalMembers=' '.join(r['ElementID'] for r in tied),
            MzFraction_pct=100*float(peak['DamageMz'])/dmax,
            CrossbarD_mm=cross[0]['D_mm'],CrossbarT_mm=cross[0]['T_mm'],
            CrossbarsInGroup=len(cross),LowerRingHeight_mm=lower,
            LowerRingCount=sum(levels[r['ElementID']]==lower for r in cross),
            LowerRingOverLimit=sum(float(r['PeakDamage'])>1.000001 and levels[r['ElementID']]==lower for r in cross),
            CrossbarPeak=max(float(r['PeakDamage']) for r in cross),
            CrossbarsOverLimit=sum(float(r['PeakDamage'])>1.000001 for r in cross),
            AllMembersOverLimit=sum(float(r['PeakDamage'])>1.000001 for r in sel)))
    args.output.mkdir(parents=True,exist_ok=True)
    with (args.output/'fatigue_groups.csv').open('w',encoding='utf-8',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


if __name__=='__main__':
    main()

