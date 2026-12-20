from collections import Counter, defaultdict
from math import dist, fsum, hypot, isclose, sqrt
from pathlib import Path
import argparse
from assignment_contrasts import ROOT, MASS, SMALL, MID, ROLES, csvrows, require, write, mass_by_role

H = 81900.
RHO = 7.85e-6


def formula(B, eta, n):
    p = eta**(1/n)
    g = 1+4*(H/(B*(1-eta)))**2
    omega = sqrt(1+p*(2+p)/(1+g*(1-p)**2))
    require(1 < omega < 1 + p and 0 < p < 1, (p, omega))
    return p, omega


def geometry():
    src = ROOT/'inputs/mass'
    data = {z['CaseID']: z for z in csvrows(src/'geometry_registry.csv')}
    require(len(data) == 48, 'registry')
    nodes = {(z['CaseID'], int(z['NodeID'])): tuple(float(z[x+'_mm']) for x in 'XYZ')
             for z in csvrows(src/'nodes.csv')}
    arms = defaultdict(list)
    for e in csvrows(src/'physical_members.csv'):
        if int(e['MemberClass']) != 2:
            continue
        cid, j = e['CaseID'], int(e['Panel'])-1
        a, b = [nodes[cid, int(e[s])] for s in ('NodeI', 'NodeJ')]
        length = dist(a, b)
        require(isclose(length, float(e['Length_mm']), rel_tol=2e-12), e)
        arms[cid, j].append((length, min(a[2], b[2]), max(a[2], b[2])))
    ratios = []
    sums = defaultdict(list)
    for cid, row in sorted(data.items()):
        if row['Topology'] != '1':
            continue
        pair = row['FamilyID']
        other = pair+'_T4'
        require(all(data[other][k] == row[k] for k in ('Nseg', 'Db_mm', 'Eta', 'Edge')), cid)
        require(row['Edge'] == '4' and cid == pair+'_T1', cid)
        B, eta, n = float(row['Db_mm'])/sqrt(2), float(row['Eta']), int(row['Nseg'])
        p, omega = formula(B, eta, n)
        for j in range(n):
            b = B*p**j
            z1 = H*(1-p**j)/(1-eta)
            dz = H*p**j*(1-p)/(1-eta)
            z2, zc = z1+dz, z1+dz/(1+p)
            side = hypot(dz, b*(1-p)/2)
            x = hypot(side, b*(1+p)/2)
            v = hypot(side, b/2)
            require(isclose(x/v, omega, rel_tol=1e-13), (pair, j))
            expected_x = sorted([(x/(1+p), z1, zc)]*8+[(p*x/(1+p), zc, z2)]*8)
            expected_v = [(v, z1, z2)]*8
            errs = []
            for id_, ref in [(cid, expected_x), (other, expected_v)]:
                actual = sorted(arms[id_, j])
                require(len(actual) == len(ref), (id_, j, len(actual)))
                errs.extend(abs(r-q) for a, b0 in zip(actual, ref) for r, q in zip(a, b0))
                sums[id_].append(fsum(a[0] for a in actual))
            require(max(errs) <= 2e-7, (pair, j, max(errs)))
            ratios.append(dict(Pair=pair, Panel=j+1, LowerWidth_mm=b, UpperWidth_mm=p*b, Height_mm=dz,
                               MaxX_mm=x/(1+p), MaxLambda_mm=v, XTotal_mm=8*x, LambdaTotal_mm=8*v,
                               LengthRatio=omega, SpanRatio=omega/(1+p), MaxCoordinateLengthError_mm=max(errs)))
    total = {i: fsum(v) for i, v in sums.items()}
    require(len(total) == 48 and len(arms) == 2*len(ratios), 'panels')
    scan = []
    for row in csvrows(src/'outer_blocks.csv'):
        last = 1.
        for n in range(2, 21):
            p, omega = formula(float(row['Db_mm'])/sqrt(2), float(row['Eta']), n)
            require(omega > last, (n, row))
            last = omega
            scan.append(dict(Block=row['BlockID'], N=n, RingRatio=p, LengthRatio=omega,
                             SpanRatio=omega/(1+p), AreaCeiling=1/omega))
    return ratios, total, scan


def partition():
    rows, total, scan = geometry()
    ratios = {x['Pair']: x for x in rows}
    mass, _ = mass_by_role()
    brlower = defaultdict(list)
    for line in csvrows(ROOT/'inputs/mass/groups_and_bounds.csv'):
        if line['MemberClass'] == '2':
            brlower[line['CaseID']].append(float(line['LowerGroupMass_kg']))
    points, changes = [], []
    for pair, row in sorted(ratios.items()):
        x, v = pair+'_T1', pair+'_T4'
        rx, rv, omega = total[x], total[v], row['LengthRatio']
        require(isclose(rx/rv, omega, rel_tol=2.e-12), pair)
        threshold = 1/omega
        by_start = {}
        for start in ('Slenderness', SMALL, MID):
            if start == 'Slenderness':
                mx, mv = [fsum(brlower[i]) for i in (x, v)]
            else:
                mx, mv = [mass[i, start]['Brace'] for i in (x, v)]
            ax, av = mx/(RHO*rx), mv/(RHO*rv)
            require(abs(mx/mv-omega*ax/av) < 2e-12, pair)
            require((mx < mv) == (ax/av < threshold), pair)
            by_start[start] = (ax, av, mx, mv)
            points.append(dict(Pair=pair, Sections=start, XArea_mm2=ax, LambdaArea_mm2=av,
                               LengthRatio=omega, SpanRatio=row['SpanRatio'], AreaCeiling=threshold,
                               AreaRatio=ax/av, XBrace_kg=mx, LambdaBrace_kg=mv, BraceMassRatio=mx/mv,
                               XLighterBraces=int(mx < mv)))
        lo, hi = by_start[SMALL], by_start[MID]
        dx, dv = hi[0]-lo[0], hi[1]-lo[1]
        length = RHO*(rx-rv)*(dx+dv)/2
        area = RHO*(rx+rv)*(dx-dv)/2
        shifts = {role: fsum([mass[x, MID][role], -mass[v, MID][role],
                              -mass[x, SMALL][role], mass[v, SMALL][role]]) for role in ROLES}
        ds, dm = [mass[x, s]['Mass']-mass[v, s]['Mass'] for s in (SMALL, MID)]
        require(abs(shifts['Brace']-length-area) < 1.e-7, pair)
        require(abs(dm-ds-fsum(shifts.values())) < 1.e-7, pair)
        changes.append(dict(Pair=pair, N=int(pair[5:]), LengthRatio=omega, SpanRatio=row['SpanRatio'],
                            AreaCeiling=threshold, SmallAreaRatio=lo[0]/lo[1], MidAreaRatio=hi[0]/hi[1],
                            XAreaChange_mm2=dx, LambdaAreaChange_mm2=dv,
                            SmallGap_kg=ds, MidGap_kg=dm, LengthTerm_kg=length, AreaTerm_kg=area,
                            LegTerm_kg=shifts['Leg'], BraceTerm_kg=shifts['Brace'],
                            CrossbarTerm_kg=shifts['Crossbar'], TotalShift_kg=dm-ds,
                            BraceShare_pct=(100*shifts['Brace']/(dm-ds) if dm != ds else ''),
                            NominalReversal=int(dm*ds < 0)))
    require(len(changes) == 24 and len(points) == 72 and len(scan) == 152, 'coverage')
    return rows, scan, points, changes


def main():
    p = argparse.ArgumentParser(description='Check the panel geometry, brace lengths and mass partition against member coordinates.')
    p.add_argument('--output', type=Path, required=True)
    options = p.parse_args()
    options.output.mkdir(exist_ok=True, parents=True)
    rows, scan, points, changes = partition()
    for name, data in [('panels', rows), ('length_scan', scan), ('brace_masses', points),
                       ('mass_partition', changes)]:
        write(options.output/(name+'.csv'), data)
    print('Matched panels', len(rows), 'maximum discrepancy in mm',
          max(x['MaxCoordinateLengthError_mm'] for x in rows))
    print('Lighter X3 braces', dict(Counter(t['Sections'] for t in points if t['XLighterBraces'])))
    print('Nominal reversals', sum(t['NominalReversal'] for t in changes))


if __name__ == '__main__':
    main()
