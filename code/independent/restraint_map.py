from __future__ import annotations
from collections import Counter
from pathlib import Path
from itertools import product
import argparse
import csv

from paired_stiffness import ANGLES, DESIGNS, GRID, N, compute, mid, read_bounds, sign

ROOT = Path(__file__).resolve().parents[2]


def offset(interval, ref):
    return tuple(v - ref for v in interval)


def category(v):
    if min(sign(v['d0']), sign(v['d1'])) <= 0:
        raise ArithmeticError('A direct stiffness increment does not give a resolved gain')
    a, b, total = (sign(v[k]) for k in ('f0', 'f1', 'net'))
    if 0 in (a, b, total, sign(v['shift'])):
        raise ArithmeticError('Unresolved sign')
    if total < 0:
        if a != -1 or b != -1:
            raise ArithmeticError('A net decrease requires adverse redistribution in both orders')
        return 'loss'
    if a*b < 0:
        return 'mixed'
    return 'opposed' if a < 0 else 'reinforced'


def assemble(inp, old):
    factors = read_bounds(inp, old)
    pairs = compute(inp, old)
    points, segments, summary = [], [], []
    for code, theta in product(DESIGNS, ANGLES):
        for k2, k3 in product(GRID, repeat=2):
            f = [factors[code, theta, n, k2, k3, k2, k3] for n in N]
            status = [sign(offset(u, 1)) for u in f]
            if 0 in status or len(set(status)) != 1:
                raise ArithmeticError((code, theta, k2, k3, status))
            points.append(dict(CaseID=code, Angle_deg=theta, K2_kNm=k2, K3_kNm=k3,
                               Alpha4_L=f[0][0], Alpha4_U=f[0][1], Alpha8_L=f[1][0],
                               Alpha8_U=f[1][1], AboveUnit=int(status[0] > 0)))
        for axis in (2,3):
            edges = []
            for fixed in GRID:
                for k0, k1 in zip(GRID, GRID[1:]):
                    row = dict(CaseID=code, Angle_deg=theta, Axis=axis, Other_kNm=fixed,
                               Low_kNm=k0, High_kNm=k1)
                    a, b = [pairs[code,theta,n,axis,fixed,k0,k1] for n in N]
                    if category(a) != category(b) or any(
                        sign(a[s]) != sign(b[s]) for s in ('direct','shift','f0','f1','net')
                    ):
                        raise ArithmeticError('Signs differ between meshes')
                    up = sign(offset(a['alpha_low'], 1))
                    down = sign(offset(a['alpha_high'], 1))
                    row.update(Category=category(a), ForceSignLow=sign(a['f0']),
                               ForceSignHigh=sign(a['f1']), MeanForceSign=sign(a['shift']),
                               CrossUnit=(down-up)//2, LowAboveUnit=int(up>0), HighAboveUnit=int(down>0))
                    for n, v in zip(N, (a,b)):
                        for t in ('net','direct','shift','f0','f1','drop'):
                            row[t+str(n)+'_L'],row[t+str(n)+'_U'] = v[t]
                    edges.append(row)
            segments.extend(edges)
            counts = Counter(row['Category'] for row in edges)
            values = dict(CaseID=code, Angle_deg=theta, Axis=axis, Edges=len(edges),
                          Reinforced=counts['reinforced'], OpposedGain=counts['opposed'],
                          MixedGain=counts['mixed'], Loss=counts['loss'],
                          MeanForceLoss=sum(row['MeanForceSign']<0 for row in edges),
                          CrossUp=sum(row['CrossUnit']>0 for row in edges),
                          CrossDown=sum(row['CrossUnit']<0 for row in edges))
            for n in N:
                losses = [mid((row[f'drop{n}_L'],row[f'drop{n}_U']))
                          for row in edges if row['Category']=='loss']
                values[f'MaxLoss{n}_pct'] = max(losses) if losses else ''
            summary.append(values)
    return points,segments,summary


def main():
    parser = argparse.ArgumentParser(description='Build the ordered stiffness maps and factor losses from crossed force fields.')
    parser.add_argument('--input',type=Path,default=ROOT/'results/mechanics/paired_restraint')
    parser.add_argument('--archive',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    archive=args.archive
    if archive is None:
        archive,=(ROOT/'results/mechanics/biaxial').glob('*/states.csv')
    args.output.mkdir(parents=True,exist_ok=True)
    tables=assemble(args.input, archive)
    for name,rows in zip(('grid_states','stiffness_edges','effect_totals'),tables):
        with (args.output/(name+'.csv')).open('w',encoding='utf-8',newline='')as stream:
            w=csv.DictWriter(stream,list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(name,len(rows))
    print(dict(Counter(t['Category'] for t in tables[1])))


if __name__=='__main__':
    main()

