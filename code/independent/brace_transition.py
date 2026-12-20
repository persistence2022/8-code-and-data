from argparse import ArgumentParser
from decimal import Decimal as D, localcontext
from collections import Counter, defaultdict
from pathlib import Path
from math import atan, degrees
from assignment_contrasts import ROOT, csvrows, write, require
from brace_geometry import geometry

DATA = ROOT/'inputs/mass'
PI = D("3.1415926535897932384626433832795028841971693993751058209749445923078164")
H = D(81900)
RHO = D('0.00000785')
DEN = D(180)*D('0.8')*(D(1)+D('0.0001')+D('1e-12'))
CHI = D('0.96')
COEF = 4*PI*(1-CHI**2)/(1+CHI**2)


def catalogue():
    entries = []
    for row in csvrows(DATA/'catalogue.csv'):
        d, t = D(row['D_mm']), D(row['T_mm'])
        entries.append((PI*t*(d-t), (d*d+(d-2*t)**2)/16, int(row['ID'])))
    require(len(entries) == 763, 'sections')
    return sorted(entries)


def weights(B, eta, n):
    p = eta**(1/D(n))
    y = H*(1-p)/(B*(1-eta))
    u = (2*y)**2+(1-p)**2
    z = (1+p)**(D(2)/3)
    omega = (1+p*(2+p)/(1+u)).sqrt()
    ratio = omega**3/(1+p)**2
    return p, y, u, z, omega, ratio


def threshold(B, eta):
    def residual(p):
        z = (1+p)**(D(2)/3)
        return (1+(2*H/(B*(1-eta)))**2)*(1-p)**2-z*z/(z+1)
    a, b = D(0), D(1)
    require(residual(a) > 0 > residual(b), (B, eta))
    for _ in range(150):
        m = (a+b)/2
        if residual(m) > 0:
            a = m
        else:
            b = m
    low, high = eta.ln()/a.ln(), eta.ln()/b.ln()
    require(low < high and high-low < D('1e-38'), (low, high))
    return a, b, low, high


def derive():
    angles = {(z['BlockID'], int(z['Nseg'])): float(z['X3FaceAngle_deg'])
              for z in csvrows(DATA/'panel_assignment_candidates.csv')}
    require(len(angles) == 152, 'panel counts')
    tube = catalogue()
    selected = {(t['CaseID'], int(t['Panel'])): t for t in csvrows(DATA/'groups_and_bounds.csv')
                if int(t['MemberClass']) == 2}
    panels = {(z['Pair'], z['Panel']): z for z in geometry()[0]}
    cases, cross, choices = [], [], []
    checked = set()
    for data in csvrows(DATA/'outer_blocks.csv'):
        block = data['BlockID']
        base = D(data['Db_mm'])/D(2).sqrt()
        eta = D(data['Eta'])
        pa, pb, na, nb = threshold(base, eta)
        cross.append(dict(Block=block, RingRatioLow=pa, RingRatioHigh=pb, CountLow=na,
                          CountHigh=nb, FirstHeavierCount=int(nb)+1))
        for n in range(2, 21):
            code = f'{block}_N{n:02}'
            p, y, u, z, omega, cont = weights(base, eta, n)
            theta = degrees(atan(float(2*y/(1+p))))
            require(abs(theta-angles[block, n]) < 2e-10, (block, n, theta))
            require((cont < 1) == (u > z*z/(z+1)) == (n < na), code)
            require((cont > 1) == (u < z*z/(z+1)) == (n > nb), code)
            sums = defaultdict(lambda: D(0))
            misses = Counter()
            for j in range(n):
                w = base*p**j
                dz = w*y
                r0 = dz**2+(w*(1-p)/2)**2
                dx, dv = (r0+(w*(1+p)/2)**2).sqrt(), (r0+(w/2)**2).sqrt()
                for name, suffix, span, length in [('X', '_T1', dx/(1+p), 8*dx),
                                                   ('Lambda', '_T4', dv, 8*dv)]:
                    radius2 = (span/DEN)**2
                    area_continuous = COEF*radius2
                    mass = RHO*length*area_continuous
                    sums[name+'Continuous'] += mass
                    valid = next(((a, index) for a, s, index in tube if s >= radius2), None)
                    if valid:
                        area, index = valid
                        weight = RHO*length*area
                        require(weight >= mass-D('1e-42'), (code, j, name))
                        sums[name+'Discrete'] += weight
                    else:
                        index = area = weight = ''
                        misses[name] += 1
                    ref = (code+suffix, j+1)
                    if ref in selected:
                        x = selected[ref]
                        require(abs(float(span)-float(x['MaximumMemberLength_mm'])) < 3.e-7, ref)
                        require(abs(float(length)-float(x['TotalMemberLength_mm'])) < 3.e-7, ref)
                        require(valid is not None and abs(float(weight)-float(x['LowerGroupMass_kg'])) < 3.e-7, ref)
                        require(int(x['LowerSectionRow']) == index, ref)
                        exact = panels[code, j+1]
                        require(abs(float(span)-exact['Max'+name+'_mm']) < 3.e-7, ref)
                        checked.add(ref)
                    choices.append(dict(Case=code+suffix, Panel=j+1, MaxSpan_mm=span,
                                        TotalLength_mm=length, ContinuousMass_kg=mass,
                                        CatalogueID=index, Area_mm2=area, DiscreteMass_kg=weight))
            require(abs(sums['XContinuous']/sums['LambdaContinuous']-cont) < D('1e-42'), code)
            disc = '' if misses else sums['XDiscrete']/sums['LambdaDiscrete']
            cases.append(dict(Pair=code, Block=block, Count=n, Selected=int((code+'_T1', 1) in checked),
                              ProjectedAngle_deg=theta, RingRatio=p, LengthRatio=omega,
                              MaxSpanRatio=omega/(1+p), AreaCeiling=1/omega, ContinuousRatio=cont,
                              DiscreteRatio=disc, NoXSection=misses['X'], NoLambdaSection=misses['Lambda']))
    require(len(checked) == len(selected) == 246 and len(choices) == 3344, 'group coverage')
    require(len(cross) == 8 and len(cases) == 152 and sum(a['Selected'] for a in cases) == 24, 'blocks')
    return cross, cases, choices


def main():
    p = ArgumentParser(description='Compare a continuous grouped tube relaxation with the discrete brace catalogue.')
    p.add_argument('--output', type=Path, required=True)
    options = p.parse_args()
    options.output.mkdir(parents=True, exist_ok=True)
    with localcontext() as ctx:
        ctx.prec = 60
        blocks, outcomes, items = derive()
    print('Continuous equality by block', [(x['Block'], round(float(x['CountLow']), 4)) for x in blocks])
    print('Continuous and discrete brace ratios below unity',
          Counter((x['ContinuousRatio'] < 1,
                   (x['DiscreteRatio'] < 1 if x['DiscreteRatio'] != '' else None)) for x in outcomes))
    for name, rows in [('transition_counts', blocks), ('transition_ratios', outcomes),
                       ('brace_catalogue', items)]:
        write(options.output/(name+'.csv'), rows)


if __name__ == '__main__':
    main()
