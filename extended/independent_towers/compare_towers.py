from pathlib import Path
import argparse
import csv
import hashlib
import math
import re


def require(condition, message):
    if not condition:
        raise ValueError(message)


def records(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open('w', encoding='utf-8', newline='') as stream:
        table = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        table.writeheader()
        table.writerows(rows)


def roots(file, job):
    msg = file.with_suffix('.msg').read_text(errors='ignore')
    dat = file.with_suffix('.dat').read_text(errors='ignore')
    for text in (msg, dat):
        require('THE ANALYSIS HAS BEEN COMPLETED' in text and '***ERROR' not in text, job + ' incomplete')
    require(re.search(r'\b0 +WARNING MESSAGES DURING ANALYSIS', msg) and
            re.search(r'\b0 +ERROR MESSAGES', msg), job + ' requires analysis review')
    warnings = [s.split('***WARNING:')[-1] for s in dat.splitlines() if '***WARNING:' in s]
    require(all('BUCKLE OPTION IS NOT SUPPORTED FOR ELEMENT LOOP PARALLELIZATION' in w
                for w in warnings), job + ' requires input review')
    last = re.split(r'\bITERATION +\d+\s*\n', msg)[-1]
    require(re.search(r'CONVERGED UPTO THIS ITERATION\s*=\s*16\b', last), job + ' did not converge')
    precise = re.findall(r'^\s*(\d+)\s+([+-]?[\d.]+[eE][+-]\d+)\s*$', last, re.M)[:16]
    datvals = re.findall(r'^\s*(\d+)\s+([+-]?[\d.]+(?:[eE][+-]\d+)?)\s*$',
                         dat.split('MODE NO')[-1], re.M)[:16]
    require(len(precise) == len(datvals) == 16, job + ' incomplete spectrum')
    for (mode, value), (m, v) in zip(precise, datvals):
        require(mode == m and math.isclose(float(value), float(v), rel_tol=6e-5), job + ' spectrum mismatch')
    return [dict(Job=job, ModeIndex=i, Factor=x) for i, x in precise]


def read_shape(file, job, mode, factor, count):
    from odbAccess import openOdb
    odb = openOdb(str(file.with_suffix('.odb')), readOnly=True)
    try:
        frame, = [f for f in odb.steps['BUCKLING'].frames if f.mode == mode]
        value = float(re.search(r'EigenValue\s*=\s*([+\-\d.eE]+)', frame.description).group(1))
        require(math.isclose(value, factor, rel_tol=6e-5), job + ' wrong eigenvector')
        uv = {v.nodeLabel: tuple(float(x) for x in v.data) for v in frame.fieldOutputs['U'].values
              if 1 <= v.nodeLabel <= count}
        require(len(uv) == count, job + ' missing translations')
        return [dict(Job=job, Node=j, Ux=uv[j][0], Uy=uv[j][1], Uz=uv[j][2])
                for j in range(1, count + 1)]
    finally:
        odb.close()


def unpack(work, jobs, modes):
    eigen, shapes = [], []
    for rec in jobs:
        job = rec['Job']
        f = work / job
        require(hashlib.sha256(f.with_suffix('.inp').read_bytes()).hexdigest() == rec['SHA256'],
                job + ' model mismatch')
        spec = roots(f, job)
        factor, mode = least_positive(spec, job)
        count = sum(r['Job'] == job for r in modes)
        shapes.extend(read_shape(f, job, mode, factor, count))
        eigen.extend(spec)
    write(work / 'roots.csv', eigen)
    write(work / 'b33_modes.csv', shapes)


def least_positive(spec, job):
    pairs = [(float(r['Factor']), int(r['ModeIndex'])) for r in spec if r['Job'] == job]
    require(len(pairs) == 16 and {i for _, i in pairs} == set(range(1, 17)), job + ' root count')
    return min((v, i) for v, i in pairs if v > 0)


def vector(rows, job):
    rr = [r for r in rows if r['Job'] == job]
    require(rr and [int(s['Node']) for s in rr] == list(range(1, len(rr)+1)), job + ' node order')
    return [float(s[k]) for s in rr for k in ('Ux', 'Uy', 'Uz')]


def mac(p, q):
    require(len(p) == len(q), 'inconsistent node sets')
    def dot(u, v):
        return math.fsum(a*b for a, b in zip(u, v))
    return dot(p, q)**2 / (dot(p, p)*dot(q, q))


def compare(root, work, output, full):
    jobs = records(work / 'input_manifest.csv')
    modes = records(work / 'reference_modes.csv')
    require(len(jobs) == 16 and len({s['Job'] for s in jobs}) == 16, 'expected 16 jobs')
    if full:
        unpack(work, jobs, modes)
    eigen = records(work / 'roots.csv')
    b33 = records(work / 'b33_modes.csv')
    ref = {}
    for r in records(root / 'results/mechanics/common_restraint/common_factors.csv'):
        if r['K2_kNm'] == r['ForceK2_kNm'] and r['K3_kNm'] == r['ForceK3_kNm']:
            key = (r['CaseID'], r['Angle_deg'], r['Segments'], r['K2_kNm'], r['K3_kNm'])
            ref[key] = (float(r['AlphaLower']) + float(r['AlphaUpper'])) / 2
    factors, contrasts, pairs = [], [], {}
    for row in jobs:
        job, case, stage = row['Job'], row['CaseID'], row['Setting']
        key = tuple(row[k] for k in ('CaseID', 'AngleDeg', 'Segments', 'K2_kNm', 'K3_kNm'))
        value, mode = least_positive(eigen, job)
        alpha = ref[key]
        score = mac(vector(modes, job), vector(b33, job))
        factors.append(dict(Job=job, CaseID=case, Setting=stage, FirstPositiveIndex=mode,
                            Reference=alpha, Abaqus=value, RelativeDifferencePct=100*(value/alpha-1),
                            TranslationMAC=score))
        pairs[case, stage] = (alpha, value)
    alignment = []
    for case in sorted({r['CaseID'] for r in jobs}):
        a, b = case + '_HL', case + '_LH'
        mr = mac(vector(modes, a), vector(modes, b))
        mb = mac(vector(b33, a), vector(b33, b))
        dr, db = (100*(pairs[case, 'LH'][i]/pairs[case, 'HL'][i]-1) for i in (0, 1))
        alignment.append(dict(CaseID=case, Reference_LH_vs_HL_pct=dr, Abaqus_LH_vs_HL_pct=db,
                              Reference_HL_LH_MAC=mr, Abaqus_HL_LH_MAC=mb))
        for label, fn in [('HL_from_LL_pct', lambda a,b,c,d: 100*(b/a-1)),
                          ('LH_from_LL_pct', lambda a,b,c,d: 100*(c/a-1)),
                          ('HH_from_HL_pct', lambda a,b,c,d: 100*(d/b-1)),
                          ('HH_from_LH_pct', lambda a,b,c,d: 100*(d/c-1)),
                          ('HH_from_LL_pct', lambda a,b,c,d: 100*(d/a-1)),
                          ('ProductError_pct', lambda a,b,c,d: 100*(b*c/(a*d)-1)),
                          ('C23', lambda a,b,c,d: math.log(a*d/(b*c)))]:
            u,v = (fn(*(pairs[case, state][i] for state in ('LL', 'HL', 'LH', 'HH'))) for i in (0,1))
            contrasts.append(dict(CaseID=case, Contrast=label, Reference=u, Abaqus=v, Difference=v-u))
    output.mkdir(parents=True, exist_ok=True)
    write(output / 'mixed_modes.csv', alignment)
    write(output / 'factors.csv', factors)
    write(output / 'contrasts.csv', contrasts)
    print('Maximum absolute relative factor difference (%)', max(abs(s['RelativeDifferencePct']) for s in factors))
    print('Minimum translation MAC', min(s['TranslationMAC'] for s in factors))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', type=Path, required=True)
    ap.add_argument('--work', type=Path, required=True)
    ap.add_argument('--tables-only', action='store_true')
    args = ap.parse_args()
    archive, directory = args.root.resolve(), args.work.resolve()
    require(directory != archive and archive not in directory.parents, 'Choose a work directory outside the archive')
    source = archive / 'extended/independent_towers' if args.tables_only else directory
    compare(archive, source, directory, not args.tables_only)

