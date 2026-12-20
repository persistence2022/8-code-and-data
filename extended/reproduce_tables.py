import argparse
import csv
import math
from pathlib import Path
import shutil
import subprocess
import sys


def read(file):
    with file.open(encoding='utf-8-sig', newline='') as fp:
        return list(csv.reader(fp))


def equal(x,y):
    if x==y:
        return True
    try:
        return math.isclose(float(x),float(y),rel_tol=1e-10,abs_tol=1e-10)
    except ValueError:
        return False


def compare(reference, regenerated):
    a,b=read(reference),read(regenerated)
    if not a or len(a)!=len(b) or a[0]!=b[0]:
        raise ValueError(f'Table size or header mismatch: {reference.name}')
    for ix,(ra,rb) in enumerate(zip(a[1:],b[1:]),2):
        if len(ra)!=len(rb) or not all(equal(x,y) for x,y in zip(ra,rb)):
            raise ValueError(f'Mismatch in {reference.name}, row {ix}')
    return len(a)-1


def main():
    p=argparse.ArgumentParser(description='Recreate secondary tables and check them against the distributed CSVs.\n\nUse Python 3.12 or later without -O. No commercial solver is launched.')
    p.add_argument('--output',type=Path,required=True,help='New folder outside the data archive')
    args=p.parse_args()
    work=args.output.resolve()
    src=Path(__file__).resolve().parent
    root=src.parent
    if work.is_relative_to(root) or work.exists():
        raise ValueError('Choose a new directory outside Data and Code.')
    if sys.flags.optimize:
        raise ValueError('Run without -O so the numerical checks remain active.')
    work.mkdir(parents=True)
    def run(script,*opts):
        subprocess.run([sys.executable,'-B',str(src/script),*map(str,opts)],cwd=root,check=True)
    run('mass/mass_diagnostics.py','--root',root,'--output',work/'mass')
    run('mechanics/biaxial_diagnostics.py','--root',root,'--output',work/'mechanics')
    run('mechanics/verify_diagnostics.py','--results',work/'mechanics')
    tables=src/'qualification/tables'
    run('qualification/summarize.py','--root',root,'--budget',src/'budget','--checks',tables,
        '--output',work/'qualification')
    run('qualification/fatigue_groups.py','--root',root,'--checks',tables,
        '--output',work/'qualification')
    aba=Path('abaqus_check/package')
    run(aba/'write_decks.py','--root',root,'--work',work/'abaqus')
    shutil.copyfile(src/aba/'roots.csv',work/'abaqus/roots.csv')
    run(aba/'collect.py','--root',root,'--work',work/'abaqus','--tables-only')
    run('compile_results.py',root,'--output',work/'comparisons')
    references={
        'mass':(src/'mass/tables',sorted(f.name for f in (src/'mass/tables').glob('*.csv'))),
        'mechanics':(src/'mechanics/results',sorted(f.name for f in (src/'mechanics/results').glob('*.csv'))),
        'qualification':(tables,['search_checkpoints.csv','screening_comparisons.csv',
                                 'unique_scenario_results.csv','selective_updates.csv','fatigue_groups.csv']),
        'abaqus':(src/aba,['input_manifest.csv','factors.csv','contrasts.csv']),
        'comparisons':(src,['bound_comparison.csv','envelope_comparison.csv','budget_comparison.csv'])
    }
    log=[]
    for group,(folder,names) in references.items():
        for filename in names:
            n=compare(folder/filename,work/group/filename)
            log.append((group,filename,n))
    if len(log)!=29:
        raise ValueError('Expected 29 reference tables')
    with (work/'table_checks.csv').open('w',encoding='utf-8',newline='') as fp:
        wr=csv.writer(fp,lineterminator='\n')
        wr.writerow(['Group','Table','DataRowsMatched'])
        wr.writerows(log)
    print('All',len(log),'reconstructed tables match the distributed archive.')


if __name__=='__main__':
    main()

