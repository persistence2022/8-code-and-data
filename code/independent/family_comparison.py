from pathlib import Path
import argparse
import csv
from collections import defaultdict
import json
from statistics import mean, median

ROOT = Path(__file__).resolve().parents[2]
INP = ROOT/'inputs/inherited_prediction'
DATA = INP/'results'


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as fp:
        return list(csv.DictReader(fp))


def write(path, rows):
    with path.open('w', encoding='utf-8', newline='') as fp:
        out = csv.DictWriter(fp, fieldnames=rows[0].keys())
        out.writeheader()
        out.writerows(rows)


def geometry(row):
    return int(row['Nseg']), float(row['Db_mm']), float(row['Eta'])


def assemble():
    settings = json.loads((INP/'config/formal_lock.json').read_text(encoding='utf-8-sig'))
    training = read(DATA/'prediction_training_initial/training_manifest.csv')
    prediction = read(DATA/'confirmation_predictions_initial/pair_inputs.csv')
    sizing = read(ROOT/'inputs/mass/geometry_registry.csv')
    a, b, c = ({geometry(row) for row in seq} for seq in (training, prediction, sizing))
    assert (len(a), len(b), len(c), len(a|b|c)) == (12, 40, 24, 76)
    assert len({row['FamilyID'] for row in training}) == len(training) == 12
    assert len({row['FamilyID'] for row in prediction}) == len(prediction) == 40
    assert len({row['BlockID'] for row in sizing}) == 8
    assert len(set(p['CVFold'] for p in training)) == 5
    assert all(row['UsedForTraining']=='1' for row in training)
    crit = float(settings['PredictionOptions']['SignTolerance'])
    candidates = defaultdict(list)
    for row in read(DATA/'confirmatory_initial/search_summary.csv'):
        assert int(row['BudgetCalls']) == settings['BudgetCalls']
        assert 0 < int(row['SearchCalls']) <= settings['BudgetCalls']
        assert int(row['FineFeasible']) == int(float(row['FineRatio']) <= 1.0001)
        assert geometry(row) in b
        candidates[row['CaseID']].append(row)
    assert len(candidates) == 80
    assert all(len(rows) == 3 and {r['StartType'] for r in rows} == set(settings['StartTypes'])
               for rows in candidates.values())
    qualified = read(DATA/'confirmatory_initial/case_comparison.csv')
    assert all(min(float(u['Mass_kg']) for u in candidates[r['CaseID']] if int(u['FineFeasible'])) ==
               float(r['BestMass_kg']) for r in qualified)
    assert len(qualified) == 80
    records = read(DATA/'confirmation_evaluation/evaluation_detail.csv')
    assert len(records) == len(set((s['Model'], s['PairID']) for s in records)) == 160
    details, summary = [], []
    by_family = {r['FamilyID']:r for r in prediction}
    for tolerance in (1e-4, 1e-6):
        n = sum(float(t['FineRatio']) <= 1+tolerance for rows in candidates.values() for t in rows)
        mass = {k:min(float(t['Mass_kg']) for t in rows if float(t['FineRatio']) <= 1+tolerance)
                for k,rows in candidates.items()}
        for s in records:
            f = s['FamilyID']
            p = by_family[f]
            x, y = mass[p['CaseID_A']], mass[p['CaseID_B']]
            contrast = 2*(x-y)/(x+y)
            estimate = float(s['PredictedMargin'])
            eligible, abstain = abs(contrast) > crit, abs(estimate) <= crit
            correct = eligible and not abstain and estimate*contrast > 0
            if tolerance == 1e-4:
                assert abs(contrast - float(s['ObservedMargin'])) < 1e-12
                assert abs(abs(estimate-contrast) - float(s['AbsoluteError'])) < 1e-12
                assert eligible == bool(int(s['SignEligible']))
                if eligible:
                    assert abstain == bool(int(s['PredictionNearZero']))
                    assert correct == bool(int(s['SignCorrect']))
            details.append(dict(Tolerance=tolerance, FamilyID=f, Model=s['Model'], MassX3_kg=x,
                                MassLambda_kg=y, Actual=contrast, Predicted=estimate,
                                Error_pp=100*abs(estimate-contrast), Eligible=int(eligible),
                                Abstained=int(eligible and abstain), CorrectSign=int(correct)))
        for key in sorted({s['Model'] for s in records}):
            sub = [d for d in details if d['Tolerance']==tolerance and d['Model']==key]
            errors = [d['Error_pp'] for d in sub]
            assert len(sub)==len({r['FamilyID'] for r in sub})==40
            summary.append(dict(Tolerance=tolerance,Model=key,Pairs=len(sub),PassingStarts=n,
                                MAE_pp=mean(errors),MedianError_pp=median(errors),MaximumError_pp=max(errors),
                                SignCases=sum(t['Eligible'] for t in sub),
                                Abstentions=sum(t['Abstained'] for t in sub),
                                CorrectSign=sum(t['CorrectSign'] for t in sub)))
    return details, summary


def main():
    parser = argparse.ArgumentParser(description='Reconstruct family contrasts from three starts at fixed response tolerances.')
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    details, summary = assemble()
    args.output.mkdir(exist_ok=True, parents=True)
    write(args.output/'family_contrasts.csv', details)
    write(args.output/'family_errors.csv', summary)
    for s in summary:
        print(s['Model'], s['Tolerance'], s['MAE_pp'], s['CorrectSign'], s['SignCases'])


if __name__ == '__main__':
    main()
