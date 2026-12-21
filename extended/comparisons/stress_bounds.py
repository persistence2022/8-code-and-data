from pathlib import Path
import argparse
import csv


def rows(folder, ratio):
    results = []
    for table in sorted(folder.glob('*/scenario_results.csv')):
        with table.open(encoding='utf-8-sig', newline='') as source:
            for item in csv.DictReader(source):
                damage = float(item['MaxFatigueDamage'])
                low, high = sorted((damage * ratio**3, damage * ratio**5))
                results.append((item['CaseID'], item['Scenario'], damage, ratio, low, high))
    if len(set(row[:2] for row in results)) != 144 or len(results) != 144:
        raise ValueError('Expected the three restraint states of 48 section assignments')
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Enclose maximum fatigue damage under uniform stress scaling.')
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    data = rows(root / 'results/mass_sampling/full_witness_sampling', 1.01)
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / 'stress_bounds.csv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(('CaseID', 'Scenario', 'Damage', 'StressRatio', 'Lower', 'Upper'))
        writer.writerows(data)

