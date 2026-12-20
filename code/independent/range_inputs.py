import argparse
import csv
import re
from collections import defaultdict
from decimal import Decimal, localcontext
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[2]
SHEET = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
REL = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id'


def check(v, key):
    if not v:
        raise ValueError(str(key))


def col(name):
    j = 0
    for c in re.match('[A-Z]+', name).group(0):
        j = 26*j+ord(c)-64
    return j


def convert(z, channel, file, names):
    sheet = ET.fromstring(z.read(file))
    data = {}
    for c in sheet.iter(SHEET+'c'):
        i = int(re.search('[0-9]+$', c.get('r')).group(0))
        j = col(c.get('r'))
        v = c.findtext(SHEET+'v')
        if v is None:
            continue
        check(c.find(SHEET+'f') is None, 'formulas')
        key = i, j
        check(key not in data, key)
        data[key] = names[int(v)] if c.get('t') == 's' else Decimal(v)
    check(channel in data[1, 1] and 'Cycle range' in data[1, 1], channel)
    check('kNm' in data[1, 1] and 'Cycle mean' in data[2, 1], 'units')
    summed = defaultdict(Decimal)
    nonempty = 0
    for i in range(3, 131):
        check(data[i, 1].is_finite(), (i, 1))
        for j in range(2, 130):
            count = data[i, j]
            value = data[2, j]
            check(count.is_finite() and count >= 0, (i, j))
            check(value.is_finite() and value >= 0, (2, j))
            summed[value] += count
            nonempty += int(count > 0)
    positive = sorted(k for k, v in summed.items() if v > 0 and k > 0)
    rows = [dict(Channel=channel, Range_kNm=x, Range_Nmm=x*10**6, Cycles=summed[x])
            for x in positive]
    stats = dict(Channel=channel, MeanBins=128, RangeBins=128, NonzeroCells=nonempty,
                 PositiveRanges=len(positive), TotalCycles=sum(summed.values()),
                 RetainedCycles=sum(summed[x] for x in positive),
                 MinRange_kNm=min(positive), MaxRange_kNm=max(positive))
    return rows, stats


def main():
    p = argparse.ArgumentParser(description='Collapse counts at equal cycle ranges for the two supplied moment spectra.')
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    source = ROOT/'inputs/raw_originals/workbooks/Markov_matrices.xlsx'
    ranges, summary = [], []
    with localcontext() as ctx, ZipFile(source) as z:
        ctx.prec = 50
        rel = {r.get('Id'): r.get('Target') for r in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
        names = [''.join(a.itertext()) for a in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        for tab in ET.fromstring(z.read('xl/workbook.xml')).iter(SHEET+'sheet'):
            name = tab.get('name')
            file = rel[tab.get(REL)]
            path = file[1:] if file.startswith('/') else 'xl/'+file
            data, totals = convert(z, name, path, names)
            ranges.extend(data)
            summary.append(totals)
            print(totals)
    check(sorted(z['Channel'] for z in summary) == ['My', 'Mz'], 'channels')
    for name, v in [('range_counts', ranges), ('moment_channels', summary)]:
        with (args.output/(name+'.csv')).open('w', encoding='utf-8', newline='') as f:
            out = csv.DictWriter(f, v[0].keys())
            out.writeheader()
            out.writerows(v)


if __name__ == '__main__':
    main()

