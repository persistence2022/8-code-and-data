import csv
from pathlib import Path


def summarize(rows, field, mesh):
    grid = [r for r in rows if r["Field"] == field and int(r["Segments"]) == mesh]
    above = [r for r in grid if min(float(r[c]) for c in ("LL", "HL", "LH", "HH")) > 1]
    over = [r for r in above if float(r["ProductErrorLowerPct"]) > 0]
    under = [r for r in above if float(r["ProductErrorUpperPct"]) < 0]
    print(f"{field}, n = {mesh}")
    print(f"All four factors above unity: {len(above)} of {len(grid)} rectangles")
    print(f"Overestimates: {len(over)}, underestimates: {len(under)}, "
          f"unresolved: {len(above) - len(over) - len(under)}")
    for case, layout in (("C005_T1", "X3"), ("C005_T4", "Chevron")):
        matched = [r for r in over if r["CaseID"] == case]
        counts = [sum(int(r["Angle"]) == angle for r in matched) for angle in (30, 60)]
        print(f"{layout} overestimates at 30 and 60 degrees: {counts[0]}, {counts[1]}")

    sample = {int(r["K3High_kNm"]): r for r in above
              if r["Layout"] == "X3" and int(r["Angle"]) == 30
              and int(r["K2Low_kNm"]) == 2500 and int(r["K2High_kNm"]) == 100000
              and int(r["K3Low_kNm"]) == 1000}
    print("X3 at 30 degrees, k2 from 2.5 to 100 MN m/rad, lower k3 = 1 MN m/rad")
    base = float(sample[10000]["HL"]) / float(sample[10000]["LL"])
    print(f"Gain at k3 = 1 MN m/rad: {100 * (base - 1):.6f}%")
    for k3 in (10000, 100000):
        r = sample[k3]
        ratio = float(r["HH"]) / float(r["LH"])
        print(f"Gain at k3 = {k3 // 1000} MN m/rad: {100 * (ratio - 1):.6f}%, "
              f"product error: {100 * (base / ratio - 1):+.6f}%")
    print()


if __name__ == "__main__":
    source = Path(__file__).resolve().parent / "extended/mechanics/results/c005_rectangles.csv"
    with source.open(encoding="utf-8-sig", newline="") as stream:
        data = list(csv.DictReader(stream))
    for setting in (("Equilibrium", 8), ("Equilibrium", 4), ("P0", 4)):
        summarize(data, *setting)

