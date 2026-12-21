import argparse
import csv
from pathlib import Path


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def summarise(path):
    records = read(path)
    first = records[0]
    for key in ("CaseID", "Segments", "Setting", "Lower", "Upper", "UpperRow",
                "UpperAngle_deg"):
        assert all(row[key] == first[key] for row in records)
    assert first["Segments"] == "8"
    assert all(row["CandidateRow"] == first["UpperRow"] for row in records)
    intervals = sorted((float(row["Start_deg"]), float(row["End_deg"])) for row in records)
    assert all(b - a == 15 / 64 and 0 <= a < b <= 360 for a, b in intervals)
    assert len(intervals) == len(set(intervals))
    x = float(first["UpperAngle_deg"])
    assert any(left <= x <= right for left, right in intervals)
    low, high = float(first["Lower"]), float(first["Upper"])
    assert 0 < low < high
    sectors = sorted({(a % 90, a % 90 + b - a) for a, b in intervals})
    copies = sorted((a + k * 90, b + k * 90) for a, b in sectors for k in range(4))
    assert copies == intervals
    centre = x % 90
    def shift(a):
        return centre + (a - centre + 45) % 90 - 45
    folded = sorted((shift(a), shift(b)) for a, b in sectors)
    assert all(a < b for a, b in folded)
    assert all(p[1] == q[0] for p, q in zip(folded, folded[1:]))
    return dict(CaseID=first["CaseID"], Setting=first["Setting"],
                Row=first["UpperRow"], AngleLo_deg=folded[0][0],
                AngleHi_deg=folded[-1][1], Lower=low, Upper=high,
                RelativeWidth_pct=100 * (high / low - 1))


def main():
    parser = argparse.ArgumentParser(description="Summarise load envelopes for the eight-subsegment models.")
    parser.add_argument("directory", type=Path, help="Folder of sector results")
    parser.add_argument("output", type=Path, help="Destination for the three tables")
    args = parser.parse_args()
    paths = sorted(args.directory.glob("sectors_*.csv"))
    states = [summarise(p) for p in paths]
    assert len(states) == 16
    groups = sorted(set(r["CaseID"] for r in states))
    assert len(groups) == 4
    changes = []
    errors = []
    for case in groups:
        rows = {r["Setting"]: r for r in states if r["CaseID"] == case}
        assert set(rows) == {"LL", "HL", "LH", "HH"}
        low = rows["HL"]["Lower"] * rows["LH"]["Lower"] / (
            rows["LL"]["Upper"] * rows["HH"]["Upper"])
        high = rows["HL"]["Upper"] * rows["LH"]["Upper"] / (
            rows["LL"]["Lower"] * rows["HH"]["Lower"])
        errors.append(dict(CaseID=case, ProductErrorLo_pct=100 * (low - 1),
                           ProductErrorHi_pct=100 * (high - 1)))
        for setting in ("HL", "LH", "HH"):
            ll, new = rows["LL"], rows[setting]
            low = 100 * (new["Lower"] / ll["Upper"] - 1)
            high = 100 * (new["Upper"] / ll["Lower"] - 1)
            changes.append(dict(CaseID=case, Start="LL", End=setting,
                                ChangeLo_pct=low, ChangeHi_pct=high))
    args.output.mkdir(parents=True, exist_ok=True)
    write(args.output / "critical_sectors.csv", states)
    write(args.output / "envelope_changes.csv", changes)
    write(args.output / "product_errors.csv", errors)


if __name__ == "__main__":
    main()
