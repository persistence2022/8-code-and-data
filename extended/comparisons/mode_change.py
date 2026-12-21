from argparse import ArgumentParser
from csv import DictReader, DictWriter
from math import isclose, isfinite
from pathlib import Path
from statistics import median


def load(path):
    targets = {"2": "HL", "3": "LH"}
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in DictReader(stream):
            target = row["Target"] if "Target" in row else targets[row["Axis"]]
            key = row["CaseID"], int(row["Angle"]), target
            if key in rows:
                raise ValueError(f"Duplicate setting in {path.name}: {key}")
            rows[key] = row
    return rows


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def steps(source):
    original = load(source / "work.csv")
    adapted = load(source / "readapted.csv")
    screen = load(source / "screen.csv")
    layouts = {"T1": "X3", "T4": "Lambda"}
    designs = {key[0] for key in original}
    keys = {(case, angle, target) for case in designs
            for angle in (30, 60) for target in ("HL", "LH")}
    if len(designs) != 48 or not (keys == original.keys() == adapted.keys() == screen.keys()):
        raise ValueError("Expected two directions and two steps from LL for each of 48 designs")
    for key in sorted(keys):
        case, angle, target = key
        a, b, s = original[key], adapted[key], screen[key]
        ll = float(a["RitzLL"])
        first = float(a["ElasticPct"])
        second = float(b["FixedGainPct"])
        mac = float(b["MAC"])
        g0, g1 = float(a["GeometricPct"]), float(b["GeometricPct"])
        if not (0 <= mac <= 1 and ll > 0 and min(g0, g1) > -100 and first >= second - 1e-7):
            raise ValueError(f"Invalid fixed-force comparison at {key}")
        pairs = [
            (ll, float(b["RitzLL"])),
            (ll * (1 + second / 100), float(b["RitzFixed"])),
            (ll * (100 + first) / (100 + g0), float(s["LLModeQuotient"])),
            (ll * (100 + second) / (100 + g1), float(s["FixedModeQuotient"])),
        ]
        if not all(isfinite(y) and isclose(x, y, rel_tol=1e-8) for x, y in pairs):
            raise ValueError(f"Inconsistent factors at {key}")
        change = float(s["ChangePct"])
        decrease = int(s["Decrease"])
        if not isfinite(change) or decrease != int(change < 0):
            raise ValueError(f"Inconsistent sign at {key}")
        yield dict(CaseID=case, Layout=layouts[case.rsplit("_", 1)[1]], Angle=angle,
                   Target=target, EquilibriumChangePct=change, Decrease=decrease,
                   MAC=mac, InitialModeGainPct=first, AdaptedModeGainPct=second,
                   InitialWorkChangePct=g0, AdaptedWorkChangePct=g1)


def summarise(rows, layout):
    subset = [r for r in rows if r["Layout"] == layout and r["Decrease"]]
    mac = [r["MAC"] for r in subset]
    return dict(Layout=layout, Decreases=len(subset), MinimumMAC=min(mac),
                MedianMAC=median(mac), MaximumMAC=max(mac),
                MACBelow0p05=sum(x < 0.05 for x in mac),
                MedianInitialModeGainPct=median(r["InitialModeGainPct"] for r in subset),
                MedianAdaptedModeGainPct=median(r["AdaptedModeGainPct"] for r in subset),
                MedianAbsWorkChangeDifferencePP=median(
                    abs(r["InitialWorkChangePct"] - r["AdaptedWorkChangePct"]) for r in subset))


def main():
    here = Path(__file__).resolve().parent
    parser = ArgumentParser(description="Compare translational MAC and fixed-force gains for steps from LL.")
    parser.add_argument("--source", type=Path, default=here.parent / "work_projection")
    parser.add_argument("--output", type=Path, default=here)
    args = parser.parse_args()
    rows = list(steps(args.source))
    summary = [summarise(rows, layout) for layout in ("X3", "Lambda")]
    args.output.mkdir(parents=True, exist_ok=True)
    write(args.output / "mode_change.csv", rows)
    write(args.output / "mode_change_summary.csv", summary)


if __name__ == "__main__":
    main()
