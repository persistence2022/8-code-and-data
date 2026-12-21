import argparse
import csv
from math import isfinite
from pathlib import Path


def path_bounds(case, name, u):
    step = 5 if name == "Five" else 10
    if set(u) != set(range(21)) or any(not isfinite(v) or v <= 0 for v in u.values()):
        raise ValueError(f"Invalid path for {case}, {name}")
    slopes = [u[i+1] - u[i] for i in range(20)]
    if any(b > a for a, b in zip(slopes, slopes[1:])):
        raise ValueError(f"Ritz values are not concave for {case}, {name}")
    intervals = []
    for i in range(20):
        first = step * (i // step)
        last = first + step
        candidates = [0.0, 1.0]
        extensions = []
        if i > 0:
            extensions.append((u[i], slopes[i-1]))
        if i < 19:
            extensions.append((u[i+1] - slopes[i+1], slopes[i+1]))
        if len(extensions) == 2:
            (a, b), (c, d) = extensions
            if b > d:
                x = (c - a) / (b - d)
                if 0 < x < 1:
                    candidates.append(x)
        trial = []
        for x in candidates:
            y = (i - first + x) / step
            lower = (1 - y) * u[first] + y * u[last]
            envelope = min(a + b*x for a, b in extensions)
            if envelope < lower * (1 - 1e-12):
                raise ValueError(f"Empty interval for {case}, {name}, grid index {i}")
            trial.append((envelope / lower, (i+x)/20, lower, envelope))
        ratio, t, lower, envelope = max(trial)
        intervals.append(dict(CaseID=case, Basis=name, Left=i/20, Right=(i+1)/20,
                              EnvelopePeakT=t, Chord=lower, UpperEnvelope=envelope,
                              RitzBoundPct=100*(ratio-1), MinimaxBoundPct=100*(ratio-1)/(ratio+1)))
    return intervals


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--anchors", type=Path, default=Path(__file__).with_name("anchor_factors.csv"))
    args = parser.parse_args()
    paths = {}
    with args.anchors.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            name = row["Basis"]
            if name not in ("Midpoint", "Five"):
                continue
            values = paths.setdefault((row["CaseID"], name), {})
            t = float(row["t"])
            i = round(t*20)
            if t != i/20 or i in values:
                raise ValueError(f"Unexpected abscissa at {row}")
            values[i] = float(row["RitzFactor"])
    if len(paths) != 8 or len({case for case, name in paths}) != 4:
        raise ValueError("Expected two bases for each of four towers")
    rows = []
    for (case, name), u in sorted(paths.items()):
        rows.extend(path_bounds(case, name, u))
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "path_envelope.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
