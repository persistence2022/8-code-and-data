import argparse
import csv
from math import isclose, isfinite
from pathlib import Path
from statistics import median


SAMPLES = {
    "Two": (0, 1),
    "Quarter": (0, 0.25, 1),
    "Midpoint": (0, 0.5, 1),
    "ThreeQuarter": (0, 0.75, 1),
    "Five": (0, 0.25, 0.5, 0.75, 1),
}
TOLERANCE_PCT = 5.0


def require(condition, label):
    if not condition:
        raise ValueError(label)


def number(row, key):
    x = float(row[key])
    require(isfinite(x), f"Invalid {key} in {row}")
    return x


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def index(rows, key):
    result = {}
    for row in rows:
        k = key(row)
        require(k not in result, f"Duplicate record {k}")
        result[k] = row
    return result


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def error_pct(value, reference):
    return 100 * (value / reference - 1)


def contrasts(root):
    rows = read(root / "extended/mechanics/results/design_contrasts.csv")
    rows = [r for r in rows if r["Segments"] == "8" and r["Angle"] in ("30", "60")]
    fields = index(rows, lambda r: (r["CaseID"], r["Angle"], r["Field"]))
    cases = sorted({r["CaseID"] for r in rows})
    require(len(cases) == 48, "Expected 48 design IDs")
    hh = []
    for case in cases:
        for angle in ("30", "60"):
            eq = fields[case, angle, "Equilibrium"]
            fixed = fields[case, angle, "FixedLL"]
            ll, hl, lh, target = (number(eq, k) for k in ("LL", "HL", "LH", "HH"))
            require(isclose(ll, number(fixed, "LL")), f"Inconsistent LL for {case}")
            product = hl * lh / ll
            additive = hl + lh - ll
            frozen = number(fixed, "HH")
            for method, value in (("Product", product), ("Additive", additive)):
                require(isclose(error_pct(value, target), number(eq, method + "ErrorPct"),
                                abs_tol=1e-9), f"Inconsistent {method} error for {case}")
            hh.append(dict(CaseID=case, AngleDeg=angle, Layout=eq["Layout"], HH=target,
                           Product=product, Additive=additive, FixedLL=frozen,
                           ProductErrorPct=error_pct(product, target),
                           AdditiveErrorPct=error_pct(additive, target),
                           FixedLLErrorPct=error_pct(frozen, target)))
    return hh


def work_comparison(root):
    source = root / "extended/work_projection"
    screen = index(read(source / "screen.csv"),
                   lambda r: (r["CaseID"], r["Angle"], r["Target"]))
    fields = index(read(source / "readapted.csv"),
                   lambda r: (r["CaseID"], r["Angle"], {"2": "HL", "3": "LH"}[r["Axis"]]))
    require(fields.keys() == screen.keys() and len(fields) == 192, "Unmatched work terms")
    states = {"2500": "L", "25000": "H"}
    rows = read(root / "results/mechanics/common_restraint/common_factors.csv")
    rows = [r for r in rows if r["Segments"] == "8" and r["Angle_deg"] in ("30", "60")
            and all(r[k] == r["Force" + k] for k in ("K2_kNm", "K3_kNm"))]
    equilibrium = index(rows, lambda r: (r["CaseID"], r["Angle_deg"],
                                         states[r["K2_kNm"]] + states[r["K3_kNm"]]))
    steps = []
    for key, r in sorted(fields.items()):
        case, angle, target = key
        screen_row = screen[key]
        before, after = equilibrium[case, angle, "LL"], equilibrium[key]
        initial = number(before, "AlphaLower")
        lo, hi = number(after, "AlphaLower"), number(after, "AlphaUpper")
        require(0 < lo <= number(screen_row, "AlphaTarget") <= hi, key)
        require(hi < initial or lo > number(before, "AlphaUpper"), key)
        delta = number(r, "GeometricPct") / 100
        fixed = number(r, "RitzFixed")
        require(fixed > 0 and delta > -1, key)
        linear = fixed * (1 - delta)
        quotient = fixed / (1 + delta)
        require(isclose(quotient, number(screen_row, "FixedModeQuotient")), key)
        require(isclose(quotient - linear, fixed * delta**2 / (1 + delta), abs_tol=1e-12), key)
        require(quotient >= hi and int(hi < initial) == int(screen_row["Decrease"]), key)
        steps.append(dict(CaseID=case, AngleDeg=angle, Target=target, LLLower=initial,
                          TargetLower=lo, TargetUpper=hi, Decrease=int(hi < initial),
                          RitzFixed=fixed, DeltaG=delta, Linear=linear, Quotient=quotient,
                          LinearBelowLL=int(linear < initial), QuotientBelowLL=int(quotient < initial),
                          LinearBelowTarget=int(linear < lo), QuotientBelowTarget=int(quotient < lo)))
    return steps


def interval(factors, samples, t, upper):
    left = max(s for s in samples if s < t)
    right = min(s for s in samples if t < s)
    lower = ((right - t) * factors[left] + (t - left) * factors[right]) / (right - left)
    require(0 < lower <= upper, f"Invalid interval at {t}")
    estimate = 2 * lower * upper / (lower + upper)
    ritz_bound = error_pct(upper, lower)
    point_bound = 100 * (upper - lower) / (upper + lower)
    return lower, estimate, ritz_bound, point_bound


def path_comparison(root, anchor_path):
    source = read(root / "extended/modal_study/path.csv")
    paths = index(source, lambda r: (r["CaseID"], number(r, "t")))
    factors = index(read(anchor_path), lambda r: (r["CaseID"], r["Basis"], number(r, "t")))
    cases = sorted({case for case, t in paths})
    require(len(cases) == 4 and len(paths) == 84 and len(factors) == 336, "Path size mismatch")
    grid = [i / 20 for i in range(21)]
    results = []
    for case in cases:
        reference = {t: number(paths[case, t], "Factor") for t in grid}
        for t in grid:
            row = paths[case, t]
            exact = reference[t]
            require(row["Force"] == "LL" and exact > 0, (case, t))
            upper = {name: number(factors[case, name, t], "RitzFactor")
                     for name in SAMPLES if name != "Two"}
            upper["Two"] = number(row, "TwoModeFactor")
            require(isclose(upper["Midpoint"], number(row, "ThreeModeFactor"), rel_tol=1e-7),
                    f"Midpoint mismatch at {case}, {t}")
            for name, samples in SAMPLES.items():
                u = upper[name]
                require(upper["Five"] <= u * (1 + 1e-7) and u <= upper["Two"] * (1 + 1e-7),
                        f"Nested spaces disagree at {case}, {t}")
                if t in samples:
                    require(isclose(u, exact, rel_tol=1e-7), (case, name, t))
            if t in SAMPLES["Midpoint"]:
                continue
            names = ("Two", "Midpoint") if t in SAMPLES["Five"] else SAMPLES
            for name in names:
                u = upper[name]
                lower, q, ritz_bound, point_bound = interval(reference, SAMPLES[name], t, u)
                require(lower <= exact <= u, f"Factor outside interval at {case}, {t}")
                require(abs(error_pct(q, exact)) <= point_bound + 1e-10, (case, name, t))
                out = dict(CaseID=case, t=t, Basis=name, CommonGrid=int(t not in SAMPLES["Five"]),
                           Factor=exact, Chord=lower, Ritz=u, Minimax=q,
                           ChordErrorPct=error_pct(lower, exact), RitzErrorPct=error_pct(u, exact),
                           MinimaxErrorPct=error_pct(q, exact), RitzBoundPct=ritz_bound,
                           MinimaxBoundPct=point_bound, Quadratic="", QuadraticErrorPct="")
                if name == "Midpoint":
                    value = ((1 - t) * (1 - 2*t) * reference[0] + 4*t*(1 - t) * reference[0.5]
                             + t * (2*t - 1) * reference[1])
                    out.update(Quadratic=value, QuadraticErrorPct=error_pct(value, exact))
                results.append(out)
    require(len(results) == 336, "Unexpected comparison count")
    return results


def grouped(rows):
    yield "All", rows
    for case in sorted({r["CaseID"] for r in rows}):
        yield case, [r for r in rows if r["CaseID"] == case]


def summaries(hh, steps, paths):
    factors, work, modes = [], [], []
    for case, group in grouped(hh):
        for method in ("Product", "Additive", "FixedLL"):
            signed = [r[method + "ErrorPct"] for r in group]
            absolute = list(map(abs, signed))
            factors.append(dict(CaseID=case, Method=method, Count=len(group),
                                MedianAbsPct=median(absolute), MaxAbsPct=max(absolute),
                                Overestimates=sum(e > 0 for e in signed)))
    for case, group in grouped(steps):
        for method in ("Linear", "Quotient"):
            below = [r for r in group if r[method + "BelowLL"]]
            work.append(dict(CaseID=case, Method=method, Count=len(group),
                             Decreases=sum(r["Decrease"] for r in group),
                             BelowLL=len(below), DecreasesBelowLL=sum(r["Decrease"] for r in below),
                             BelowTarget=sum(r[method + "BelowTarget"] for r in group)))
    for grid, names in (("Midpoint", ("Two", "Midpoint")), ("Common", SAMPLES)):
        for name in names:
            sample = [r for r in paths if r["Basis"] == name and (grid == "Midpoint" or r["CommonGrid"])]
            require(len(sample) == (72 if grid == "Midpoint" else 64), f"Sample size for {name}")
            for case, group in grouped(sample):
                for method in ("Chord", "Ritz", "Minimax", "Quadratic"):
                    if method == "Quadratic" and name != "Midpoint":
                        continue
                    errors = [abs(r[method + "ErrorPct"]) for r in group]
                    record = dict(Grid=grid, CaseID=case, Basis=name, Method=method,
                                  Count=len(group), MedianAbsPct=median(errors), MaxAbsPct=max(errors),
                                  Above5Pct=sum(e > TOLERANCE_PCT for e in errors),
                                  MaxBoundPct="", BoundAtMost5Pct="")
                    if method in ("Ritz", "Minimax"):
                        bounds = [r[method + "BoundPct"] for r in group]
                        record.update(MaxBoundPct=max(bounds),
                                      BoundAtMost5Pct=sum(v <= TOLERANCE_PCT for v in bounds))
                    modes.append(record)
    return factors, work, modes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--anchors", type=Path, default=Path(__file__).with_name("anchor_factors.csv"))
    args = parser.parse_args()
    hh = contrasts(args.root)
    steps = work_comparison(args.root)
    modes = path_comparison(args.root, args.anchors)
    args.output.mkdir(parents=True, exist_ok=True)
    totals = summaries(hh, steps, modes)
    for name, rows, summary in zip(("biaxial", "work", "paths"), (hh, steps, modes), totals):
        write(args.output / f"{name}.csv", rows)
        write(args.output / f"{name}_summary.csv", summary)


if __name__ == "__main__":
    main()
