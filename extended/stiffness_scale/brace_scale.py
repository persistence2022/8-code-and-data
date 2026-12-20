import argparse
import csv
from pathlib import Path
from statistics import median

root = Path(__file__).resolve().parents[2]
parser = argparse.ArgumentParser(description="Calculate the bending stiffness scale EI/length for the selected braces.")
parser.add_argument("--output", type=Path, required=True)
out = parser.parse_args().output

def records(name):
    with (root / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

sections = {r["ID"]: r for r in records("inputs/mass/catalogue.csv")}
designs = {
    (r["CaseID"], r["GroupID"]): sections[r["SectionID"]]
    for r in records("results/section_starts/start_vectors.csv")
    if r["Start"] == "commonRoleSmall"
}
scales = {}
for r in records("inputs/mass/physical_members.csv"):
    if int(r["MemberClass"]) != 2:
        continue
    case = r["CaseID"]
    sec = designs[case, r["GroupID"]]
    scale = 206000 * float(sec["I_mm4"]) / float(r["Length_mm"]) / 1e9
    scales.setdefault(case, []).append(scale)

groups = [("All", ""), ("X3", "_T1"), ("Lambda", "_T4")] + [(case, case) for case in sorted(scales)]
out.parent.mkdir(parents=True, exist_ok=True)
with out.open("w", encoding="utf-8", newline="") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(["Group", "Braces", "Min_MNm_per_rad", "Median_MNm_per_rad",
                     "Max_MNm_per_rad", "Strictly_between_2.5_and_25", "Percent"])
    for group, suffix in groups:
        values = [v for case in scales if case.endswith(suffix) for v in scales[case]]
        count = sum(2.5 < x < 25 for x in values)
        writer.writerow([group, len(values), f"{min(values):.9f}", f"{median(values):.9f}",
                         f"{max(values):.9f}", count, f"{100 * count / len(values):.6f}"])
