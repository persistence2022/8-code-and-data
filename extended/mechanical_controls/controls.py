"""Compare mixed-axis factors, an isolated brace and the nominal axial yield scale."""
import argparse
import csv
import math
from fractions import Fraction
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[2]
CASES = ("D02_N06_T1", "D03_N04_T1", "V03_N04_T1", "V03_N04_T4")
CHEVRON = "V03_N04_T4"
L, H = 2500, 25000  # kN m per radian
YOUNG = 206000.0  # MPa


def records(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as source:
        yield from csv.DictReader(source)


def indexed(name, *keys):
    result = {}
    for record in records(name):
        key = tuple(record[k] for k in keys)
        if key in result:
            raise ValueError(f"Repeated key in {name}: {key}")
        result[key] = record
    return result


def save(folder, name, rows):
    with (folder / name).open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, ".14g") if isinstance(v, float) else v
                             for k, v in row.items()})


def read_factors(designs):
    factors = {}
    for r in records("results/mechanics/common_restraint/common_factors.csv"):
        case = r["CaseID"]
        if case not in designs:
            continue
        key = (case, *(int(r[f]) for f in ("Angle_deg", "Segments", "K2_kNm", "K3_kNm",
                                         "ForceK2_kNm", "ForceK3_kNm")))
        lo, hi = Fraction(r["AlphaLower"]), Fraction(r["AlphaUpper"])
        if key in factors or not 0 < lo <= hi:
            raise ValueError(f"Invalid factor interval for {key}")
        factors[key] = lo, hi
    return factors


def mixed_gap(factors, key, force):
    """Interval for 100 (LH / HL - 1) with a fixed or endpoint-specific force."""
    def factor(a, b):
        field = (a, b) if force is None else (force, force)
        return factors[(*key, a, b, *field)]

    lh, hl = factor(L, H), factor(H, L)
    low = 100 * (lh[0] / hl[1] - 1)
    high = 100 * (lh[1] / hl[0] - 1)
    if low <= 0 <= high:
        raise ValueError(f"Unresolved order at {key}, force {force}")
    return low, high


def rounded(value, upper):
    """Round the rational percentage outwards to twelve decimal places."""
    scale = 10**12
    integer = (math.ceil if upper else math.floor)(value * scale)
    return ("-" if integer < 0 else "") + f"{abs(integer)//scale}.{abs(integer)%scale:012d}"


def orders(out, designs, factors):
    ids = sorted(d for d in designs if designs[d]["Topology"] == "4")
    if len(ids) != 24:
        raise ValueError("Expected 24 chevron designs")
    rows, summaries = [], []
    for n in (4, 8):
        changes = {"LL": [], "HH": []}
        all_max, all_min, samples, eqmax = [], [], [], []
        for case in ids:
            for angle in (30, 60):
                key = case, angle, n
                diff = {tag: mixed_gap(factors, key, force)
                        for tag, force in (("LL", L), ("HH", H), ("Eq", None))}
                row = dict(CaseID=case, Angle_deg=angle, Segments=n)
                for tag, (lo, hi) in diff.items():
                    row[tag+"LowPct"] = rounded(lo, False)
                    row[tag+"HighPct"] = rounded(hi, True)
                    if tag != "Eq":
                        change = int((lo > 0) != (diff["Eq"][0] > 0))
                        row["ReversedFrom"+tag] = change
                        if change:
                            changes[tag].append((case, angle))
                        all_max.append(max(abs(lo), abs(hi)))
                    else:
                        all_min.append(min(abs(lo), abs(hi)))
                        samples.append(abs((lo+hi)/2))
                        eqmax.append(max(abs(lo), abs(hi)))
                rows.append(row)
        if changes["LL"] != changes["HH"]:
            raise ValueError("The two fixed fields give different sets of reversals")
        if n == 4:
            first = changes["LL"]
        elif first != changes["LL"]:
            raise ValueError("Mesh-dependent reversal set")
        summaries.append(dict(Segments=n, Pairs=len(samples), Reversals=len(changes["LL"]),
                              Reversals30=sum(a == 30 for _, a in changes["LL"]),
                              Reversals60=sum(a == 60 for _, a in changes["LL"]),
                              FixedAbsUpperPct=rounded(max(all_max), True),
                              EqAbsLowerPct=rounded(min(all_min), False),
                              EqAbsMedianPct=float(median(samples)),
                              EqAbsUpperPct=rounded(max(eqmax), True)))
    save(out, "order.csv", rows)
    save(out, "order_summary.csv", summaries)


def load_sections(designs):
    catalogue = indexed("inputs/mass/catalogue.csv", "ID")
    members = indexed("inputs/mass/physical_members.csv", "CaseID", "ElementID")
    sections = indexed("results/mass_analysis/section_vectors.csv", "CaseID", "GroupID")
    counts = indexed("inputs/mass/geometry_registry.csv", "CaseID")
    forces = indexed("extended/work_projection/members.csv", "CaseID", "Member", "Angle", "Axis")
    table = {}
    for case in CASES:
        physical = [k for k in members if k[0] == case]
        if len(physical) != int(counts[case,]["PhysicalMembers"]):
            raise ValueError(f"Missing physical members for {case}")
        ids = designs[case]["CommonIDs"].split()
        for k in physical:
            m = members[k]
            s = sections[case, m["GroupID"]]
            if s["CommonID"] != ids[int(m["GroupID"])-1] or s["Class"] != m["MemberClass"]:
                raise ValueError(f"Section assignment mismatch at {k}")
            c = catalogue[s["CommonID"],]
            length = math.dist([float(m[q+"i"]) for q in "XYZ"], [float(m[q+"j"]) for q in "XYZ"])
            d, t = float(c["D_mm"]), float(c["T_mm"])
            for a, b in ((length, float(m["Length_mm"])),
                         (math.pi*t*(d-t), float(c["Area_mm2"])),
                         (math.pi/64*(d**4-(d-2*t)**4), float(c["I_mm4"]))):
                if not math.isclose(a, b, rel_tol=1e-10):
                    raise ValueError(f"Geometry mismatch at {k}")
            # The outgoing axis-2 and axis-3 steps share the same LL forces.
            f, g = (forces[(*k, "30", axis)] for axis in ("2", "3"))
            if f["Class"] != m["MemberClass"] or f["MeanP0_kN"] != g["MeanP0_kN"]:
                raise ValueError(f"LL reference mismatch at {k}")
            table[k] = m, c, float(f["MeanP0_kN"])
    return table


def strength(out, table, factors):
    rows = []
    for case in CASES:
        candidates = []
        for (name, idx), (m, c, p) in table.items():
            if name == case and p != 0:
                stress = abs(p)*1000/float(c["Area_mm2"])
                candidates.append((float(c["Fy_MPa"])/stress, int(idx), stress))
        factor, idx, stress = min(candidates)
        m, c, p = table[case, str(idx)]
        lo, hi = factors[case, 30, 8, L, L, L, L]
        rows.append(dict(CaseID=case, Member=idx, Class=m["MemberClass"], CommonID=c["ID"],
                         MeanP_kN=p, Area_mm2=c["Area_mm2"], Fy_MPa=c["Fy_MPa"],
                         AbsStress_MPa=stress, AxialYieldScale=factor,
                         ElasticFactor=float((lo+hi)/2)))
    save(out, "yield_scale.csv", rows)


def isolated(stiffness, length, ei, force):
    """First symmetric elastic root with identical springs at the two ends."""
    a, b = math.pi, 2*math.pi
    beta = stiffness*length/ei
    for _ in range(64):
        z = (a+b)/2
        if z*math.cos(z/2)+beta*math.sin(z/2) > 0:
            a = z
        else:
            b = z
    if abs(z*math.cos(z/2)+beta*math.sin(z/2)) > 1e-12:
        raise ArithmeticError("The symmetric root did not converge")
    return z*z*ei/(length*length*force)


def brace(out, table):
    m, c, force = table[CHEVRON, "73"]
    if not (m["MemberClass"] == "2" and force > 0):
        raise ValueError("Expected brace 73 in compression")
    length = float(m["Length_mm"])/1000
    ei = YOUNG*float(c["I_mm4"])*1e-9  # kN m^2
    endpoint = isolated(L, length, ei, force)
    save(out, "brace_input.csv", [dict(CaseID=CHEVRON, Member=73, CommonID=c["ID"],
         D_mm=c["D_mm"], T_mm=c["T_mm"], I_mm4=c["I_mm4"], Length_m=length,
         E_MPa=YOUNG, MeanP_kN=force, EI_kNm2=ei)])
    rows = []
    path = indexed("extended/modal_study/path.csv", "CaseID", "Force", "t")
    tower = {float(t): r for (case, field, t), r in path.items()
             if case == CHEVRON and field == "LL"}
    if set(tower) != {j/20 for j in range(21)}:
        raise ValueError("Expected 21 stiffness samples from LH to HL")
    for j in range(21):
        t = j/20
        k2, k3 = L+(H-L)*t, H-(H-L)*t
        bar = isolated(min(k2, k3), length, ei, force)
        factor = float(tower[t]["Factor"])
        chord = (1-t)*float(tower[0]["Factor"]) + t*float(tower[1]["Factor"])
        bound = 100*(factor/chord-1)
        if abs(bound-float(tower[t]["BoundPct"])) > 1e-8:
            raise ValueError(f"Tower bound mismatch at t={t}")
        rows.append(dict(t=t, k2_MNm_rad=k2/1000, k3_MNm_rad=k3/1000, BarFactor=bar,
                         TowerFactor=factor, BarBoundPct=100*(bar/endpoint-1),
                         TowerBoundPct=bound))
    save(out, "brace_path.csv", rows)
    energy = []
    data = list(records("extended/modal_study/member_energy.csv"))
    for state, j in (("LH", 0), ("M", 10), ("HL", 20)):
        members = [r for r in data if r["CaseID"] == CHEVRON and r["Force"] == "LL"
                   and r["Setting"] == state]
        if abs(sum(float(r["BendingPct"]) for r in members)-100) > 1e-8:
            raise ValueError(f"Energy balance mismatch at {state}")
        member, = [r for r in members if r["Member"] == "73"]
        legs = sum(float(r["BendingPct"]) for r in members if r["Class"] == "Leg")
        q = rows[j]
        energy.append(dict(Setting=state, t=q["t"], Brace73Pct=member["BendingPct"],
                           LegsPct=legs, Axis2Pct=sum(float(r["M2Pct"]) for r in members),
                           BarVsTowerPct=100*(q["BarFactor"]/q["TowerFactor"]-1)))
    save(out, "brace_energy.csv", energy)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New output directory")
    out = parser.parse_args().output
    out.mkdir(parents=True, exist_ok=True)
    if any((out / name).exists() for name in ("brace_input.csv", "brace_path.csv", "brace_energy.csv",
                                              "yield_scale.csv", "order.csv", "order_summary.csv")):
        parser.error("Use a fresh directory to preserve existing tables.")
    designs = {k[0]: v for k, v in indexed("results/mass_analysis/qualified_designs.csv",
                                           "CaseID").items()}
    factors = read_factors(designs)
    table = load_sections(designs)
    brace(out, table)
    strength(out, table, factors)
    orders(out, designs, factors)


if __name__ == "__main__":
    main()
