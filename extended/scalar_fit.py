from pathlib import Path
from decimal import Decimal as D, getcontext
from statistics import median
import argparse
import csv

getcontext().prec = 45
parser = argparse.ArgumentParser(description="Evaluate scalar corrections to the product estimate.")
parser.add_argument("--input", type=Path, default=Path(__file__).resolve().parent/"mechanics"/"results"/"design_contrasts.csv")
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()
with args.input.open(encoding="utf-8-sig", newline="") as fh:
    rows = list(csv.DictReader(fh))

def summaries():
    for n in ["4", "8"]:
        x = [r for r in rows if r["Angle"] in ("30","60") and r["Segments"] == n and r["Field"] == "Equilibrium"]
        assert len({(r["CaseID"],r["Angle"]) for r in x}) == len(x) == 96
        for r in x:
            lo, a, b, hi = [D(r[s]) for s in ("LL","HL","LH","HH")]
            r["p"] = a*b/(lo*hi)
            r["lower"] = 1+D(r["ProductErrorLowerPct"])/100
            r["upper"] = 1+D(r["ProductErrorUpperPct"])/100
            assert 0 < r["lower"] <= r["p"] <= r["upper"] < 1
            assert abs((r["p"]-1)*100-D(r["ProductErrorPct"])) < D("1e-11")
        for s in ("Pooled","D","V","X3","Lambda","X3_30","X3_60","Lambda_30","Lambda_60"):
            group = [r for r in x if s in ("Pooled",r["CaseID"][0],r["Layout"],r["Layout"]+"_"+r["Angle"])]
            assert len(group) in [24,48,96]
            low = min(group,key=lambda r:r["p"])
            high = max(group,key=lambda r:r["p"])
            l,h = low["p"],high["p"]
            c = 2/(h+l)
            e = 100*(h-l)/(h+l)
            assert abs(e-max(100*abs(c*r["p"]-1) for r in group)) < D("1e-35")
            ll,lh = (min(r[s1] for r in group) for s1 in ("lower","upper"))
            hl,hh = (max(r[s1] for r in group) for s1 in ("lower","upper"))
            emin,emax = 100*(hl-lh)/(hl+lh),100*(hh-ll)/(hh+ll)
            assert emin <= e <= emax
            if s == "D":
                c_d = c
            fit = c_d if s == "V" else c
            errors = [100*(fit*r["p"]-1) for r in group]
            yield dict(Segments=n,Group=s,Pairs=len(group),MinRatio=l,MaxRatio=h,
                MinCase=low["CaseID"],MinAngle=low["Angle"],MaxCase=high["CaseID"],MaxAngle=high["Angle"],
                OptScale=c,OptWorstPct=e,OptLowerPct=emin,OptUpperPct=emax,
                UnscaledMedianPct=median(100*(r["p"]-1) for r in group),
                UnscaledSignReversals=sum(int(r["OppositeSigns"]) for r in group),
                AppliedScale=fit,AppliedMedianAbsPct=median(abs(v) for v in errors),
                AppliedMinSignedPct=min(errors),AppliedMaxSignedPct=max(errors),
                AppliedWorstPct=max(abs(v) for v in errors),AppliedOver10Pct=sum(abs(v)>10 for v in errors))
res = list(summaries())
args.output.parent.mkdir(parents=True, exist_ok=True)
with args.output.open("w",newline="",encoding="utf-8") as fh:
    w=csv.DictWriter(fh,fieldnames=list(res[0]))
    w.writeheader()
    for r in res:
        w.writerow({k:format(v,".11f") if isinstance(v,D) else v for k,v in r.items()})
