import argparse
import csv
from pathlib import Path
from math import isclose, exp
from statistics import median


def require(ok, message):
    if not ok:
        raise ValueError(message)


def close(actual, expected):
    require(isclose(float(actual), float(expected), rel_tol=1e-10, abs_tol=1e-10),
            f"Disagreement between {actual} and {expected}")


def main():
    p=argparse.ArgumentParser(description='Regression checks for the retained parameter grid and data package.')
    p.add_argument("--results",type=Path,default=Path(__file__).resolve().parent/"results")
    root=p.parse_args().results
    def rows(name):
        with (root/(name+".csv")).open(encoding="utf-8-sig",newline="") as file:
            return list(csv.DictReader(file))
    for name,count in [("design_contrasts",672),("c005_rectangles",1200),("c005_sampled_angles",56)]:
        data=rows(name)
        require(len(data)==count,name)
        for r in data:
            a,b,c,d=(float(r[k]) for k in ("LL","HL","LH","HH"))
            close(r["ProductErrorPct"],100*(exp(-float(r["LogInteraction"]))-1))
            close(r["AdditiveErrorPct"],100*((b-a+c)-d)/d)
            close(r["CombinedChangePct"],100*(d-a)/a)
            close(r["ProductChangePct"],100*((b/a)*(c/a)-1))
            for key in ("ProductError","AdditiveError","Combined","Product"):
                column=key+("Change" if key in ("Combined","Product") else "")+"Pct"
                require(float(r[key+"LowerPct"])<=float(r[column])<=float(r[key+"UpperPct"]),key)
            if r["GammaPct"]:
                close(r["GammaPct"],100*((a-b)+(d-c))/(b+c))
                require(float(r["GammaLowerPct"])<=float(r["GammaPct"])<=float(r["GammaUpperPct"]),"Gamma")
    mainset=[r for r in rows("design_contrasts") if r["Field"]=="Equilibrium"
             and r["Angle"]!="min2" and r["Segments"]=="8"]
    require(len(mainset)==96,"Primary sample")
    values=[float(r["ProductErrorPct"]) for r in mainset]
    close(median(values),-34.55003956415)
    require(max(values)<0,"Error direction")
    require(sum(int(r["OppositeSigns"]) for r in mainset)==26,"Opposite signs")
    thresholds=[r for r in rows("thresholds") if r["Comparison"]=="main_n8_all"]
    for key,expected in [("SingleAxis",[77,60,43,27,14,6]),("Product",[26,13,7,0,0,0])]:
        counts=[int(r["ConfirmedLossAboveCut"]) for r in thresholds if r["Quantity"]==key]
        require(counts==expected,key)
    fixed=[r for r in rows("c005_rectangles") if r["Field"]=="P0"]
    require(sum(float(r["GammaLowerPct"])>0 and float(r["ProductErrorLowerPct"])>0
                for r in fixed)==4,"Negative interaction with positive bound")
    direction=[r for r in rows("c005_sampled_angles") if r["Layout"]=="Lambda"
               and r["Field"]=="Equilibrium" and r["Angle"]=="min12"]
    close(direction[0]["HH"],6.82582497596741)
    require(direction[0]["AnglesHH"]=="0|90|180|270","C005 controlling directions")
    require(int(rows("checks")[0]["BracesChecked"])==2952,"Brace count")
    print("Archive regression checks passed.")


if __name__=="__main__":
    main()

