import argparse
import csv
import json
import math
from collections import defaultdict
from decimal import Decimal as D, getcontext
from itertools import combinations, product
from pathlib import Path
from statistics import median

getcontext().prec = 48
CORNERS = ("LL","HL","LH","HH")
CASES = ("C005_T1","C005_T4")
MAIN = (2500,25000,2500,25000)
TICKS = (250,1000,2500,10000,100000)
EDGES = ((0,1),(0,2),(1,3),(2,3))
CUTS = [D(str(t)) for t in (0,0.05,0.1,0.2,0.5,1)]
ANGLES = (30,60)
SWEEP = tuple(range(0,360,30))


def validate(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def write(out, name, records):
    def show(v):
        return format(v, ".16g") if isinstance(v,D) else v
    with (out/name).open("w", encoding="utf-8",newline="") as f:
        wr=csv.DictWriter(f, fieldnames=list(records[0]),lineterminator="\n")
        wr.writeheader()
        for rec in records:
            wr.writerow({k:show(v) for k,v in rec.items()})


def interval(rec, low="AlphaLower", high="AlphaUpper"):
    a,b = D(rec[low]),D(rec[high])
    validate(0<a<=b, "Invalid factor bracket")
    return a,b


def mid(pair):
    return sum(pair)/2


def overlap(x,y):
    return max(x[0],y[0]) <= min(x[1],y[1])


def identify(case):
    if case.endswith("_T1"):
        return "X3"
    validate(case.endswith("_T4"), "Unexpected layout")
    return "Lambda"


def insert(d,key,value):
    validate(key not in d,f"Duplicate {key}")
    d[key]=value


def minimum(rows):

    return [(min(v[0] for v in col),min(v[1] for v in col)) for col in zip(*rows)]


def coordinates(rect):
    x,y,p,q=rect
    return ((x,p),(y,p),(x,q),(y,q))


def sign(lo,hi):
    validate(lo<=hi, "Incorrect endpoint order")
    return int(lo>0)-int(hi<0)


def pct(ratio):
    return 100*(ratio-1)


def evaluate(case,angle,n,field,rect,cells):
    a,b,c,d=map(mid,cells)
    (al,au),(bl,bu),(cl,cu),(dl,du)=cells
    pe=pct(b*c/(a*d))
    pl,pu=pct(bl*cl/(au*du)),pct(bu*cu/(al*dl))
    sl,su=pct(bl*cl/au**2),pct(bu*cu/al**2)
    jl,ju=pct(dl/au),pct(du/al)
    pred=sign(sl,su)
    combined=sign(jl,ju)

    add=[pct(v/u) for v in (bl+cl-au,bu+cu-al) for u in (dl,du)]
    gamma=(pct((al+dl)/(bu+cu)),pct((au+du)/(bl+cl)))
    fixed=field in ("FixedLL","FixedHH","P0") and isinstance(angle,int) and "Inf" not in rect
    if fixed:
        for i,j in EDGES:
            validate(cells[j][1]>=cells[i][0], "Monotonicity violation at fixed forces")
        if pu<0:
            validate(gamma[1]>0, "Inconsistent fixed-field signs")

    result=dict(CaseID=case,Layout=identify(case),Angle=angle,Segments=n,Field=field,
                K2Low_kNm=rect[0],K2High_kNm=rect[1],K3Low_kNm=rect[2],K3High_kNm=rect[3])
    result.update(zip(CORNERS,(a,b,c,d)))
    result.update(CombinedChangePct=pct(d/a),CombinedLowerPct=jl,CombinedUpperPct=ju,
                  ProductChangePct=pct(b*c/a**2),ProductLowerPct=sl,ProductUpperPct=su,
                  AdditiveChangePct=pct((b+c-a)/a),
                  ProductErrorPct=pe,ProductErrorLowerPct=pl,ProductErrorUpperPct=pu,
                  AdditiveErrorPct=pct((b+c-a)/d),AdditiveErrorLowerPct=min(add),
                  AdditiveErrorUpperPct=max(add),ProductErrorSign=sign(pl,pu),
                  CombinedChangeSign=combined,ProductChangeSign=pred,OppositeSigns=int(pred*combined<0),
                  LogInteraction=math.log(float(a*d/(b*c))),
                  GammaPct=pct((a+d)/(b+c)) if fixed else "",
                  GammaLowerPct=gamma[0] if fixed else "",GammaUpperPct=gamma[1] if fixed else "")
    for i,j in EDGES:
        first,last=cells[i],cells[j]
        k=f"{CORNERS[i]}to{CORNERS[j]}"
        result[k+"Pct"]=pct(mid(last)/mid(first))
        result[k+"LowerPct"]=pct(last[0]/first[1])
        result[k+"UpperPct"]=pct(last[1]/first[0])
    return result


def describe(tag,items):
    val=dict(Comparison=tag,Rows=len(items),
             ProductBelow=sum(r["ProductErrorSign"]<0 for r in items),
             ProductAbove=sum(r["ProductErrorSign"]>0 for r in items),
             ProductSignOpen=sum(r["ProductErrorSign"]==0 for r in items),
             ProductPredictsLoss=sum(r["ProductChangeSign"]<0 for r in items),
             OppositeSigns=sum(r["OppositeSigns"] for r in items),
             CombinedGains=sum(r["CombinedChangeSign"]>0 for r in items),
             GammaPositive=sum(r["GammaLowerPct"]!="" and r["GammaLowerPct"]>0 for r in items),
             GammaPositiveNegativeInteraction=sum(r["GammaLowerPct"]!="" and r["GammaLowerPct"]>0 and r["ProductErrorSign"]>0 for r in items))
    for k in ("ProductErrorPct","AdditiveErrorPct","CombinedChangePct","ProductChangePct",
              "LogInteraction","GammaLowerPct"):
        seq=[r[k] for r in items if r[k]!=""]
        for fun in (min,median,max):
            val[k+"_"+fun.__name__]=fun(seq) if seq else ""
    val["MedianProdErrorLowerPct"]=median(r["ProductErrorLowerPct"] for r in items)
    val["MedianProdErrorUpperPct"]=median(r["ProductErrorUpperPct"] for r in items)
    return val


def thresholds(tag,items):
    for kind,keys in [("SingleAxis",[f"{CORNERS[i]}to{CORNERS[j]}" for i,j in EDGES]),
                      ("Product",["Product"])]:
        data=[(r[k+"LowerPct"],r[k+"UpperPct"]) for r in items for k in keys]
        for t in CUTS:
            low=sum(hi < -t for lo,hi in data)
            high=sum(lo < -t for lo,hi in data)
            yield dict(Comparison=tag,Quantity=kind,Steps=len(data),
                       CutPct=t,ConfirmedLossAboveCut=low,Ambiguous=high-low)


def process_common(root,out,summary,cuts,checks):
    folder=root/"results/mechanics/common_restraint"
    rows=read(folder/"common_factors.csv")
    index=defaultdict(dict)
    for r in rows:
        group=(r["CaseID"],int(r["Angle_deg"]),int(r["Segments"]))
        key=tuple(int(r[k+"_kNm"]) for k in ("K2","K3","ForceK2","ForceK3"))
        insert(index[group],key,interval(r))
    validate(len(index)==200 and all(len(v)==14 for v in index.values()), "Expected 200 groups of 14")
    corners=coordinates(MAIN)
    records,eq={},{}
    for (case,angle,n),v in sorted(index.items()):
        for tag,force in [("Equilibrium",None),("FixedLL",corners[0]),("FixedHH",corners[3])]:
            cells=[v[k+(force or k)] for k in corners]
            if force is None:
                eq[case,angle,n]=cells
            records[case,angle,n,tag]=evaluate(case,angle,n,tag,MAIN,cells)

    old=read(folder/"separate_steps.csv")
    validate(len(old)==len(records)==600,"Incomplete separate-step table")
    diffs=[]
    for r in old:
        k=r["CaseID"],int(r["Angle_deg"]),int(r["Segments"]),r["ForceField"]
        a=records[k]
        for previous,new in [("CombinedChange_pct","CombinedChangePct"),("SeparateChange_pct","ProductChangePct")]:
            diffs.append(abs(D(r[previous])-a[new]))
        validate(int(r["OppositeSigns"])==a["OppositeSigns"], f"Sign discrepancy {k}")
    checks["MaxChangeDifferencePP"]=max(diffs)
    validate(max(diffs)<D("1e-9"), "Disagreement with previous changes")
    old=read(folder/"mode_bounds.csv")
    diffs=[]
    for r in old:
        k=r["CaseID"],int(r["Angle_deg"]),int(r["Segments"]),r["ForceField"]
        diffs.append(abs(D(r["GammaLower_pct"])-records[k]["GammaLowerPct"]))
    checks["MaxGammaLowerDifferencePP"]=max(diffs)
    validate(len(old)==400 and max(diffs)<D("1e-9"), "Disagreement with mode bounds")
    cases=sorted({k[0] for k in index}-set(CASES))
    validate(len(cases)==48,"48 selected designs required")
    active=[r for r in records.values() if r["CaseID"] in cases]
    reduced=[]
    for n in (4,8):
        for case in cases:
            values=[eq[case,a,n] for a in ANGLES]
            reduced.append(evaluate(case,"min2",n,"Equilibrium",MAIN,minimum(values)))
        sample=[r for r in active if r["Segments"]==n and r["Field"]=="Equilibrium"]
        small=[r for r in reduced if r["Segments"]==n]
        tags=[("all",sample),("min2",small)]
        for field in ["FixedLL","FixedHH"]:
            tags.append((field,[r for r in active if r["Segments"]==n and r["Field"]==field]))
        for layout in ("X3","Lambda"):
            t=[r for r in sample if r["Layout"]==layout]
            tags.append((layout,t))
            for ang in ANGLES:
                tags.append((layout+str(ang),[r for r in t if r["Angle"]==ang]))
        for group in ("D","V"):
            tags.append((group,[r for r in sample if r["CaseID"].startswith(group)]))
        for block in sorted({c.split("_")[0] for c in cases}):
            tags.append(("omit_"+block,[r for r in sample if not r["CaseID"].startswith(block)]))
        for tag,grp in tags:
            label=f"main_n{n}_{tag}"
            summary.append(describe(label,grp))
            if not tag.startswith("omit_"):
                cuts.extend(thresholds(label,grp))
    write(out,"design_contrasts.csv",active+reduced)
    checks["CommonBracketsRead"]=len(rows)
    checks["CommonDesignsWithoutControls"]=len(cases)
    diff=[]
    for case,a in product(cases,ANGLES):
        u,v=[records[case,a,n,"Equilibrium"] for n in (4,8)]
        diff.append(abs(v["ProductErrorPct"]-u["ProductErrorPct"]))
    checks["MaxProductErrorMeshChangePP"]=max(diff)
    return eq


def process_grid(root,out,summary,checks,folders):
    crossed=root/"results/mechanics/paired_restraint/crossed_factors.csv"
    grid=defaultdict(dict)
    for r in read(crossed):
        k2,k3,p2,p3=(int(r[k+"_kNm"]) for k in ("K2","K3","ForceK2","ForceK3"))
        if (k2,k3)==(p2,p3):
            label=r["CaseID"],int(r["Angle_deg"]),int(r["Segments"]),"Equilibrium"
            insert(grid[label],(k2,k3),interval(r))
    count=0
    for r in read(root/folders["BiaxialDirectory"]/"states.csv"):
        if r["Group"]!="primary":
            continue
        label=r["CaseID"],int(r["AngleDeg"]),int(r["Segments"])
        k=int(r["K2_kNm"]),int(r["K3_kNm"])
        v=interval(r,"ExactLowerFactor","ExactUpperFactor")
        if r["ForceField"]=="P0":
            insert(grid[label+("P0",)],k,v)
        else:
            validate(overlap(v,grid[label+("Equilibrium",)][k]),"Incompatible C005 grids")
            count+=1
    validate(count==100,"Incomplete common states in C005 grids")
    checks["C005OverlappingEquilibriumStates"]=count
    pairs=list(combinations(TICKS,2))
    adjacent=list(zip(TICKS,TICKS[1:]))
    records=[]
    for (case,angle,n,tag),v in sorted(grid.items()):
        for pair2,pair3 in product(pairs,pairs):
            rect=pair2+pair3
            row=evaluate(case,angle,n,tag,rect,[v[k] for k in coordinates(rect)])
            row["Adjacent"]=int(pair2 in adjacent and pair3 in adjacent)
            records.append(row)
    validate(len(records)==1200,"C005 400 rectangles per mesh and force selection required")
    for tag,n in [("Equilibrium",4),("Equilibrium",8),("P0",4)]:
        a=[r for r in records if r["Field"]==tag and r["Segments"]==n]
        summary.append(describe(f"C005_n{n}_{tag}_all",a))
        summary.append(describe(f"C005_n{n}_{tag}_adjacent",[r for r in a if r["Adjacent"]]))
    write(out,"c005_rectangles.csv",records)


def process_direction(root,out,summary,checks,folders,eq):
    states=read(root/folders["PhysicalSpringsDirectory"]/"states.csv")
    grid=defaultdict(dict)
    rect=(2500,"Inf",2500,25000)
    overlaps=0
    for r in states:
        if r["Purpose"]!="formal" or r["FieldTag"] not in ("own","P0"):
            continue
        k=tuple(int(r[i]) if r[i]!="Inf" else "Inf" for i in ("K2_kNm","K3_kNm"))
        if k not in coordinates(rect):
            continue
        tag="Equilibrium" if r["FieldTag"]=="own" else "P0"
        case,angle=r["CaseID"],int(r["AngleDeg"])
        validate(r["Segments"]=="4","Expected n=4 C005 direction series")
        v=interval(r,"CriticalLower","CriticalUpper")
        insert(grid[case,tag],(angle,k),v)
        if angle in ANGLES and tag=="Equilibrium" and k[0]==2500:
            ref=eq[case,angle,4][coordinates(MAIN).index(k)]
            validate(overlap(v,ref),"Incompatible C005 angular controls")
            overlaps+=1
    validate(overlaps==8,"Incomplete C005 angular controls")
    checks["AngularOverlappingEquilibriumStates"]=overlaps
    records=[]
    for (case,tag),v in sorted(grid.items()):
        direct={a:[v[a,k] for k in coordinates(rect)] for a in SWEEP}
        for a in (*SWEEP,"min2","min12"):
            selected=ANGLES if a=="min2" else SWEEP if a=="min12" else (a,)
            cells=minimum([direct[t] for t in selected])
            row=evaluate(case,a,4,tag,rect,cells)


            row["GammaPct"]=row["GammaLowerPct"]=row["GammaUpperPct"]=""
            for j,lab in enumerate(CORNERS):
                row["Angles"+lab]="|".join(str(t) for t in selected if direct[t][j][0]<=cells[j][1])
            records.append(row)
    validate(len(records)==56,"Missing directional results")
    for tag in ("Equilibrium","P0"):
        summary.append(describe(f"C005_tied_n4_{tag}_perAngle",[r for r in records if r["Field"]==tag and isinstance(r["Angle"],int)]))
    write(out,"c005_sampled_angles.csv",records)


def process_members(root,out,checks):
    dims={r["ID"]:r for r in read(root/"inputs/mass/catalogue.csv")}
    assignment={(r["CaseID"],r["GroupID"]):r["CommonID"] for r in read(root/"results/mass_analysis/section_vectors.csv")}
    members=read(root/"inputs/mass/physical_members.csv")
    groups=defaultdict(list)
    for r in members:
        if r["MemberClass"]!="2":
            continue
        case=r["CaseID"]
        layout=identify(case)
        row=dims[assignment[case,r["GroupID"]]]
        length=math.sqrt(sum((float(r[t+"j"])-float(r[t+"i"]))**2 for t in "XYZ"))
        validate(abs(length-float(r["Length_mm"]))<1e-6,"Member length mismatch")
        dia,wall=float(row["D_mm"]),float(row["T_mm"])
        I=math.pi*(dia**4-(dia-2*wall)**4)/64
        validate(abs(I/float(row["I_mm4"])-1)<1e-10,"Section mismatch")
        for k in (2500,25000):
            val=k*1e6*length/(206000*I)
            for key in ("All",layout,case):
                groups[key,k].append(val)
    records=[]
    for (key,k),values in sorted(groups.items()):
        records.append(dict(Selection=key,K_kNm=k,BraceCount=len(values),
                            KappaMin=min(values),KappaMedian=median(values),KappaMax=max(values)))
    checks["BracesChecked"]=len(groups["All",2500])
    write(out,"brace_restraint.csv",records)


def main():
    p=argparse.ArgumentParser(description='Reconstruct joint-stiffness contrasts from archived critical-factor brackets.\nPython 3.10+ standard library. No model or eigensolver is run.')
    p.add_argument("--root",type=Path,default=Path.cwd(),help="Data and Code directory")
    p.add_argument("--output",type=Path,required=True,help="Fresh directory outside the supplied archive")
    opt=p.parse_args()
    out=opt.output.resolve()
    root=opt.root.resolve()
    validate(not out.is_relative_to(root),"Choose an output directory outside the archive")
    out.mkdir(parents=True,exist_ok=True)
    folders=json.loads((root/"inputs/archive_selection.json").read_text(encoding="utf-8-sig"))
    checks={}
    summary=[]
    cuts=[]
    eq=process_common(root,out,summary,cuts,checks)
    process_grid(root,out,summary,checks,folders)
    process_direction(root,out,summary,checks,folders,eq)
    process_members(root,out,checks)
    write(out,"thresholds.csv",cuts)
    write(out,"summaries.csv",summary)
    write(out,"checks.csv",[checks])
    print("Seven tables written to",out)


if __name__=="__main__":
    main()

