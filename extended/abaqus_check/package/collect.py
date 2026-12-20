from pathlib import Path
import argparse,csv,math,re,hashlib

def require(check,message):
    if not check: raise ValueError(message)

def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def save(path,items):
    with path.open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(items[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(items)

def extract(work,manifest,output):
    eigen=[]
    audit=[]
    for r in manifest:
        job=r["Job"]
        base=work/job
        require(hashlib.sha256(base.with_suffix(".inp").read_bytes()).hexdigest()==r["SHA256"],job+" input changed")
        dat=base.with_suffix(".dat").read_text(errors="ignore")
        msg=base.with_suffix(".msg").read_text(errors="ignore")
        for text in (dat,msg):
            require("THE ANALYSIS HAS BEEN COMPLETED" in text and "***ERROR" not in text,job+" incomplete")
        warnings=[s.split("***WARNING:")[-1].strip() for s in dat.splitlines() if "***WARNING:" in s]
        require(all("BUCKLE OPTION IS NOT SUPPORTED FOR ELEMENT LOOP PARALLELIZATION" in t for t in warnings),
                job+" requires review of input warnings")
        require(re.search(r"\b0 +WARNING MESSAGES DURING ANALYSIS",msg) and re.search(r"\b0 +ERROR MESSAGES",msg),
                job+" requires review of analysis messages")
        it=re.split(r"\bITERATION +(\d+)\s*\n",msg)
        n=int(it[-2])
        block=it[-1]
        count=int(re.search(r"EIGENVALUES CONVERGED UPTO THIS ITERATION\s*=\s*(\d+)",block)[1])
        require(count==10,job+" failed convergence")
        precise=re.findall(r"^\s*(\d+)\s+([+-]?[\d.]+[eE][+-]\d+)\s*$",block,re.M)[:10]
        coarse=re.findall(r"^\s*(\d+)\s+([+-]?[\d.]+(?:[eE][+-]\d+)?)\s*$",dat.split("MODE NO")[-1],re.M)[:10]
        require(len(precise)==len(coarse)==10,job+" unexpected number of eigenvalues")
        for (mode,x),(i,y) in zip(precise,coarse):
            require(mode==i and math.isclose(float(x),float(y),rel_tol=6e-5),job+" DAT/MSG mismatch")
            eigen.append(dict(Job=job,ModeIndex=mode,FinalIterationValue=x,DataFileValue=y))
        audit.append(dict(Job=job,Iteration=n,RootsConverged=count,AnalysisWarnings=0,
                          Errors=0,InputWarnings=len(warnings),WarningText=" | ".join(warnings)))
    save(output/"roots.csv",eigen)
    save(output/"completion.csv",audit)

def compare(root,output):
    eigen=rows(output/"roots.csv")
    manifest=rows(output/"input_manifest.csv")
    reference={}
    for path in ("common_restraint/common_factors.csv","paired_restraint/crossed_factors.csv"):
        for r in rows(root/"results/mechanics"/path):
            if r["Angle_deg"]!="30" or r["Segments"]!="8" or not r["CaseID"].startswith("C005_"):continue
            if r["K2_kNm"]!=r["ForceK2_kNm"] or r["K3_kNm"]!=r["ForceK3_kNm"]:continue
            key=(r["CaseID"],r["K2_kNm"],r["K3_kNm"])
            interval=float(r["AlphaLower"]),float(r["AlphaUpper"])
            if key in reference:
                other=reference[key]
                require(max(interval[0],other[0])<=min(interval[1],other[1]),"Reference mismatch")
            else:
                reference[key]=interval
    factors=[]
    allvalues={}
    for r in manifest:
        job=r["Job"]
        case="C005_"+r["Layout"]
        candidates=[(float(i["FinalIterationValue"]),int(i["ModeIndex"])) for i in eigen if i["Job"]==job]
        require(len(candidates)==10 and {i for _,i in candidates}==set(range(1,11)),job+" inconsistent root table")
        value,idx=min((x,i) for x,i in candidates if x>0)
        lo,hi=reference[(case,r["K2_kNm"],r["K3_kNm"])]
        ref=(lo+hi)/2
        factors.append(dict(Job=job,CaseID=case,AngleDeg=30,Segments=8,Setting=r["Setting"],
                          K2_kNm=r["K2_kNm"],K3_kNm=r["K3_kNm"],IndexOfSmallestPositive=idx,
                          PositiveRootsReturned=sum(x>0 for x,_ in candidates),Abaqus=value,
                          ReferenceLower=lo,ReferenceUpper=hi,ReferenceMidpoint=ref,
                          SignedRelativeDifferencePct=100*(value/ref-1)))
        allvalues[case,r["Setting"]]=ref,value
    save(output/"factors.csv",factors)
    effects=[]
    for case in ("C005_T1","C005_T4"):
        for tag,fn in [("LL_to_HL_pct",lambda a,b,c,d:100*(b/a-1)),
                       ("LL_to_LH_pct",lambda a,b,c,d:100*(c/a-1)),
                       ("LL_to_HH_pct",lambda a,b,c,d:100*(d/a-1)),
                       ("product_error_pct",lambda a,b,c,d:100*(b*c/(a*d)-1)),
                       ("C23",lambda a,b,c,d:math.log(a*d/(b*c)))]:
            ref,val=[fn(*(allvalues[case,t][i] for t in ("LL","HL","LH","HH"))) for i in (0,1)]
            effects.append(dict(CaseID=case,Contrast=tag,Reference=ref,Abaqus=val,Difference=val-ref))
    ref,val=[100*(allvalues["C005_T4","B"][i]/allvalues["C005_T4","A"][i]-1) for i in (0,1)]
    effects.append(dict(CaseID="C005_T4",Contrast="A_to_B_pct",Reference=ref,Abaqus=val,Difference=val-ref))
    save(output/"contrasts.csv",effects)
    print("Maximum absolute relative difference (%)",max(abs(r["SignedRelativeDifferencePct"]) for r in factors))
    print("A to B (%)",ref,val)
    print("Contrasts with unchanged sign",sum(i["Reference"]*i["Abaqus"]>0 for i in effects),"of",len(effects))

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--root",type=Path,required=True)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--tables-only",action="store_true",help="Read stored roots.csv and input_manifest.csv")
    args=parser.parse_args()
    output=args.work.resolve()
    require(not output.is_relative_to(args.root.resolve()),"Choose a work directory outside Data and Code")
    if not args.tables_only:
        extract(output,rows(output/"input_manifest.csv"),output)
    compare(args.root,output)

if __name__=="__main__": main()

