from pathlib import Path
from collections import Counter
import argparse, csv, math, hashlib

def require(condition, text):
    if not condition: raise ValueError(text)

def split(s):
    return [x.strip() for x in s.split(",")]

def equation(terms):
    terms=[f"{label}, {axis}, {coef:.16g}" for label,axis,coef in terms if abs(coef)>1e-13]
    return ["*EQUATION",str(len(terms))]+[", ".join(terms[k:k+4]) for k in range(0,len(terms),4)]

def norm(v):
    return math.sqrt(sum(x*x for x in v))

def cross(a,b):
    return [a[(j+1)%3]*b[(j+2)%3]-a[(j+2)%3]*b[(j+1)%3] for j in range(3)]

def deck(root,layout,k2,k3):
    tag=f"core_C005_{layout}_k2_2500_k3_Inf_a30_n8"
    folder=root/"checks/independent/tower_jobs"/tag
    inp=(folder/f"{tag}.inp").read_text().splitlines()
    def where(text):
        return next(i for i,x in enumerate(inp) if x.startswith(text))
    beam_start=where("*ELEMENT, TYPE=B33")
    spring_start=where("*ELEMENT, TYPE=SPRING1")
    equations=where("*EQUATION")
    nodes={int(row[0]):list(map(float,row[1:])) for row in map(split,inp[4:beam_start])}
    conn={int(row[0]):[int(x) for x in row[1:]] for row in map(split,inp[beam_start+1:where("*NORMAL")])}
    normals={int(row[0]):list(map(float,row[2:])) for row in map(split,inp[where("*NORMAL")+1:where("*ELSET")])}
    axes={int(x.split("ELSET=E")[1].split(",")[0]):list(map(float,split(inp[i+2])))
          for i,x in enumerate(inp) if x.startswith("*BEAM GENERAL SECTION")}
    with (folder/"connection_endpoints.csv").open(encoding="utf-8-sig") as f:
        endpoints=list(csv.DictReader(f))


    pivots=Counter()
    joint={}
    for j in range(equations,where("*NSET")):
        if inp[j]!="*EQUATION": continue
        values=split(inp[j+2])
        pivot=int(values[0])
        pivots[pivot]+=1
        if values[1]=="1":
            joint[pivot]=int(values[3])
    require(len(joint)==len(endpoints),"Check duplicate-node count")
    require(len(pivots)==2*len(endpoints),"Unexpected degrees of freedom")
    extra_nodes=[]
    springs=[]
    eqs=[]
    for num,r in enumerate(endpoints,1):
        e=int(r["NumericalElement"])
        endpoint=int(r["LocalM2DOF"])
        require(endpoint in (5,11),"Invalid end")
        beam=conn[e][int(endpoint==11)]
        parent=joint[beam]
        require(nodes[beam]==nodes[parent],"Non-coincident connection")
        n2=beam+1
        n3=max(nodes)+num
        require(nodes[n2]==nodes[beam] and pivots[n2]==1,"Unexpected spring node")
        extra_nodes.append(f"{n3}, "+", ".join(f"{x:.16g}" for x in nodes[parent]))
        for i in range(1,4):
            eqs.extend(equation([(beam,i,1),(parent,i,-1)]))
        y,z=axes[e],normals[e]
        x=cross(y,z)
        dx=[q-p for p,q in zip(nodes[conn[e][0]],nodes[conn[e][1]])]
        require(norm([u-v/norm(dx) for u,v in zip(x,dx)])<1e-9,"Check local axes")
        require(abs(norm(y)-1)<1e-9 and abs(norm(z)-1)<1e-9,"Check orientations")


        require(pivots[beam] in (4,5),"Unknown boundary state")
        tie=pivots[beam]==5
        j=max(range(3),key=lambda i:abs(x[i]))
        if tie:
            v=[u/x[j] for u in x]
            eqs+=equation([(beam,j+4,1)]
                        +[(beam,i+4,v[i]) for i in range(3) if i!=j]
                        +[(parent,i+4,-v[i]) for i in range(3)])
        for i,(axis,stiffness,aux) in enumerate([(y,k2,n2),(z,k3,n3)],1):
            v=[axis[t]-axis[j]*x[t]/x[j] if tie else axis[t] for t in range(3)]
            eqs+=equation([(aux,6,1)]
                         +[(beam,t+4,-v[t]) for t in range(3)]
                         +[(parent,t+4,v[t]) for t in range(3)])
            index=2*(num-1)+i
            springs += [f"*ELEMENT, TYPE=SPRING1, ELSET=SPR{index}",
                        f"{len(conn)+index}, {aux}",f"*SPRING, ELSET=SPR{index}","6",str(stiffness*1000000)]

    top=inp[where("*NSET"):where("*BOUNDARY")+5]
    require(top[-4:]==[f"{i}, 1, 6" for i in (1,2,3,4)],"Check base constraints")
    eig=["*BUCKLE, EIGENSOLVER=SUBSPACE","10, , 30, 100"]
    return inp[:beam_start]+extra_nodes+inp[beam_start:spring_start]+springs+eqs+top+[inp[where("*STEP")]]+eig+inp[where("*DLOAD"):where("*OUTPUT")]+["*OUTPUT, FIELD","*NODE OUTPUT","U, UR","*END STEP"]

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--root",type=Path,required=True)
    ap.add_argument("--work",type=Path,required=True)
    args=ap.parse_args()
    folder=args.work.resolve()
    require(not folder.is_relative_to(args.root.resolve()),"Select a work directory outside Data and Code")
    folder.mkdir(parents=True,exist_ok=True)
    cases=[]
    for layout in ["T1","T4"]:
        for label,k2,k3 in [("LL",2500,2500),("HL",25000,2500),("LH",2500,25000),("HH",25000,25000),("A",10000,250),("B",100000,250)]:
            if layout=="T1" and label in ("A","B"):
                continue
            solver="S"
            name=f"c5_{layout}_{label}_{solver}"
            path=folder/(name+".inp")
            lines=deck(args.root,layout,k2,k3)
            path.write_bytes(("\n".join(lines)+"\n").encode("ascii"))
            cases.append((name,layout,label,k2,k3,solver,hashlib.sha256(path.read_bytes()).hexdigest()))
    with (folder/"input_manifest.csv").open("w",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(["Job","Layout","Setting","K2_kNm","K3_kNm","Solver","SHA256"])
        writer.writerows(cases)
    print(len(cases),"decks generated")

if __name__=="__main__": main()

