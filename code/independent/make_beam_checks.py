
from pathlib import Path
import json,math,hashlib
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'checks/independent/beam_jobs';OUT.mkdir(parents=True,exist_ok=True)
E=206000.;G=79000.;D=800.;t=16.;L=10000.;P=10000.
A=math.pi*(D**2-(D-2*t)**2)/4;I=math.pi*(D**4-(D-2*t)**4)/64
records=[]
for label,k2,k3,rigid in [('anisotropic_a',2500,25000,False),('anisotropic_b',25000,2500,False),('rigid_common_rotation',2500,25000,True)]:
    job='s2_beam_'+label;folder=OUT/job;folder.mkdir(exist_ok=True)
    s=['*HEADING','Independent biaxial physical-unit relative spring check','*PREPRINT, ECHO=NO, MODEL=NO, HISTORY=NO','*NODE','1,0,0,0',f'2,{L},0,0','11,0,0,0',f'12,{L},0,0',f'13,{L/2},0,0','*ELEMENT, TYPE=B33, ELSET=B','1,11,13','2,13,12','*BEAM GENERAL SECTION,SECTION=GENERAL,ELSET=B',f'{A:.16g},{I:.16g},0.,{I:.16g},{2*I:.16g}','0.,1.,0.',f'{E},{G}']
    idx=10
    for beam,joint in ((11,1),(12,2)):
        for dof in (1,2,3,4):s+=['*EQUATION','2',f'{beam},{dof},1.,{joint},{dof},-1.']
        for dof,k in ((5,k2),(6,k3)):
            idx+=1;s+=['*ELEMENT,TYPE=SPRING2,ELSET=S'+str(idx),f'{idx},{beam},{joint}','*SPRING,ELSET=S'+str(idx),f'{dof},{dof}',f'{k*1e6:.16g}']
    s+=['*STEP,NAME=LINEAR,PERTURBATION','*STATIC','*BOUNDARY']
    if rigid:


        phi=1e-5;phi2=2e-5
        for n,x in ((1,0),(2,L)):
            for d,v in ((1,0),(2,phi*x),(3,-phi2*x),(4,0),(5,phi2),(6,phi)):
                s.append(f'{n},{d},{d},{v:.16g}')
    else:s+=['1,1,6','2,1,6','*CLOAD',f'13,2,{P}',f'13,3,{-P}']
    s+=['*OUTPUT,FIELD','*NODE OUTPUT','U,UR,RF,RM','*ELEMENT OUTPUT','SF,SM','*END STEP']
    inp=folder/(job+'.inp');inp.write_text('\n'.join(s)+'\n',encoding='ascii')
    record={'job':job,'k2_kNm_per_rad':k2,'k3_kNm_per_rad':k3,'E_MPa':E,'I_mm4':I,'L_mm':L,'P_N':P,'rigid_rotation_check':rigid,'input_sha256':hashlib.sha256(inp.read_bytes()).hexdigest()}
    if not rigid:
        def vals(k):
            kap=k*1e6*L/(E*I);r=kap/(kap+2)
            return {'mid_displacement_magnitude_mm':P*L**3/(E*I)*(1/48-r/64),'end_moment_magnitude_Nmm':P*L/8*r}
        record['expected_k2_global_z']=vals(k2);record['expected_k3_global_y']=vals(k3)
    else:record['expected_mid_U_mm']=[0,phi*L/2,-phi2*L/2];record['expected_all_rotations_rad']=[0,phi2,phi]
    (folder/'expected.json').write_text(json.dumps(record,indent=2),encoding='utf-8');records.append(record)
(OUT/'beam_generation_receipt.json').write_text(json.dumps({'created_utc':datetime.now(timezone.utc).isoformat(),'cases':records,'protocol_sha256':hashlib.sha256((ROOT/'code/independent/independent_protocol.json').read_bytes()).hexdigest()},indent=2),encoding='utf-8')
print('Generated',len(records),'independent beam decks in',OUT)
