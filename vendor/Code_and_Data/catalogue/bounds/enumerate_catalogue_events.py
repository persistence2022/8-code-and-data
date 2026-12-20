






from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from itertools import groupby
from datetime import datetime,timezone
import csv,json,math,hashlib,time,sys

HERE=Path(__file__).resolve().parent;REV=HERE.parent;ROOT=REV.parent
BASE=ROOT/'research/data/reference_results/bound_decomposition_initial'
OLD=REV/'results/bounds/python';OUT=REV/'results/bounds/events_python'
PROTOCOL=REV/'protocol/bounds_catalogue_event_protocol_initial.json'

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
 with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def contrast(a,b):return 2*(a-b)/(a+b)
def encsquare(z,digits=40):
 scale=10**digits;k=math.isqrt((z.numerator*scale*scale)//z.denominator)
 def text(i):return str(i//scale)+'.'+str(i%scale).zfill(digits)
 return F(k,scale),F(k+1,scale),text(k),text(k+1)
def atan_interval(inv,n):
 x=F(1,inv);s=F(0)
 for j in range(n):s+=(-1)**j*x**(2*j+1)/(2*j+1)
 tail=(-1)**n*x**(2*n+1)/(2*n+1)
 return min(s,s+tail),max(s,s+tail)

def main():
 start=time.perf_counter();OUT.mkdir(parents=True,exist_ok=True);started=datetime.now(timezone.utc).isoformat()
 p=json.loads(PROTOCOL.read_text(encoding='utf-8-sig'));inputs=[PROTOCOL,BASE/'member_components.csv',BASE/'group_components.csv',BASE/'case_components.csv',ROOT/'research/data/derived/baseline_certificates.csv',OLD/'case_grid.csv',OLD/'certificate_boundaries.csv']
 hashes={str(x.relative_to(ROOT)):sha(x) for x in inputs}
 (OUT/'execution_start.json').write_text(json.dumps(dict(StartedUTC=started,ProtocolSHA256=sha(PROTOCOL),SourceSHA256=sha(__file__),InputSHA256=hashes,Status='started'),indent=2),encoding='utf-8')
 M=read(BASE/'member_components.csv');G=read(BASE/'group_components.csv');C=read(BASE/'case_components.csv');T=read(ROOT/'research/data/derived/baseline_certificates.csv')
 gc={(r['CaseID'],int(r['GroupID'])):r for r in G};cc={r['CaseID']:r for r in C};mm=defaultdict(list)
 for r in M:mm[r['CaseID'],int(r['GroupID'])].append(r)
 cat=[]
 for D in range(50,3751,25):
  n=3 if D<=500 else 6
  tt=sorted(set(max(1,(F(D,50)+(F(D,35)-F(D,50))*j/(n-1)+F(1,2)).numerator//(F(D,50)+(F(D,35)-F(D,50))*j/(n-1)+F(1,2)).denominator) for j in range(n)))
  for t in tt:
   if t<F(D,2) and F(35)-F(1,10**12)<=F(D,t)<=F(50)+F(1,10**12):
    d=D-2*t;cat.append(dict(D=D,t=t,area_coeff=F(D*D-d*d,4),inertia_coeff=F(D**4-d**4,64),r2=F(D*D+d*d,16)))
 cat.sort(key=lambda r:(r['area_coeff'],r['inertia_coeff'],r['D'],r['t']))
 assert len(cat)==763
 alo,ahi=atan_interval(5,100);blo,bhi=atan_interval(239,30);pilo=16*alo-4*bhi;pihi=16*ahi-4*blo
 assert pilo<pihi and float(pihi-pilo)<1e-130
 rho=F(7850,10**9);threshold=F(1000100000001,10**12);guard=F(1,10**12);u0=F(4,5);u1=F(1)
 checks=[]
 def ck(name,ok,value=''):
  checks.append(dict(Check=name,Pass=bool(ok),Value=value))
  if not ok:raise AssertionError(name+': '+str(value))
 def mass_interval(coef):return coef*pilo,coef*pihi
 def lower_interval(coef):
  a,b=mass_interval(coef);assert a>1;return a*(1-guard),b*(1-guard)
 def verdict(coef,U,h):
  a,b=lower_interval(coef);a=(2-h)*a-(2+h)*U;b=(2-h)*b-(2+h)*U
  if h==0:
   return 'pass' if a>0 else ('fail' if b<=0 else 'arithmetic_unresolved')
  return 'pass' if a>=0 else ('fail' if b<0 else 'arithmetic_unresolved')
 case_events=[];group_events=[];states={};initial=[]
 for case in sorted(cc):
  gevents=defaultdict(list);groupdata={};selected={};coef=F(0)
  for (ci,g),rows in sorted(mm.items()):
   if ci!=case:continue
   length=sum((F(r['Length_mm']) for r in rows),F(0));qs=[F(r['EffectiveLengthFactor'])*F(r['Length_mm'])/F(r['SlendernessLimit']) for r in rows];q=max(qs)
   controllers=';'.join(r['ElementID'] for r,v in zip(rows,qs) if v==q)
   groupdata[g]=dict(length=length,q=q,controllers=controllers)
   e2=[q*q/(threshold*threshold*r['r2']) for r in cat]
   old=next(j for j,z in enumerate(e2) if z<=u0*u0);selected[g]=old;coef+=rho*length*cat[old]['area_coeff']
   candidates=sorted((z,j) for j,z in enumerate(e2[:old]) if u0*u0<z<=u1*u1)
   for z,items in groupby(candidates,key=lambda a:a[0]):
    new=min(j for _,j in items)
    if new<old:gevents[z].append((g,old,new));old=new
  initialcoef=coef;states[case]=dict(initial=coef,events=[])
  initial.append(dict(CaseID=case,u_g=.8,RawLower_kg=float(coef*pilo),GuardedLower_kg=float(coef*pilo*(1-guard)),Groups=len(groupdata)))
  near_cluster=0;previous=None
  for ie,(z,changes) in enumerate(sorted(gevents.items()),1):
   elo,ehi,etlo,ethi=encsquare(z,p['numeric_event_enclosure_decimal_places']);approx=float((elo+ehi)/2)
   if previous is None or approx-previous>1e-12:near_cluster+=1
   previous=approx;eventid=f'{case}_E{ie:04d}';before=coef
   for g,old,new in sorted(changes):
    assert selected[g]==old;selected[g]=new;gd=groupdata[g];a=cat[old];b=cat[new];beforeg=rho*gd['length']*a['area_coeff'];afterg=rho*gd['length']*b['area_coeff'];coef+=afterg-beforeg
    gr=gc[case,g]
    group_events.append(dict(CaseID=case,EventID=eventid,EventIndex=ie,EventParameter=approx,EventLowerDecimal=etlo,EventUpperDecimal=ethi,NearEqualCluster=near_cluster,GroupID=g,Panel=gr['Panel'],MemberClass=gr['MemberClass'],TotalLength_mm=float(gd['length']),Q_mm=float(gd['q']),ControllingMemberIDs=gd['controllers'],OldCatalogueRow=old+1,NewCatalogueRow=new+1,OldD_mm=a['D'],OldT_mm=a['t'],NewD_mm=b['D'],NewT_mm=b['t'],OldRadius_mm=math.sqrt(float(a['r2'])),NewRadius_mm=math.sqrt(float(b['r2'])),OldArea_mm2=float(pilo*a['area_coeff']),NewArea_mm2=float(pilo*b['area_coeff']),OldGroupMass_kg=float(pilo*beforeg),NewGroupMass_kg=float(pilo*afterg),GroupMassChange_kg=float(pilo*(afterg-beforeg)),Interpretation='Catalogue section switch in the lower relaxation.'))
   ck(eventid+'_decreases_mass',coef<before)
   row=dict(CaseID=case,EventID=eventid,EventIndex=ie,EventParameter=approx,EventLowerDecimal=etlo,EventUpperDecimal=ethi,EventSquareNumerator=str(z.numerator),EventSquareDenominator=str(z.denominator),NearEqualCluster=near_cluster,ChangedGroups=len(changes),GroupIDs=';'.join(str(g) for g,_,_ in changes),RawBefore_kg=float(pilo*before),RawAfter_kg=float(pilo*coef),GuardedBefore_kg=float(pilo*before*(1-guard)),GuardedAfter_kg=float(pilo*coef*(1-guard)),MassChange_kg=float(pilo*(coef-before)))
   case_events.append(row);states[case]['events'].append(dict(square=z,low=elo,high=ehi,before=before,after=coef,row=row))
  ck('baseline_scalar_'+case,abs(float(initialcoef*pilo*(1-guard))-float(cc[case]['GuardedCatalogue_kg']))<=1e-8+1e-11*float(cc[case]['GuardedCatalogue_kg']))

 gridcheck=[]
 for r in read(OLD/'case_grid.csv'):
  case=r['CaseID'];u=F(r['u_g']);s=states[case];coef=s['initial']
  for e in s['events']:
   if e['square']<=u*u:coef=e['after']
   else:break
  val=float(coef*pilo*(1-guard));expected=float(r['GuardedLower_kg']);diff=abs(val-expected);allowed=1e-8+1e-11*abs(expected)
  gridcheck.append(dict(CaseID=case,u_g=float(u),EventLower_kg=val,PreviousLower_kg=expected,AbsoluteDifference_kg=diff,Pass=diff<=allowed))
 ck('all_1680_grid_values_agree',len(gridcheck)==1680 and all(r['Pass'] for r in gridcheck),max(r['AbsoluteDifference_kg'] for r in gridcheck))
 oldboundary={(r['FamilyID'],r['Criterion']):r for r in read(OLD/'certificate_boundaries.csv')};boundaries=[];focus=[]
 for tr in sorted(T,key=lambda r:r['FamilyID']):
  family=tr['FamilyID'];case=family+'_T4';s=states[case];U=F(cc[family+'_T1']['ObservedUpper_kg']);U=U+guard*max(1,U)
  for name,h in [('strict_direction',F(0)),('one_percent',F(1,100))]:
   old=oldboundary[family,name];at0=verdict(s['initial'],U,h);event=None
   if at0!='pass':status='not_certified_at_baseline' if at0=='fail' else at0
   else:
    status='certified_through_1'
    for e in s['events']:
     post=verdict(e['after'],U,h)
     if post!='pass':event=e;status='boundary_event' if post=='fail' else post;break
   row=dict(FamilyID=family,Nseg=tr['Nseg'],OriginalLowPanelDomain=tr['InStableDomain'],Criterion=name,Status=status,EventID='',EventLowerDecimal='',EventUpperDecimal='',EventParameter='',BeforeContrastLower_percent='',BeforeContrastUpper_percent='',AfterContrastLower_percent='',AfterContrastUpper_percent='',ChangedGroups='',GroupIDs='',ArchivedX3UpperGuarded_kg=float(U),PreviousBisectionStatus=old['Status'],BisectionContainsEvent='')
   if event:
    e=event;ba,bb=lower_interval(e['before']);aa,ab=lower_interval(e['after'])
    contained=float(old['LastCertified_u_g'])-1e-12<=float(e['low'])<=float(e['high'])<=float(old['FirstUncertified_u_g'])+1e-12
    row.update(EventID=e['row']['EventID'],EventLowerDecimal=e['row']['EventLowerDecimal'],EventUpperDecimal=e['row']['EventUpperDecimal'],EventParameter=e['row']['EventParameter'],BeforeContrastLower_percent=float(100*contrast(U,bb)),BeforeContrastUpper_percent=float(100*contrast(U,ba)),AfterContrastLower_percent=float(100*contrast(U,ab)),AfterContrastUpper_percent=float(100*contrast(U,aa)),ChangedGroups=e['row']['ChangedGroups'],GroupIDs=e['row']['GroupIDs'],BisectionContainsEvent=contained)
    ck('event_bracket_'+family+'_'+name,contained)
    if family=='C002':focus.append(row)
   else:ck('event_status_'+family+'_'+name,status==old['Status'])
   boundaries.append(row)
 ck('all_boundaries_definite',all(r['Status']!='arithmetic_unresolved' for r in boundaries))

 U=F(cc['C002_T1']['ObservedUpper_kg']);U=U+guard*max(1,U);s=states['C002_T4'];steps=[]
 def step(u,coef,side,event):
  low,high=lower_interval(coef);return dict(u_g=u,Side=side,EventID=event,LambdaLower_kg=float(low),X3UpperGuarded_kg=float(U),UpperContrast_percent=float(100*contrast(U,low)))
 steps.append(step(.8,s['initial'],'initial',''))
 for e in s['events']:
  x=e['row']['EventParameter'];steps.append(step(x,e['before'],'left_limit',e['row']['EventID']));steps.append(step(x,e['after'],'event_and_right',e['row']['EventID']))
 steps.append(step(1.,s['events'][-1]['after'] if s['events'] else s['initial'],'endpoint',''))
 focus_ids={r['EventID'] for r in focus};focusgroups=[r for r in group_events if r['EventID'] in focus_ids]
 files={'case_events.csv':case_events,'group_transitions.csv':group_events,'initial_states.csv':initial,'grid_reconstruction.csv':gridcheck,'certificate_event_boundaries.csv':boundaries,'C002_first_loss.csv':focus,'C002_first_loss_groups.csv':focusgroups,'C002_staircase.csv':steps}
 for name,rows in files.items():write(OUT/name,rows)
 ck('inputs_unchanged',all(sha(ROOT/path)==value for path,value in hashes.items()))
 write(OUT/'checks.csv',checks)
 exact=dict(PiLowerNumerator=str(pilo.numerator),PiLowerDenominator=str(pilo.denominator),PiUpperNumerator=str(pihi.numerator),PiUpperDenominator=str(pihi.denominator),PiEnclosureWidth=float(pihi-pilo),Proof='Machin identity with alternating-series remainder intervals; all arithmetic before export is Fraction/integer')
 (OUT/'scalar_enclosure.json').write_text(json.dumps(exact,indent=2),encoding='utf-8')
 receipt=dict(Pass=True,StartedUTC=started,FinishedUTC=datetime.now(timezone.utc).isoformat(),ElapsedSeconds=time.perf_counter()-start,Python=sys.version,SourceSHA256=sha(__file__),ProtocolSHA256=sha(PROTOCOL),InputSHA256=hashes,Cases=80,Groups=825,CatalogueEntries=763,EffectiveCaseEvents=len(case_events),GroupTransitions=len(group_events),CertificateCriteria=len(boundaries),GridChecks=len(gridcheck),ChecksPassed=len(checks),MaximumGridMassDifference_kg=max(r['AbsoluteDifference_kg'] for r in gridcheck),PiEnclosureWidth=float(pihi-pilo),NewFiniteElementCalls=0,NewSearchCalls=0,NewFeasibilityClaims=0,FocusSelection='C002 chosen after observing prior rule-sensitivity loss; exploratory mechanism diagnosis',C002FirstLoss=focus,C002ChangedGroups=focusgroups,OutputSHA256={name:sha(OUT/name) for name in files})
 (OUT/'execution_receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False),encoding='utf-8')
 print(json.dumps({k:v for k,v in receipt.items() if k not in ['InputSHA256','OutputSHA256']},indent=2,allow_nan=False))

if __name__=='__main__':main()
