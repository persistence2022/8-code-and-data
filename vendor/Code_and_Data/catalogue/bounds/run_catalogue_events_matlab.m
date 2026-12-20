function receipt=run_catalogue_events_matlab(outputDirectory)



here=fileparts(mfilename('fullpath'));rev=fileparts(here);root=fileparts(rev);
if nargin<1,outputDirectory=fullfile(rev,'results','bounds','events_matlab');end
if ~isfolder(outputDirectory),mkdir(outputDirectory);end
timer=tic;started=stamp();protocol=fullfile(rev,'protocol','bounds_catalogue_event_protocol_initial.json');
B=fullfile(root,'research','data','reference_results','bound_decomposition_initial');
inputFiles={protocol,fullfile(B,'member_components.csv'),fullfile(B,'group_components.csv'),fullfile(B,'case_components.csv'),fullfile(root,'research','data','derived','baseline_certificates.csv'),fullfile(rev,'results','bounds','matlab','case_grid.csv')};
manifest=struct([]);for k=1:numel(inputFiles),manifest(k).Path=inputFiles{k};manifest(k).SHA256=digest(inputFiles{k});end
sourceSHA=digest([mfilename('fullpath') '.m']);writejson(fullfile(outputDirectory,'execution_start.json'),struct('StartedUTC',started,'SourceSHA256',sourceSHA,'ProtocolSHA256',digest(protocol),'Inputs',manifest));
M=readtable(inputFiles{2},'TextType','string');G=readtable(inputFiles{3},'TextType','string');C=readtable(inputFiles{4},'TextType','string');T=readtable(inputFiles{5},'TextType','string');
cases=sort(C.CaseID);T=sortrows(T,'FamilyID');assert(numel(cases)==80&&height(G)==825);


D=[];t=[];
for dd=50:25:3750
 if dd<=500,n=3;else,n=6;end
 tt=unique(max(1,round(linspace(dd/50,dd/35,n))));
 for th=tt
  if th<dd/2&&dd/th>=35-1e-12&&dd/th<=50+1e-12,D(end+1,1)=dd;t(end+1,1)=th;end
 end
end
d=D-2*t;A=pi*(D.^2-d.^2)/4;I=pi*(D.^4-d.^4)/64;r=sqrt(D.^2+d.^2)/4;
cat=sortrows(table(D,t,A,I,r),{'A','I','D','t'});assert(height(cat)==763);
threshold=1.000100000001;rho=7850e-9;guard=1e-12;
caseRows=cell(0,14);groupRows=cell(0,25);initial=cell(80,5);states=cell(80,1);checks=struct('Check',{},'Pass',{},'Value',{});
for c=1:numel(cases)
 id=cases(c);m=M(M.CaseID==id,:);groups=unique(m.GroupID);length=zeros(numel(groups),1);q=length;oldidx=length;controllers=strings(numel(groups),1);changes=zeros(0,4);
 for g=1:numel(groups)
  e=m(m.GroupID==groups(g),:);length(g)=sum(e.Length_mm);qr=e.EffectiveLengthFactor.*e.Length_mm./e.SlendernessLimit;q(g)=max(qr);controllers(g)=strjoin(string(e.ElementID(qr==q(g))),';');
  event=q(g)./(threshold*cat.r);old=find(event<=.8,1,'first');assert(~isempty(old));oldidx(g)=old;
  candidates=find(event>.8&event<=1&(1:height(cat))'<old);events=sortrows([event(candidates),candidates],[1,2]);
  j=1;
  while j<=size(events,1)
   same=find(events(:,1)==events(j,1));new=min(events(same,2));
   if new<old,changes(end+1,:)=[events(j,1),g,old,new];old=new;end
   j=max(same)+1;
  end
 end
 raw=rho*sum(length.*cat.A(oldidx));initialRaw=raw;initial(c,:)={id,.8,raw,raw-guard*max(1,raw),numel(groups)};
 cr=find(C.CaseID==id);check(['baseline_' char(id)],abs((raw-guard*raw)-C.GuardedCatalogue_kg(cr))<=1e-8+1e-11*C.GuardedCatalogue_kg(cr),0);
 changes=sortrows(changes,[1,2]);events=unique(changes(:,1));local=cell(numel(events),7);cluster=0;previous=-Inf;
 for j=1:numel(events)
  u=events(j);if u-previous>1e-12,cluster=cluster+1;end;previous=u;
  eventid=sprintf('%s_E%04d',id,j);ix=find(changes(:,1)==u);before=raw;groupids=zeros(numel(ix),1);
  for kk=1:numel(ix)
   row=changes(ix(kk),:);g=row(2);old=row(3);new=row(4);groupid=groups(g);groupids(kk)=groupid;gr=find(G.CaseID==id&G.GroupID==groupid);
   oldMass=rho*length(g)*cat.A(old);newMass=rho*length(g)*cat.A(new);raw=raw+newMass-oldMass;
   groupRows(end+1,:)={id,string(eventid),j,u,cluster,groupid,G.Panel(gr),G.MemberClass(gr),length(g),q(g),controllers(g),old,new,cat.D(old),cat.t(old),cat.D(new),cat.t(new),cat.r(old),cat.r(new),cat.A(old),cat.A(new),oldMass,newMass,newMass-oldMass,"Catalogue section switch in the lower relaxation."};
  end
  check([eventid '_decreases_mass'],raw<before,raw-before);
  caseRows(end+1,:)={id,string(eventid),j,u,cluster,numel(ix),strjoin(string(groupids),';'),before,raw,before*(1-guard),raw*(1-guard),raw-before,string(''),string('')};
  local(j,:)={u,before,raw,string(eventid),numel(ix),strjoin(string(groupids),';'),cluster};
 end
 states{c}=struct('Initial',initialRaw,'Events',{local});
end
CT=cell2table(caseRows,'VariableNames',{'CaseID','EventID','EventIndex','EventParameter','NearEqualCluster','ChangedGroups','GroupIDs','RawBefore_kg','RawAfter_kg','GuardedBefore_kg','GuardedAfter_kg','MassChange_kg','EventLowerDecimal','EventUpperDecimal'});
GT=cell2table(groupRows,'VariableNames',{'CaseID','EventID','EventIndex','EventParameter','NearEqualCluster','GroupID','Panel','MemberClass','TotalLength_mm','Q_mm','ControllingMemberIDs','OldCatalogueRow','NewCatalogueRow','OldD_mm','OldT_mm','NewD_mm','NewT_mm','OldRadius_mm','NewRadius_mm','OldArea_mm2','NewArea_mm2','OldGroupMass_kg','NewGroupMass_kg','GroupMassChange_kg','Interpretation'});


boundaries=cell(80,15);ib=0;focusIDs=strings(0,1);
for f=1:height(T)
 family=T.FamilyID(f);ca=find(cases==family+"_T1");cb=find(cases==family+"_T4");cr=find(C.CaseID==cases(ca));U=C.ObservedUpper_kg(cr)*(1+guard);s=states{cb};
 for k=1:2
  h=(k-1)*.01;if k==1,name="strict_direction";else,name="one_percent";end
  eventid="";eventparameter=NaN;beforeContrast=NaN;afterContrast=NaN;changed=NaN;groupids="";selected=[];
  if ~passes(s.Initial,U,h),status="not_certified_at_baseline";
  else
   status="certified_through_1";
   for j=1:size(s.Events,1)
    if ~passes(s.Events{j,3},U,h),selected=j;break;end
   end
   if ~isempty(selected)
    j=selected;status="boundary_event";eventparameter=s.Events{j,1};eventid=s.Events{j,4};changed=s.Events{j,5};groupids=s.Events{j,6};beforeContrast=100*contrast(U,s.Events{j,2}*(1-guard));afterContrast=100*contrast(U,s.Events{j,3}*(1-guard));
    check(char("before_event_pass_"+family+"_"+name),passes(s.Events{j,2},U,h),0);
   end
  end
  ib=ib+1;boundaries(ib,:)={family,T.Nseg(f),T.InStableDomain(f),name,status,eventid,eventparameter,beforeContrast,beforeContrast,afterContrast,afterContrast,changed,groupids,U,"double-precision-event-enumeration;not-an-exact-arithmetic-enclosure"};
  if family=="C002"&&strlength(eventid)>0,focusIDs(end+1)=eventid;end
 end
end
BT=cell2table(boundaries,'VariableNames',{'FamilyID','Nseg','OriginalLowPanelDomain','Criterion','Status','EventID','EventParameter','BeforeContrastLower_percent','BeforeContrastUpper_percent','AfterContrastLower_percent','AfterContrastUpper_percent','ChangedGroups','GroupIDs','ArchivedX3UpperGuarded_kg','CoordinateMeaning'});

oldgrid=readtable(inputFiles{6},'TextType','string');gridcheck=cell(height(oldgrid),6);
for j=1:height(oldgrid)
 c=find(cases==oldgrid.CaseID(j));s=states{c};raw=s.Initial;
 for k=1:size(s.Events,1),if s.Events{k,1}<=oldgrid.u_g(j),raw=s.Events{k,3};else,break;end,end
 lower=raw*(1-guard);diff=abs(lower-oldgrid.GuardedLower_kg(j));ok=diff<=1e-8+1e-11*oldgrid.GuardedLower_kg(j);
 gridcheck(j,:)={oldgrid.CaseID(j),oldgrid.u_g(j),lower,oldgrid.GuardedLower_kg(j),diff,ok};
end
check('all_1680_grid_values_agree',height(oldgrid)==1680&&all(cell2mat(gridcheck(:,6))),max(cell2mat(gridcheck(:,5))));
cb=find(cases=="C002_T4");cr=find(C.CaseID=="C002_T1");U=C.ObservedUpper_kg(cr)*(1+guard);s=states{cb};stepRows=cell(0,6);
stepRows(end+1,:)={.8,"initial","",s.Initial*(1-guard),U,100*contrast(U,s.Initial*(1-guard))};
for j=1:size(s.Events,1)
 for side=1:2
  if side==1,label="left_limit";raw=s.Events{j,2};else,label="event_and_right";raw=s.Events{j,3};end
  stepRows(end+1,:)={s.Events{j,1},label,s.Events{j,4},raw*(1-guard),U,100*contrast(U,raw*(1-guard))};
 end
end
stepRows(end+1,:)={1,"endpoint","",raw*(1-guard),U,100*contrast(U,raw*(1-guard))};
writeT('case_events.csv',CT);writeT('group_transitions.csv',GT);
writeT('initial_states.csv',cell2table(initial,'VariableNames',{'CaseID','u_g','RawLower_kg','GuardedLower_kg','Groups'}));
writeT('certificate_event_boundaries.csv',BT);writeT('C002_first_loss.csv',BT(BT.FamilyID=="C002",:));writeT('C002_first_loss_groups.csv',GT(ismember(GT.EventID,focusIDs),:));
writeT('C002_staircase.csv',cell2table(stepRows,'VariableNames',{'u_g','Side','EventID','LambdaLower_kg','X3UpperGuarded_kg','UpperContrast_percent'}));
writeT('grid_reconstruction.csv',cell2table(gridcheck,'VariableNames',{'CaseID','u_g','EventLower_kg','PreviousLower_kg','AbsoluteDifference_kg','Pass'}));
stable=true;for k=1:numel(manifest),stable=stable&&strcmp(manifest(k).SHA256,digest(manifest(k).Path));end
check('all_inputs_unchanged',stable,0);writeT('checks.csv',struct2table(checks));
files=dir(fullfile(outputDirectory,'*.csv'));outManifest=struct([]);for k=1:numel(files),outManifest(k).Path=files(k).name;outManifest(k).SHA256=digest(fullfile(files(k).folder,files(k).name));end
receipt=struct('Pass',true,'StartedUTC',started,'FinishedUTC',stamp(),'ElapsedSeconds',toc(timer),'MATLAB',version,'SourceSHA256',sourceSHA,'ProtocolSHA256',digest(protocol),'InputManifest',manifest,'OutputManifest',outManifest,'Cases',80,'Groups',825,'CatalogueEntries',763,'EffectiveCaseEvents',height(CT),'GroupTransitions',height(GT),'CertificateCriteria',height(BT),'GridChecks',height(oldgrid),'ChecksPassed',numel(checks),'NewFiniteElementCalls',0,'NewSearchCalls',0,'NewFeasibilityClaims',0,'FocusSelection','C002 selected after observing previous sensitivity results; exploratory','CoordinateScope','Independent double-precision eligibility events; exact encoded-input scalar enclosures are separately computed in Python');
writejson(fullfile(outputDirectory,'execution_receipt.json'),receipt);disp(rmfield(receipt,{'InputManifest','OutputManifest'}));
 function tf=passes(raw,U,h)
  lower=raw*(1-guard);if h==0,tf=lower>U;else,tf=(2-h)*lower>=(2+h)*U;end
 end
 function check(name,ok,value),checks(end+1)=struct('Check',name,'Pass',logical(ok),'Value',value);assert(ok,'CatalogueEvent:Failed','%s',name);end
 function writeT(name,data),writetable(data,fullfile(outputDirectory,name));end
end
function d=contrast(a,b),d=2*(a-b)/(a+b);end
function s=stamp(),s=char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss.SSS''Z'''));end
function writejson(file,data)
f=fopen(file,'w','n','UTF-8');assert(f>0);clean=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(data,PrettyPrint=true));
end
function h=digest(file)
f=fopen(file,'rb');assert(f>0);clean=onCleanup(@()fclose(f));bytes=fread(f,Inf,'*uint8');
engine=java.security.MessageDigest.getInstance('SHA-256');engine.update(bytes);raw=typecast(engine.digest(),'uint8');h=lower(reshape(dec2hex(raw,2).',1,[]));
end
