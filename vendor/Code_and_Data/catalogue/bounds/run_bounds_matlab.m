function receipt=run_bounds_matlab(outputDirectory)



here=fileparts(mfilename('fullpath')); catalogueRoot=fileparts(here); root=fileparts(catalogueRoot);
if nargin<1,outputDirectory=fullfile(catalogueRoot,'results','bounds','matlab');end
if ~isfolder(outputDirectory),mkdir(outputDirectory);end
timer=tic;started=stamp();protocolFile=fullfile(catalogueRoot,'protocol','bounds_protocol_initial.json');
P=jsondecode(fileread(protocolFile));B=fullfile(root,'research','data','reference_results','bound_decomposition_initial');
memberFile=fullfile(B,'member_components.csv');groupFile=fullfile(B,'group_components.csv');caseFile=fullfile(B,'case_components.csv');
certFile=fullfile(root,'research','data','derived','baseline_certificates.csv');
compFile=fullfile(fileparts(fileparts(root)),'inputs','inherited_prediction','results','confirmatory_initial','case_comparison.csv');
inputFiles={protocolFile,memberFile,groupFile,caseFile,certFile,compFile};
manifest=struct([]);for j=1:numel(inputFiles),manifest(j).Path=inputFiles{j};manifest(j).SHA256=digest(inputFiles{j});end
sourceSHA=digest([mfilename('fullpath') '.m']);protocolSHA=digest(protocolFile);
writejson(fullfile(outputDirectory,'execution_start.json'),struct('StartedUTC',started,'ProtocolSHA256',protocolSHA,'SourceSHA256',sourceSHA,'InputManifest',manifest,'Status','started-not-yet-validated'));
M=readtable(memberFile,'TextType','string');G=readtable(groupFile,'TextType','string');C=readtable(caseFile,'TextType','string');
T=readtable(certFile,'TextType','string');S=readtable(compFile,'TextType','string');
caseIDs=sort(unique(C.CaseID));families=sortrows(T,'FamilyID');ncase=numel(caseIDs);assert(ncase==80&&height(M)==9610&&height(G)==825&&height(T)==40);

diameters=[];thicknesses=[];
for D=50:25:3750
 if D<=500,n=3;else,n=6;end
 choices=unique(max(round(linspace(D/50,D/35,n)),1));
 for t=choices
  if t<D/2&&D/t>=35-1e-12&&D/t<=50+1e-12,diameters(end+1,1)=D;thicknesses(end+1,1)=t;end
 end
end
D=diameters;t=thicknesses;d=D-2*t;A=pi/4*(D.^2-d.^2);I=pi/64*(D.^4-d.^4);r=sqrt(I./A);
catalogue=table(D,t,A,I,r,'VariableNames',{'D_mm','T_mm','Area_mm2','I_mm4','RadiusGyration_mm'});
catalogue=sortrows(catalogue,{'Area_mm2','I_mm4','D_mm','T_mm'});assert(height(catalogue)==763);
catalogue=addvars(catalogue,(1:height(catalogue))','Before',1,'NewVariableNames','CatalogueRow');
rho=7850e-9;threshold=1+P.acceptance_tolerance+P.lower_relaxation_ratio_slack;massGuard=P.scalar_mass_guard_relative;
lengths=cell(ncase,1);qvalues=cell(ncase,1);groups=cell(ncase,1);upper=zeros(ncase,1);caseRow=zeros(ncase,1);
checks=struct('Check',{},'Pass',{},'Value',{});groupInputs=cell(0,5);witness=cell(ncase,10);baseline=cell(ncase,6);
for c=1:ncase
 id=caseIDs(c);cr=find(C.CaseID==id);sr=find(S.CaseID==id);assert(isscalar(cr)&&isscalar(sr));caseRow(c)=cr;
 mm=M(M.CaseID==id,:);gg=unique(mm.GroupID);groups{c}=gg;lengths{c}=zeros(numel(gg),1);qvalues{c}=lengths{c};
 for j=1:numel(gg)
  m=mm(mm.GroupID==gg(j),:);lengths{c}(j)=sum(m.Length_mm);qvalues{c}(j)=max(m.EffectiveLengthFactor.*m.Length_mm./m.SlendernessLimit);
  groupInputs(end+1,:)={id,gg(j),lengths{c}(j),qvalues{c}(j),height(m)};
 end
 [lower,raw,ix]=lower_at(c,.8);reference=C.GuardedCatalogue_kg(cr);relative=abs(lower-reference)/max([1,abs(lower),abs(reference)]);
 check(['baseline_lower_' char(id)],relative<1e-11,relative);
 check(['archived_qualification_flag_' char(id)],S.Status(sr)=="verified-budget-best"&&S.FineFeasibleStarts(sr)>=1,0);
 U=C.ObservedUpper_kg(cr);check(['baseline_upper_table_' char(id)],abs(U-S.BestMass_kg(sr))<=1e-12*max(1,U),0);
 for j=1:numel(gg)
  row=find(G.CaseID==id&G.GroupID==gg(j));check(sprintf('catalogue_row_%s_%d',id,gg(j)),ix(j)==G.SelectedCatalogueRow(row),0);
 end
 upper(c)=U+massGuard*max(1,U);selected=fullfile(root,'research','data','derived','selected_designs',[char(id) '.mat']);
 manifest(end+1)=struct('Path',selected,'SHA256',digest(selected));
 witness(c,:)={id,C.FamilyID(cr),C.Topology(cr),U,massGuard*max(1,U),upper(c),S.Status(sr),S.BestJobID(sr),digest(selected),"fixed design qualified at the reference target"};
 baseline(c,:)={id,raw,C.RawCatalogue_kg(cr),lower,reference,relative};
end
ug=P.parameter_grid(:);ngrid=numel(ug);lowerGrid=zeros(ncase,ngrid);rawGrid=lowerGrid;grid=cell(ncase*ngrid,11);idx=0;
for u=1:ngrid
 for c=1:ncase
  [L,raw,ix]=lower_at(c,ug(u));lowerGrid(c,u)=L;rawGrid(c,u)=raw;cr=caseRow(c);idx=idx+1;
  grid(idx,:)={caseIDs(c),C.FamilyID(cr),C.Topology(cr),C.Nseg(cr),ug(u),raw,L,upper(c),upper(c)/L-1,L/upper(c),strjoin(string(ix),';')};
 end
end
for c=1:ncase
 check(['lower_monotone_' char(caseIDs(c))],all(diff(lowerGrid(c,:))<=1e-6),0);
 check(['all_bounds_below_archived_upper_' char(caseIDs(c))],all(lowerGrid(c,:)<=upper(c)),0);
end
pair=cell(height(families)*ngrid,10);boundary=cell(height(families)*2,10);head=cell(height(families)*2,8);ip=0;ib=0;ih=0;
for f=1:height(families)
 fam=families.FamilyID(f);ca=find(caseIDs==fam+"_T1");cb=find(caseIDs==fam+"_T4");UA=upper(ca);UB=upper(cb);domain=double(families.InStableDomain(f));panels=families.Nseg(f);
 for u=1:ngrid
  lo=contrast(lowerGrid(ca,u),UB);hi=contrast(UA,lowerGrid(cb,u));ip=ip+1;
  pair(ip,:)={fam,panels,domain,ug(u),100*lo,100*hi,double(hi<0),double(hi<=-.01),double(lo>0),"fixed-archived-witness-certificate"};
 end
 names=["strict_direction","one_percent"];
 for k=1:2
  h=(k-1)*.01;
  if ~passes(cb,.8,UA,h),status="not_certified_at_baseline";left=NaN;right=.8;
  elseif passes(cb,1,UA,h),status="certified_through_1";left=1;right=NaN;
  else
   left=.8;right=1;
   while right-left>P.bisection_bracket_tolerance
    mid=(left+right)/2;if passes(cb,mid,UA,h),left=mid;else,right=mid;end
   end
   status="boundary_bracketed";check(char("boundary_"+fam+"_"+names(k)),passes(cb,left,UA,h)&&~passes(cb,right,UA,h)&&right-left<=P.bisection_bracket_tolerance,0);
  end
  if isnan(left),dleft=NaN;else,dleft=100*contrast(UA,lower_at(cb,left));end
  if isnan(right),dright=NaN;else,dright=100*contrast(UA,lower_at(cb,right));end
  ib=ib+1;boundary(ib,:)={fam,panels,domain,names(k),status,left,right,right-left,dleft,dright};
 end
 for u=[.8,1]
  LB=lower_at(cb,u);ceiling=LB*1.99/2.01;ih=ih+1;
  head(ih,:)={fam,panels,u,UA,LB,ceiling,100*(ceiling-UA)/UA,max(0,100*(UA-ceiling)/UA)};
 end
end
PT=cell2table(pair,'VariableNames',{'FamilyID','Nseg','OriginalLowPanelDomain','u_g','LowerContrast_percent','UpperContrast_percent','CertifiesStrictX3Direction','CertifiesX3OnePercent','CertifiesStrictLambdaDirection','Interpretation'});
counts=cell(ngrid*3,6);n=0;domains=["all_40","original_low_panel_13","remaining_27"];
for u=1:ngrid
 for k=1:3
  keep=PT.u_g==ug(u);if k==2,keep=keep&PT.OriginalLowPanelDomain==1;elseif k==3,keep=keep&PT.OriginalLowPanelDomain==0;end
  n=n+1;counts(n,:)={ug(u),domains(k),sum(keep),sum(PT.CertifiesStrictX3Direction(keep)),sum(PT.CertifiesX3OnePercent(keep)),sum(PT.CertifiesStrictLambdaDirection(keep))};
 end
end
writeT('catalogue_rebuilt.csv',catalogue);
writeT('group_inputs.csv',cell2table(groupInputs,'VariableNames',{'CaseID','GroupID','TotalLength_mm','Q_mm','Members'}));
writeT('archived_witnesses.csv',cell2table(witness,'VariableNames',{'CaseID','FamilyID','Topology','ArchivedUpper_kg','UpperComparisonGuard_kg','GuardedUpper_kg','ArchivedStatus','BestJobID','SelectedVectorSHA256','Qualification'}));
writeT('baseline_reconstruction.csv',cell2table(baseline,'VariableNames',{'CaseID','RebuiltRaw_kg','ReferenceRaw_kg','RebuiltLower_kg','ReferenceLower_kg','RelativeError'}));
writeT('case_grid.csv',cell2table(grid,'VariableNames',{'CaseID','FamilyID','Topology','Nseg','u_g','RawLower_kg','GuardedLower_kg','GuardedArchivedUpper_kg','UpperToLowerGap','LowerToUpperRatio','SelectedCatalogueRows'}));
writeT('paired_grid.csv',PT);
writeT('certificate_boundaries.csv',cell2table(boundary,'VariableNames',{'FamilyID','Nseg','OriginalLowPanelDomain','Criterion','Status','LastCertified_u_g','FirstUncertified_u_g','BracketWidth','UpperContrastAtLast_percent','UpperContrastAtFirst_percent'}));
writeT('certificate_counts.csv',cell2table(counts,'VariableNames',{'u_g','Domain','Families','StrictX3Certificates','OnePercentX3Certificates','StrictLambdaCertificates'}));
writeT('witness_headroom.csv',cell2table(head,'VariableNames',{'FamilyID','Nseg','u_g','ArchivedX3Upper_kg','LambdaNecessaryLower_kg','MaxX3UpperForOnePercent_kg','CertificateHeadroom_percent','NeededUpperReduction_percent'}));
stable=true;for j=1:numel(manifest),stable=stable&&strcmp(manifest(j).SHA256,digest(manifest(j).Path));end
check('all_inputs_unchanged',stable,0);writeT('checks.csv',struct2table(checks));
files=dir(fullfile(outputDirectory,'*.csv'));outputManifest=struct([]);
for j=1:numel(files),outputManifest(j).Path=files(j).name;outputManifest(j).SHA256=digest(fullfile(files(j).folder,files(j).name));end
receipt=struct('Schema','exploratory-parameterized-bounds-matlab','Pass',true,'StartedUTC',started,'FinishedUTC',stamp(),'ElapsedSeconds',toc(timer),'MATLAB',version,'ProtocolSHA256',protocolSHA,'SourceSHA256',sourceSHA,'InputManifest',manifest,'OutputManifest',outputManifest,'OriginalCases',80,'Groups',825,'CatalogueEntries',763,'ParameterValues',21,'CaseGridRows',size(grid,1),'PairGridRows',size(pair,1),'BoundaryRows',size(boundary,1),'ChecksPassed',numel(checks),'NewFiniteElementCalls',0,'NewSearchCalls',0,'NewAcceptanceClaims',0,'AllInputsUnchanged',stable,'MaximumBaselineRelativeError',max(cell2mat(baseline(:,6))),'Scope',P.analysis_status);
writejson(fullfile(outputDirectory,'execution_receipt.json'),receipt);disp(rmfield(receipt,{'InputManifest','OutputManifest'}));

 function [lower,raw,index]=lower_at(c,u)
  len=lengths{c};q=qvalues{c};index=zeros(numel(q),1);mass=zeros(numel(q),1);
  for g=1:numel(q)
   admissible=(q(g)./catalogue.RadiusGyration_mm/u)<=threshold;
   j=find(admissible,1,'first');assert(~isempty(j));index(g)=j;mass(g)=rho*len(g)*catalogue.Area_mm2(j);
  end
  raw=sum(mass);lower=max(0,raw-massGuard*max(1,raw));
 end
 function tf=passes(c,u,U,h)
  L=lower_at(c,u);if h==0,tf=L>U;else,tf=(2-h)*L>=(2+h)*U;end
 end
 function check(name,ok,value)
  checks(end+1)=struct('Check',name,'Pass',logical(ok),'Value',value);assert(ok,'RevisionBounds:CheckFailed','%s',name);
 end
 function writeT(name,data),writetable(data,fullfile(outputDirectory,name));end
end
function d=contrast(a,b),d=2*(a-b)/(a+b);end
function s=stamp(),s=char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss.SSS''Z'''));end
function writejson(file,data)
f=fopen(file,'w','n','UTF-8');assert(f>0);cleanup=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(data,PrettyPrint=true));
end
function h=digest(file)
f=fopen(file,'rb');assert(f>0);clean=onCleanup(@()fclose(f));bytes=fread(f,Inf,'*uint8');
engine=java.security.MessageDigest.getInstance('SHA-256');engine.update(bytes);raw=typecast(engine.digest(),'uint8');h=lower(reshape(dec2hex(raw,2).',1,[]));
end
