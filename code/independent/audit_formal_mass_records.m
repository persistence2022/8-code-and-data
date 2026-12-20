function receipt=audit_formal_mass_records(runName,dest)

root=fileparts(fileparts(fileparts(mfilename('fullpath'))));addpath(fullfile(root,'code','mass'),fullfile(root,'code','mechanics'));core_setup_paths(root);
if nargin<1||isempty(runName),out=computation_archive(root,'mass');[~,runName]=fileparts(out);else,out=fullfile(root,'results','mass',runName);end
if nargin<2||isempty(dest),dest=fullfile(root,'results','independent_mass_audit',char(java.util.UUID.randomUUID));end
if ~isfolder(dest),mkdir(dest);end
archived=strcmp(out,computation_archive(root,'mass'));inputRecords=computation_inputs(root,{out},archived);
reg=readtable(fullfile(root,'inputs','mass','geometry_registry.csv'),TextType='string');p=jsondecode(fileread(fullfile(root,'protocol','formal_mass_initial.json')));bp=jsondecode(fileread(fullfile(root,'protocol','continuous_direction_stability_initial.json')));sample=dir(fullfile(out,'*','completed.json'));first=jsondecode(fileread(fullfile(sample(1).folder,sample(1).name)));ctx=struct('SHA256',first.Context);checks=cell(0,4);summary=cell(0,13);filelist=cell(0,3);
addpath(fullfile(root,'code','mechanics'));core_setup_paths(root);
for i=1:height(reg)
 id=char(reg.CaseID(i));folder=fullfile(out,id);af=fullfile(folder,'completed.mat');a=load(af,'C');C=a.C;if ~archived,core_cache_manifest('verify',folder,C.Context);end;remember(af);remember(fullfile(folder,'completed.json'));b=load(fullfile(root,'inputs','mass',[id '.mat']),'caseData');d=b.caseData;
 check('case-context-and-identity',strcmp(C.Context,ctx.SHA256)&&strcmp(C.CaseID,id)&&strcmp(C.Partition,reg.Partition(i))&&C.Topology==reg.Topology(i)&&C.Nseg==reg.Nseg(i),'Completed identity matches frozen input');
 check('bound-record',close(C.LowerBound_kg,d.Bound.MassLowerBound_kg),'Input bound equality');
 tr=readtable(fullfile(folder,'qualification_trace.csv'),TextType='string');remember(fullfile(folder,'qualification_trace.csv'));
 check('validation-call-counts',sum(startsWith(tr.Phase,'nominal-'))==C.NominalValidationCalls&&sum(startsWith(tr.Phase,'common-'))==C.QualificationEnvelopeCalls,'Search and qualification costs remain separate');
 total=0;
 for j=1:numel(p.Starts)
  name=char(p.Starts{j});sf=fullfile(folder,[name '_search.mat']);a=load(sf,'R');R=a.R;total=total+R.Budget.UsedCalls;remember(sf);
  check(['budget-' name],R.Budget.Limit==p.BudgetCallsPerStart&&R.Budget.UsedCalls<=p.BudgetCallsPerStart&&sum(R.Trace.ChargedCall)==R.Budget.UsedCalls,'32 charged calls per start, including failure/interruption');
  check(['trace-budget-' name],sum(R.Trace.CacheHit)==R.Budget.CacheHits&&R.Budget.ExternalCacheReuse==0,'Cache hits are not independent external evaluations');
 end
 check('total-search-cost',total==C.SearchCalls&&total<=numel(p.Starts)*p.BudgetCallsPerStart,'Case search budget');
 nominalMass=Inf;commonMass=Inf;
 if ~isempty(C.NominalIDs)
  nominalMass=mass(C.NominalIDs);check('nominal-mass',close(nominalMass,C.NominalMass_kg),'Independent member-length/area/rho sum');check('nominal-lower-bound',C.LowerBound_kg<=nominalMass+1e-7,'Necessary mass lower bound');
  starts=C.Starts;if isstruct(starts),starts=num2cell(starts);end
  masses=cellfun(@(s)s.Mass_kg,starts);check('nominal-start-selection',close(min(masses),nominalMass),'Lighter passing nominal start selected');
 else,check('no-nominal-upper',isinf(C.NominalMass_kg),'Missing witness remains infinity');end
 if C.CommonQualified
  commonMass=mass(C.CommonIDs);check('common-mass',close(commonMass,C.CommonMass_kg),'Independent unchanged member objective');check('common-lower-bound',C.LowerBound_kg<=commonMass+1e-7,'Common intersection subset preserves necessary bound');check('common-no-area-decrease',commonMass+1e-7>=nominalMass,'Repair mass does not fall below selected nominal witness');
  reps=unique(tr.Repair(tr.Phase=="common-final"));valid=[];
  for rep=reps.',tt=tr(tr.Phase=="common-final" & tr.Repair==rep,:);if height(tt)==numel(p.ConnectionScenarios)&&all(tt.EnvelopePass)&&all(tt.Mesh4Pass)&&all(tt.Mesh8Pass),valid(end+1)=rep;end,end
  check('qualified-final-iteration',~isempty(valid),'All three final scenarios pass together');
  if ~isempty(valid)
   rep=max(valid);finalMax=[];coarseMax=[];
   for phase=["coarse" "final"]
    for j=1:numel(p.ConnectionScenarios)
     sn=char(p.ConnectionScenarios(j).Name);ff=fullfile(folder,sprintf('%s_%02d_%s.mat',phase,rep,sn));a=load(ff,'z','qs','ids');remember(ff);z=a.z;
     check([char(phase) '-' sn '-same-ids'],isequal(a.ids(:),C.CommonIDs(:))&&isequal(z.GroupTable.SectionID(:),C.CommonIDs(:))&&isequal(z.MemberTable.SectionID(:),C.CommonIDs(d.Model.Elements.GroupID)),'Same section vector across scenario, angle grid and FE mesh');
     step=p.ValidationAngleStep_deg;if phase=="final",step=p.RefinementAngleStep_deg;end;nang=round(360/step);expected=(0:nang-1)'*step;
     check([char(phase) '-' sn '-angle-grid'],numel(z.AnglesDeg)==nang&&max(abs(z.AnglesDeg(:)-expected))<1e-9&&height(z.BaseReaction)==nang*size(d.Cfg.Load.Matrix,1),'Exact declared angular grid and all load rows');
     check([char(phase) '-' sn '-full-envelope'],z.FatigueEvaluated&&~z.AngularContinuousCertified&&z.MaxConstraintRatio<=1+p.FeasibilityTolerance&&close(z.Mass_kg,commonMass),'ULS and fatigue qualification on the specified finite angular grid.');
     expectedMeshes=p.MeshSegments(1);if phase=="final",expectedMeshes=p.MeshSegments;end
     check([char(phase) '-' sn '-mesh-count'],numel(a.qs)==numel(expectedMeshes),'Required stability meshes saved');
     for m=1:numel(a.qs)
      q=a.qs{m};k3=p.ConnectionScenarios(j).K3_kNm;if ischar(k3)||isstring(k3),k3=str2double(k3);end
      check(sprintf('%s-%s-n%d',phase,sn,q.Segments),q.Pass&&q.Segments==expectedMeshes(m)&&q.AcceptanceFactor==bp.AcceptanceFactor&&q.Connection.K2_kNm==p.ConnectionScenarios(j).K2_kNm&&q.Connection.K3_kNm==k3&&q.HarmonicRelativeError<1e-10&&covers(q,size(d.Cfg.Load.Matrix,1)),'Matching connection/mesh and complete passing sector coverage');
     end
     if phase=="final",finalMax(end+1)=z.MaxConstraintRatio;else,coarseMax(end+1)=z.MaxConstraintRatio;end
    end
   end
   check('reported-common-max-and-grid',close(max(finalMax),C.CommonMaxRatio)&&close(max(abs(finalMax-coarseMax)),C.DirectionGridMaxDifference),'Recorded maximum and same-vector grid change');
  end
 else,check('no-unqualified-upper',isinf(C.CommonMass_kg),'Unqualified candidate supplies no upper witness');end
 summary(end+1,:)={id,char(C.BlockID),char(C.FamilyID),char(C.Partition),C.Topology,C.Nseg,C.LowerBound_kg,nominalMass,C.CommonQualified,commonMass,C.SearchCalls,C.NominalValidationCalls,C.QualificationEnvelopeCalls};
end
T=cell2table(checks,'VariableNames',{'CaseID','Check','Pass','Detail'});S=cell2table(summary,'VariableNames',{'CaseID','BlockID','FamilyID','Partition','Topology','Nseg','LowerBound_kg','NominalMass_kg','CommonQualified','CommonMass_kg','SearchCalls','NominalValidationCalls','QualificationEnvelopeCalls'});F=cell2table(filelist,'VariableNames',{'Path','Bytes','SHA256'});writetable(T,fullfile(dest,'formal_mass_record_checks.csv'));writetable(S,fullfile(dest,'formal_mass_independent_summary.csv'));writetable(F,fullfile(dest,'formal_mass_audited_files.csv'));
receipt=struct('Pass',all(T.Pass),'Cases',height(S),'Checks',height(T),'FailureCount',sum(~T.Pass),'Context',ctx.SHA256,'Run',runName,'MATLAB',version,'FinishedUTC',char(datetime('now','TimeZone','UTC')),'Scope','Independent reconstruction of search budgets, section selection, sampled envelopes, complete direction qualification and mass arithmetic. Archived inputs are verified against the current package byte ledger.');computation_verify_inputs(root,inputRecords);receipt.InputFiles=inputRecords;receipt.ArchivedRecordBytesVerified=archived;receipt.OutputDirectory=dest;receipt.OriginalExecutionSourcesRevalidated=false;core_write_json(fullfile(dest,'formal_mass_record_receipt.json'),receipt);disp(receipt);if any(~T.Pass),disp(T(~T.Pass,:));end;assert(receipt.Pass);
 function check(name,pass,note),checks(end+1,:)={id,name,logical(pass),note};end
 function v=mass(ids),assert(numel(ids)==height(d.Model.Groups)&&all(ids>=1&ids<=height(d.Sections)&ids==round(ids)));v=sum(d.Model.Elements.Length_mm.*d.Sections.Area_mm2(ids(d.Model.Elements.GroupID)))*d.Cfg.Material.Density;end
 function remember(path),info=dir(path);filelist(end+1,:)={erase(path,[root filesep]),info.bytes,study_sha256(path,true)};end
end
function tf=close(a,b),tf=(isinf(a)&&isinf(b))||(isfinite(a)&&isfinite(b)&&abs(a-b)<=1e-7+1e-10*max(1,abs(b)));end
function tf=covers(q,nl)
if q.RootBoxPass,tf=true;return;end
T=q.TrialTable;tf=true;
for l=1:nl,A=T(T.Pass&T.LoadCase_0All==l,:);[~,ix]=sort(A.Left_deg);A=A(ix,:);right=0;for j=1:height(A),if A.Left_deg(j)>right+1e-10,tf=false;return;end;right=max(right,A.Right_deg(j));end;tf=tf&&right>=360-1e-10;end
end
