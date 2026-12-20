function receipt=audit_full_witness_sampling(stageRoot,source,out)

addpath(fullfile(stageRoot,'code','mass'),fullfile(stageRoot,'code','mechanics'));stageRoot=core_mass_init(stageRoot);
if nargin<2||isempty(source),source=fullfile(stageRoot,'results','mass_sampling','full_witness_sampling');end
if nargin<3||isempty(out),out=fullfile(stageRoot,'results','fatigue_record_audit',char(java.util.UUID.randomUUID));end
if ~isfolder(out),mkdir(out);end
archived=strcmp(source,fullfile(stageRoot,'results','mass_sampling','full_witness_sampling'));inputRecords=computation_inputs(stageRoot,{source},archived);
if archived
    sel=jsondecode(fileread(fullfile(stageRoot,'inputs','archive_selection.json')));
    r=struct('Context',sel.RefinementContext);
elseif isfile(fullfile(source,'execution_receipt.json'))
    r=jsondecode(fileread(fullfile(source,'execution_receipt.json')));
else
    r=jsondecode(fileread(fullfile(source,'receipt.json')));
end
T=readtable(fullfile(source,'scenario_results.csv'),'TextType','string');migratedHashes=0;
assert(height(T)==144);checks=0;rows={};globalIncrease=[];memberRelative=[];caseIDs=unique(T.CaseID,'stable');
for i=1:numel(caseIDs)
 id=caseIDs(i);inputs=load(fullfile(stageRoot,'inputs','mass',[char(id) '.mat']));ct=T(T.CaseID==id,:);assert(height(ct)==3);common=[];
 for j=1:3
  q=ct(j,:);path=fullfile(source,char(id),[char(q.Scenario) '.mat']);a=load(path);b=load(fullfile(stageRoot,a.provenance.InheritedFinalRelativePath));
  if isempty(common),common=a.ids;end
  assert(isequal(common,a.ids)&&isequal(a.ids,b.ids));checks=checks+1;
  assert(isequal(a.cfg.Fatigue.FibreAngles_deg(:),(0:7.5:352.5)')&&isequal(a.cfg.Fatigue.SpatialFractions(:),(0:.125:1)')&&a.cfg.Analysis.AngleStepDeg==.5);checks=checks+1;
  assert(abs(a.z.MaxConstraintRatio-q.MaxConstraintRatio)<=1e-12&&abs(a.z.MaxFatigueDamage-q.MaxFatigueDamage)<=1e-12);checks=checks+1;
  mass=sum(inputs.caseData.Sections.Area_mm2(a.ids(inputs.caseData.Model.Elements.GroupID)).*inputs.caseData.Model.Elements.Length_mm)*a.cfg.Material.Density;
  assert(abs(mass-q.Mass_kg)<=1e-10*max(1,mass));checks=checks+1;
  assert(all(cellfun(@(x)x.Pass,b.qs))&&numel(b.qs)==2&&a.provenance.InheritedStability&&a.provenance.NewBoxCalls==0);checks=checks+1;
  inherited=fullfile(stageRoot,a.provenance.InheritedFinalRelativePath);currentSHA=core_file_hash(inherited);
  if ~strcmp(currentSHA,a.provenance.InheritedFinalSHA256),assert(archived,'Reproduction:InheritedBytesChanged','Fresh inherited input differs from its recorded digest.');computation_inputs(stageRoot,{inherited},true);migratedHashes=migratedHashes+1;end;checks=checks+1;
  delta=a.z.Fatigue.MemberTotalDamage-b.z.Fatigue.MemberTotalDamage;[md,e]=max(delta);assert(abs(md-q.MaximumMemberDamageIncrease)<=1e-12&&e==q.MaxIncreaseMember);checks=checks+1;
  pass=a.z.MaxConstraintRatio<=1+1e-6;assert(pass==q.EnvelopeAccepted);checks=checks+1;
  positive=delta>1e-12;bd=b.z.Fatigue.MemberTotalDamage;valid=bd>1e-12;rel=zeros(size(delta));rel(valid)=delta(valid)./bd(valid);maxrel=max(rel(valid));if isempty(maxrel),maxrel=NaN;end
  gd=a.z.MaxFatigueDamage-b.z.MaxFatigueDamage;globalIncrease(end+1)=gd;memberRelative(end+1)=maxrel;
  rows(end+1,:)={char(id),char(q.Scenario),numel(delta),sum(positive),md,e,bd(e),a.z.Fatigue.MemberTotalDamage(e),maxrel,gd,pass,string(core_file_hash(path))};
 end
end
A=cell2table(rows,'VariableNames',{'CaseID','Scenario','Members','MembersDeltaAbove1eMinus12','MaximumMemberDamageIncrease','MaxIncreaseMember','BaselineDamageAtMaxIncrease','RefinedDamageAtMaxIncrease','MaximumRelativeMemberIncreaseWhereBaselineAbove1eMinus12','GlobalDamageIncrease','EnvelopeAccepted','ResultMATSHA256'});
writetable(A,fullfile(out,'independent_record_audit.csv'));
receipt=struct('Pass',true,'Cases',numel(caseIDs),'Scenarios',height(T),'FieldChecks',checks,'FreshFECalls',0,'SourceContext',r.Context,'AcceptedScenarios',sum(A.EnvelopeAccepted),'MaximumGlobalIncrease',max(globalIncrease),'MaximumRelativeMemberIncreaseForBaselineAbove1eMinus12',max(memberRelative),'Scope','Independent reconstruction of identity, grid, mass, inherited boxes, damage and qualification from saved records. The numerical display threshold is 1e-12.','FinishedUTC',char(datetime('now','TimeZone','UTC')));
computation_verify_inputs(stageRoot,inputRecords);receipt.ArchivedInput=archived;receipt.TextMigratedNativeHashes=migratedHashes;receipt.InputFiles=inputRecords;receipt.OutputDirectory=out;core_writejson(fullfile(out,'independent_record_audit_receipt.json'),receipt);disp(receipt);
end
