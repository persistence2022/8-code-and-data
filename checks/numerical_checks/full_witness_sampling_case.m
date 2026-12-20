function T=full_witness_sampling_case(stageRoot,caseID,out,context,sourceRun)
maxNumCompThreads(4);core_mass_init(stageRoot);
if nargin<5||isempty(sourceRun),sourceRun=computation_archive(stageRoot,'mass');end
caseID=char(caseID);folder=fullfile(out,caseID);assert(~isfolder(folder),'study:ExistingFixedWitness','Do not overwrite an existing fixed-witness result.');mkdir(folder);
diary(fullfile(folder,'execution.log'));guard=onCleanup(@()diary('off'));
p=jsondecode(fileread(fullfile(stageRoot,'protocol','formal_mass_initial.json')));a=load(fullfile(stageRoot,'inputs','mass',[caseID '.mat']));cfg0=core_portable_config(a.caseData);cfg0.Analysis.AngleStepDeg=.5;
old=fullfile(sourceRun,caseID);inputRecords=computation_inputs(stageRoot,{old,fullfile(stageRoot,'inputs','mass',[caseID '.mat'])},false);b=load(fullfile(old,'completed.mat'),'C');assert(b.C.CommonQualified);ids=b.C.CommonIDs;
cfg=cfg0;cfg.Fatigue.FibreAngles_deg=0:7.5:352.5;cfg.Fatigue.SpatialFractions=0:.125:1;
testcfg=cfg;testcfg.Fatigue=cfg0.Fatigue;assert(isequaln(testcfg,cfg0));
rows={};started=tic;
for j=1:3
 c=p.ConnectionScenarios(j);k3=c.K3_kNm;if ischar(k3)||isstring(k3),k3=str2double(k3);end;conn=struct('Mode','physical','K2_kNm',c.K2_kNm,'K3_kNm',k3);
 prev=dir(fullfile(old,['final_*_' char(c.Name) '.mat']));assert(numel(prev)==1);oldpath=fullfile(prev.folder,prev.name);baseline=load(oldpath,'z','qs','ids');
 assert(isequal(ids,baseline.ids)&&numel(baseline.qs)==2&&all(cellfun(@(q)q.Pass,baseline.qs)));
 assert(isequal(cellfun(@(q)q.Segments,baseline.qs(:))',[4 8]));
 o=beam_default_options();o.Segments=1;o.SecondOrder=false;o.AngleStep=.5;o.ComputeFatigue=true;
 E0=prepare_prepare_design(cfg0,ids,o,conn);E=prepare_prepare_design(cfg,ids,o,conn);E.CaseID=caseID;
 feSame=isequaln(E.Model,E0.Model)&&isequaln(E.Sections,E0.Sections)&&isequaln(E.Springs,E0.Springs)&&isequaln(E.OriginalIDs,E0.OriginalIDs);assert(feSame);
 timer=tic;z=study_connection_envelope(E,'full');elapsed=toc(timer);mass=lt_compute_mass(a.caseData.Model,a.caseData.Sections,ids,cfg.Material);z.Mass_kg=mass;
 pass=z.MaxConstraintRatio<=1+1e-6;oldpass=baseline.z.MaxConstraintRatio<=1+1e-6;assert(oldpass);
 delta=z.Fatigue.MemberTotalDamage-baseline.z.Fatigue.MemberTotalDamage;assert(all(delta>=-1e-12*max(1,abs(baseline.z.Fatigue.MemberTotalDamage))));[maxDelta,em]=max(delta);
 md=mass-b.C.CommonMass_kg;assert(abs(md)<=1e-9*max(1,mass));
 rows(end+1,:)={caseID,string(c.Name),mass,b.C.CommonMass_kg,md,z.MaxConstraintRatio,baseline.z.MaxConstraintRatio,pass,pass~=oldpass,...
  z.MaxFatigueDamage,baseline.z.MaxFatigueDamage,z.MaxFatigueDamage-baseline.z.MaxFatigueDamage,maxDelta,em,feSame,true,true,elapsed};
 provenance=struct('Context',context,'FreshEnvelope',true,'InheritedStability',true,'InheritedFinalRelativePath',erase(oldpath,[stageRoot filesep]),'InheritedFinalSHA256',core_file_hash(oldpath),'ExactSameIDs',true,'FEPreparationUnaffectedBySampling',feSame,'NewBoxCalls',0,'NewSearchCalls',0);
 z=core_compact_envelope(z);save(fullfile(folder,[char(c.Name) '.mat']),'z','ids','cfg','conn','provenance','-v7.3');
 fprintf('FRESH %s %s ratio %.12g accepted %d damage %.12g previous %.12g seconds %.2f\n',caseID,c.Name,z.MaxConstraintRatio,pass,z.MaxFatigueDamage,baseline.z.MaxFatigueDamage,elapsed);
 if ~pass,fprintf(2,'QUALIFICATION CHANGE: %s %s rejected; NO REPAIR.\n',caseID,c.Name);end
 clear E E0 z baseline;
end
T=cell2table(rows,'VariableNames',{'CaseID','Scenario','Mass_kg','InheritedMass_kg','MassDifference_kg','MaxConstraintRatio','InheritedMaxConstraintRatio','EnvelopeAccepted','AcceptanceChanged','MaxFatigueDamage','InheritedMaxFatigueDamage','GlobalDamageIncrease','MaximumMemberDamageIncrease','MaxIncreaseMember','FEPreparationIdentity','InheritedN4Pass','InheritedN8Pass','EnvelopeSeconds'});
computation_verify_inputs(stageRoot,inputRecords);
writetable(T,fullfile(folder,'scenario_results.csv'));core_writejson(fullfile(folder,'witness_inputs.json'),struct('SourceRun',sourceRun,'Files',inputRecords));core_writejson(fullfile(folder,'completed.json'),struct('CaseID',caseID,'Context',context,'FreshEnvelopes',3,'AllThreeAccepted',all(T.EnvelopeAccepted),'AcceptanceChanges',sum(T.AcceptanceChanged),'ElapsedSeconds',toc(started),'FinishedUTC',char(datetime('now','TimeZone','UTC'))));
end
