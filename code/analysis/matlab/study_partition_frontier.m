function receipt=study_partition_frontier(stage,prior,witnessRun)
if nargin<1,stage=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));end
stage=char(java.io.File(stage).getCanonicalPath());addpath(fullfile(stage,'code','mass'));core_mass_init(stage);
assert(nargin>=2&&isfolder(prior),'Reproduction:FollowupRequired','Supply the followup directory from the current direction campaign.');
if nargin<3||isempty(witnessRun),witnessRun=computation_archive(stage,'mass');end
prot=jsondecode(fileread(fullfile(stage,'protocol','partition_frontier_current.json')));
inputRecords=computation_direction_inputs(stage,witnessRun,{prior});
out=fullfile(stage,'results','directional',['frontier_' char(datetime('now','TimeZone','UTC','Format','yyyyMMdd_HHmmss'))]);assert(~isfolder(out));mkdir(out);core_writejson(fullfile(out,'protocol_used.json'),prot);rows={};tAll=tic;
for topology=[1 4]
 id=sprintf('D01_N06_T%d',topology);cf=fullfile(witnessRun,id,'completed.json');c=jsondecode(fileread(cf));a=load(fullfile(stage,'inputs','mass',[id '.mat']));cfg=core_portable_config(a.caseData);
 for k2=[2500 25000]
  o=beam_default_options();o.Segments=4;o.SecondOrder=false;o.ComputeFatigue=false;E=prepare_prepare_design(cfg,c.CommonIDs,o,struct('Mode','physical','K2_kNm',k2,'K3_kNm',k2));E.CaseID=id;H=core_prestress_harmonics(E);
  base=fullfile(prior,sprintf('%s_k%d_comparison_mode.mat',id,k2));old=load(base,'r','H');assert(strcmp(H.ModelIdentity,old.H.ModelIdentity));assert(isequaln(H.A_N,old.H.A_N)&&isequaln(H.B_N,old.H.B_N)&&isequaln(H.C_N,old.H.C_N),'Reproduction:ReferenceFieldChanged','Fresh reference force harmonics must agree.');
  for beta=prot.RelativeFactorMultipliers(:).'
   p=struct('AcceptanceFactor',beta*old.r.StableLowerFactor,'AngleSectorWidths_deg',prot.AngleSectorWidths_deg(:).');t=tic;Q=core_continuous_stability(E,H,p);sec=toc(t);
   T=Q.TrialTable;coverage=zeros(16,1);for l=1:16,q=T(T.LoadCase_0All==l & T.Pass,:);[~,ix]=sort(q.Left_deg);q=q(ix,:);assert(all(q.Left_deg(2:end)>=q.Right_deg(1:end-1)-1e-9));coverage(l)=sum(q.Right_deg-q.Left_deg);end
   if Q.RootBoxPass,coverage(:)=360;end;assert(Q.Pass==all(abs(coverage-360)<1e-9));
   tag=sprintf('%s_k%d_beta%03d',id,k2,round(100*beta));save(fullfile(out,[tag '.mat']),'Q','H','p','coverage','sec','-v7');writetable(T,fullfile(out,[tag '_trials.csv']));
   rows(end+1,:)={id,topology,k2,k2,beta,p.AcceptanceFactor,Q.RootBoxPass,Q.Pass,Q.Trials,sum(~T.Pass & T.Level==1),max(T.Level),Q.UnresolvedLeafSectors,min(coverage),sec,core_file_hash(base)};
   U=cell2table(rows,'VariableNames',{'CaseID','Topology','K2_kNm_rad','K3_kNm_rad','FactorRelativeToFreshN4Box','AcceptanceFactor','RootBoxPass','AdaptivePass','Trials','FailingFullCircleLoadRows','DeepestLevel','UnresolvedLeaves','MinimumCoveredAngle_deg','QualificationSeconds','ReferenceModeSHA256'});writetable(U,fullfile(out,'summary.csv'));
   fprintf('%s: adaptive=%d failingFullRows=%d level=%d trials=%d\n',tag,Q.Pass,sum(~T.Pass&T.Level==1),max(T.Level),Q.Trials);
  end
 end
end
receipt=struct('ExecutionComplete',true,'MATLAB',version,'FreshHarmonicConstructions',4,'FreshQualificationCases',height(U),'ElapsedSeconds',toc(tAll),'RunRelative',erase(out,[stage filesep]),'PriorReference',prior,'ProtocolSHA256',core_file_hash(fullfile(stage,'protocol','partition_frontier_current.json')));computation_verify_inputs(stage,inputRecords);receipt.InputFiles=inputRecords;receipt.WitnessRun=witnessRun;core_writejson(fullfile(out,'execution_receipt.json'),receipt);core_writejson(fullfile(stage,'results','directional','frontier_current.json'),receipt);
end
