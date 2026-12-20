function r=study_directional_mesh_check(stage,prior,witnessRun)
if nargin<1,stage=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));end
stage=char(java.io.File(stage).getCanonicalPath());addpath(fullfile(stage,'code','mass'));core_mass_init(stage);
assert(nargin>=2&&isfolder(prior),'Reproduction:FrontierRequired','Supply the frontier directory from the current direction campaign.');
if nargin<3||isempty(witnessRun),witnessRun=computation_archive(stage,'mass');end
inputRecords=computation_direction_inputs(stage,witnessRun,{prior});
out=fullfile(stage,'results','directional',['mesh_' char(java.util.UUID.randomUUID)]);mkdir(out);
selection=struct('Rule','Post-frontier positive and unresolved examples: X3 k=2500 beta1.5 and Lambda k=25000 beta1.25. Fixed alpha values from n4, n8 fresh recomputation. Report both classifications.', 'Pairs',[1 2500 1.5;4 25000 1.25]);core_writejson(fullfile(out,'selection_before_execution.json'),selection);
rows={};
for j=1:2
 topo=selection.Pairs(j,1);k=selection.Pairs(j,2);beta=selection.Pairs(j,3);id=sprintf('D01_N06_T%d',topo);base=fullfile(prior,sprintf('%s_k%d_beta%03d.mat',id,k,round(100*beta)));old=load(base,'p','Q');
 c=jsondecode(fileread(fullfile(witnessRun,id,'completed.json')));a=load(fullfile(stage,'inputs','mass',[id '.mat']));cfg=core_portable_config(a.caseData);o=beam_default_options();o.Segments=8;o.SecondOrder=false;o.ComputeFatigue=false;E=prepare_prepare_design(cfg,c.CommonIDs,o,struct('Mode','physical','K2_kNm',k,'K3_kNm',k));E.CaseID=id;
 t=tic;H=core_prestress_harmonics(E);Q=core_continuous_stability(E,H,old.p);sec=toc(t);T=Q.TrialTable;coverage=zeros(16,1);for lc=1:16,q=T(T.LoadCase_0All==lc&T.Pass,:);[~,ix]=sort(q.Left_deg);q=q(ix,:);assert(all(q.Left_deg(2:end)>=q.Right_deg(1:end-1)-1e-9));coverage(lc)=sum(q.Right_deg-q.Left_deg);end;assert(Q.Pass==all(abs(coverage-360)<1e-9));
 save(fullfile(out,[id '.mat']),'Q','H','old','sec','coverage','-v7');writetable(T,fullfile(out,[id '_trials.csv']));rows(end+1,:)={id,k,old.p.AcceptanceFactor,old.Q.Pass,Q.Pass,old.Q.Trials,Q.Trials,min(coverage),H.MaximumRelativeReconstructionError,sec,core_file_hash(base)};
end
T=cell2table(rows,'VariableNames',{'CaseID','K2EqualsK3_kNm_rad','AcceptanceFactor','N4Pass','N8Pass','N4Trials','N8Trials','MinimumCoveredAngle_deg','HarmonicRelativeError','Seconds','N4SourceSHA256'});writetable(T,fullfile(out,'summary.csv'));r=struct('ExecutionComplete',true,'FreshN8Cases',2,'MATLAB',version,'ClassificationChanges',nnz(T.N4Pass~=T.N8Pass));computation_verify_inputs(stage,inputRecords);r.InputFiles=inputRecords;r.RunRelative=erase(out,[stage filesep]);r.PriorReference=prior;r.WitnessRun=witnessRun;core_writejson(fullfile(out,'execution_receipt.json'),r);disp(T);
end
