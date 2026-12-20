function receipt=profile_mass_envelope(stageRoot)

addpath(fullfile(stageRoot,'code','mass'),fullfile(stageRoot,'code','mechanics'));
core_mass_init(stageRoot);out=fullfile(stageRoot,'checks','numerical_checks');
if ~isfolder(out),mkdir(out);end
assert(isfile(fullfile(out,'protocol_current.json')));
diary(fullfile(out,'profile_execution.log'));guard=onCleanup(@()diary('off'));
ptr=jsondecode(fileread(fullfile(stageRoot,'results','mass','current_run.json')));
run=fullfile(stageRoot,'results','mass',['formal_' ptr.Context(1:16)]);
id='D01_N06_T1';a=load(fullfile(stageRoot,'inputs','mass',[id '.mat']));
b=load(fullfile(run,id,'completed.mat'),'C');cfg=core_portable_config(a.caseData);cfg.Analysis.AngleStepDeg=1;
opt=beam_default_options();opt.Segments=1;opt.SecondOrder=false;opt.AngleStep=1;opt.ComputeFatigue=true;
E=prepare_prepare_design(cfg,b.C.NominalIDs,opt,struct('Mode','physical','K2_kNm',2500,'K3_kNm',2500));E.CaseID=id;
profile clear;profile on;
t=tic;z=core_connection_envelope(E,'full');elapsed=toc(t);
profile off;p=profile('info');save(fullfile(out,'profile_baseline.mat'),'p','z','E','elapsed','-v7.3');
F=p.FunctionTable;rows=cell(numel(F),4);
for j=1:numel(F),rows(j,:)={F(j).FunctionName,F(j).FileName,F(j).NumCalls,F(j).TotalTime};end
T=cell2table(rows,'VariableNames',{'Function','File','Calls','TotalSeconds'});T=sortrows(T,'TotalSeconds','descend');writetable(T,fullfile(out,'profile_functions.csv'));disp(T(1:min(30,height(T)),:));
receipt=struct('Pass',true,'CaseID',id,'Connection_kNm',[2500 2500],'AngleStep_deg',1,'FreshEnvelope',true,'InheritedResultCacheUsed',false,'MaxConstraintRatio',z.MaxConstraintRatio,'ElapsedWithProfiler',elapsed,'MATLAB',version,'Threads',maxNumCompThreads,'ProtocolSHA256',core_file_hash(fullfile(out,'protocol_current.json')),'FinishedUTC',char(datetime('now','TimeZone','UTC')),'Scope','Post hoc implementation profile; timings include profiler overhead and are not speedup evidence.');
core_writejson(fullfile(out,'profile_receipt.json'),receipt);disp(receipt);
end
