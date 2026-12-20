function receipt=benchmark_fatigue_envelopes(stageRoot)
addpath(fullfile(stageRoot,'code','mass'));core_mass_init(stageRoot);
v=fullfile(stageRoot,'checks','numerical_checks');a=jsondecode(fileread(fullfile(v,'envelope_equivalence_receipt.json')));assert(a.Pass&&a.States==12);
out=fullfile(stageRoot,'results','mass_sampling','fatigue_partition');if ~isfolder(out),mkdir(out);end
assert(~isfile(fullfile(out,'timing_receipt.json')),'study:TimingAlreadyExists','Preserve the completed timing result; use a new explicit version.');
diary(fullfile(out,'execution.log'));guard=onCleanup(@()diary('off'));
ptr=jsondecode(fileread(fullfile(stageRoot,'results','mass','current_run.json')));run=fullfile(stageRoot,'results','mass',['formal_' ptr.Context(1:16)]);
cases={'D01_N06_T1','D01_N06_T4'};rows={};summaries={};
for ci=1:2
 id=cases{ci};a=load(fullfile(stageRoot,'inputs','mass',[id '.mat']));b=load(fullfile(run,id,'completed.mat'),'C');cfg=core_portable_config(a.caseData);cfg.Analysis.AngleStepDeg=1;
 opt=beam_default_options();opt.Segments=1;opt.SecondOrder=false;opt.AngleStep=1;opt.ComputeFatigue=true;
 E=prepare_prepare_design(cfg,b.C.NominalIDs,opt,struct('Mode','physical','K2_kNm',2500,'K3_kNm',2500));E.CaseID=id;
 z=core_connection_envelope(E,'full');reference=z.MaxConstraintRatio;clear z;
 z=study_connection_envelope(E,'full');assert(abs(z.MaxConstraintRatio-reference)<=1e-9*max(1,abs(reference)));clear z;
 elapsed=zeros(3,2);
 for rep=1:3
  order=[1 2];if mod(rep,2)==0,order=[2 1];end
  for position=1:2
   variant=order(position);clear z;t=tic;
   if variant==1,z=core_connection_envelope(E,'full');label='reference';else,z=study_connection_envelope(E,'full');label='exact-partition';end
   elapsed(rep,variant)=toc(t);pass=abs(z.MaxConstraintRatio-reference)<=1e-9*max(1,abs(reference));assert(pass);
   rows(end+1,:)={id,rep,position,label,elapsed(rep,variant),z.MaxConstraintRatio,z.MaxFatigueDamage,pass};
   fprintf('%s rep%d %s %.6fs ratio%.15g\n',id,rep,label,elapsed(rep,variant),z.MaxConstraintRatio);
  end
 end
 summaries(end+1,:)={id,median(elapsed(:,1)),median(elapsed(:,2)),median(elapsed(:,1))/median(elapsed(:,2)),100*(1-median(elapsed(:,2))/median(elapsed(:,1)))};
end
T=cell2table(rows,'VariableNames',{'CaseID','Repetition','OrderInPair','Implementation','Seconds','MaxConstraintRatio','MaxFatigueDamage','Pass'});writetable(T,fullfile(out,'paired_timings.csv'));
S=cell2table(summaries,'VariableNames',{'CaseID','OriginalMedianSeconds','NewMedianSeconds','MedianSpeedup','MedianTimeReduction_pct'});writetable(S,fullfile(out,'timing_summary.csv'));disp(S);
sources=struct('Path',{},'SHA256',{});for name={'study_connection_envelope','study_fatigue_envelope','study_fatigue_damage_transfers','study_fatigue_damage_range_only','core_connection_envelope'}
 f=fullfile(stageRoot,'code','mass',[name{1} '.m']);sources(end+1)=struct('Path',erase(f,[stageRoot filesep]),'SHA256',core_file_hash(f));
end
receipt=struct('Pass',all(T.Pass),'TimedCalls',height(T),'PairedRepetitionsPerCase',3,'Cases',2,'MATLAB',version,'Threads',maxNumCompThreads,'SourceFiles',sources,'ProtocolSHA256',core_file_hash(fullfile(v,'fatigue_partition_addendum.json')),'AllEnvelopesFresh',true,'ResultCacheUsed',false,'MarkovInputCache','Both implementations warmed; original hash-on-read policy retained.','Scope','Runtime measurements include fresh FE assembly, ULS and fatigue. Model preparation is excluded equally from both implementations.','FinishedUTC',char(datetime('now','TimeZone','UTC')));
core_writejson(fullfile(out,'timing_receipt.json'),receipt);disp(receipt);
end
