function reference_validate_fatigue_reuse()

here=fileparts(mfilename('fullpath'));stage=fileparts(fileparts(here));
s3=fullfile(stage,'vendor','reference_engine');
src=fullfile(stage,'vendor','reference_engine','vendor','LatticeTowerMechanics','src');
addpath(src,'-begin');out=fullfile(stage,'results','performance');
if ~isfolder(out),mkdir(out);end
previous=maxNumCompThreads(2);cleanup=onCleanup(@()maxNumCompThreads(previous));
diary(fullfile(out,'validation.log'));clear reference_analyze_envelope_reuse;
cases=["C001_T1_commonRoleSmall","C005_T4_commonRoleSmall"];
states=[1 1;0 1;1 0;0 0];rows=table();fields=table();misses=table();
for c=1:numel(cases)
 path=fullfile(s3,'results','fresh_confirmation',cases(c),'fine_design.mat');
 D=load(path,'cfgFine','sectionIDs');cfg=D.cfgFine;cfg.Analysis.AngleStepDeg=1;
 model=lt_build_model(cfg);sections=lt_section_library(cfg);
 clear reference_analyze_envelope_reuse;

 rng(20260915,'twister');t=tic;B=lt_analyze_envelope(model,sections,D.sectionIDs,cfg,'full');wb=toc(t);
 rng(20260915,'twister');t=tic;[E,A]=reference_analyze_envelope_reuse(model,sections,D.sectionIDs,cfg,'full');wm=toc(t);
 assert(isequaln(B,E),'Response:WarmupMismatch','All output fields must match on a cache miss.');
 assert(~A.CacheHit&&strcmp(A.Reason,'empty-cache'));
 misses=[misses;table(cases(c),wb,wm,A.KeySeconds,A.FatigueSeconds,'VariableNames', ...
  {'Case','BaselineWarmupSeconds','CacheMissWarmupSeconds','KeySeconds','FatigueSeconds'})];
 fprintf('%s warmup baseline %.4fs / cache miss %.4fs: all fields exact\n',cases(c),wb,wm);
 for r=1:3
  for s=1:4
   q=cfg;q.Load.GravityAxialScale=states(s,1);q.Load.GravityTransverseScale=states(s,2);
   if mod(r+s,2)==0,order=["baseline","reuse"];else,order=["reuse","baseline"];end
   elapsed=zeros(1,2);
   for k=1:2
    rng(20260915,'twister');t=tic;
    if order(k)=="baseline",B=lt_analyze_envelope(model,sections,D.sectionIDs,q,'full');elapsed(1)=toc(t);
    else,[E,A]=reference_analyze_envelope_reuse(model,sections,D.sectionIDs,q,'full');elapsed(2)=toc(t);end
   end
   same=isequaln(B,E);assert(same,'Response:ReturnedFieldMismatch','Complete returned envelope mismatch.');
   assert(A.CacheHit,'Response:UnexpectedMiss','Only gravity scales changed.');
   rows=[rows;table(cases(c),r,s,states(s,1),states(s,2),strjoin(order,'-then-'),elapsed(1),elapsed(2), ...
    elapsed(1)/elapsed(2),A.KeySeconds,same,E.MaxConstraintRatio,E.MaxFatigueDamage,E.MaximumEquilibriumResidual, ...
    'VariableNames',{'Case','Repeat','State','AxialScale','TransverseScale','Order','BaselineSeconds','ReuseSeconds', ...
    'Speedup','KeySeconds','AllFieldsIsequaln','Ratio','FatigueDamage','EquilibriumResidual'})];
   if r==1
    names=fieldnames(B);
    for f=1:numel(names)
     fieldName=string(names{f});value=B.(names{f});
     fields=[fields;table(cases(c),s,fieldName,string(class(value)),numel(value),isequaln(value,E.(names{f})), ...
      'VariableNames',{'Case','State','Field','Class','Numel','Isequaln'})];
    end
   end
   fprintf('%s r%d state%d baseline %.4fs / reuse %.4fs = %.3fx; exact=%d\n',cases(c),r,s,elapsed(1),elapsed(2),elapsed(1)/elapsed(2),same);
   writetable(rows,fullfile(out,'reuse_paired_timings.csv'));
  end
 end
end
writetable(fields,fullfile(out,'reuse_all_fields.csv'));writetable(misses,fullfile(out,'reuse_warmups.csv'));


save(fullfile(out,'reuse_last_pair.mat'),'B','E','A','cfg','cases','states','-v7.3');
context=struct('Version',version,'Computer',computer,'Threads',maxNumCompThreads, ...
 'AngleStepDeg',1,'Repeats',3,'Interleaving','r+s even baseline first, odd reuse first', ...
 'RNG','twister 20260915 reset before every call to control condest', ...
 'Hardware','Intel Core i9-14900KF, 24 cores / 32 logical processors', ...
 'AllFieldsExact',all(rows.AllFieldsIsequaln),'ComparisonRows',height(rows), ...
 'FieldChecks',height(fields),'SourceFileSHA256',A.SourceFileSHA256,'MarkovSHA256',A.MarkovSHA256);
fid=fopen(fullfile(out,'reuse_context.json'),'w');fprintf(fid,'%s',jsonencode(context,PrettyPrint=true));fclose(fid);
fprintf('PASS %d paired comparisons; %d top-level full-payload field checks\n',height(rows),height(fields));
diary off;
end
