function extended_search(root,out,batch)
if ~isfolder(out),mkdir(out);end
old=path;restore=onCleanup(@()path(old));
addpath(fullfile(root,'code','mass'),fullfile(root,'code','mechanics'),fullfile(root,'code','analysis','matlab'));
core_mass_init(root);maxNumCompThreads(2);
ts=tic;
ids={'D04_N03_T1','D04_N03_T4','V03_N04_T1','V03_N04_T4'};
for i=batch(:)'
 id=ids{i};u=load(fullfile(root,'inputs','mass',[id '.mat']),'caseData');cfg=core_portable_config(u.caseData);
 assert(cfg.Analysis.AngleStepDeg==10);
 for order=1:2
  op=struct('BudgetCalls',128,'StartType','commonRoleSmall','Resume',false,'Verbose',true);
  if order==1,R=core_budget_search(cfg,op);tag='forward';else,R=reverse_search(cfg,op);tag='reverse';end
  assert(R.HasFeasible && R.Budget.FailedCalls==0)
  name=[id '_' tag];writetable(R.Trace,fullfile(out,[name '.csv']));
  fprintf('%s calls=%d best=%.9g runtime %.1f\n',name,R.Budget.UsedCalls,R.BestFeasibleMass_kg,toc(ts));
 end
end
end
