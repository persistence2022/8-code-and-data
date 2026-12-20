function T=tolerance_sensitivity(root,out)
if ~isfolder(out),mkdir(out);end
vendor=core_setup_paths(root);
src=fullfile(root,'inputs','inherited_prediction','results','confirmatory_initial');
C=readtable(fullfile(src,'case_comparison.csv'),'TextType','string');
P=readtable(fullfile(src,'search_summary.csv'),'TextType','string');
assert(height(C)==80&&height(P)==240);
strict=1e-6;nominal=1e-4;
affected=C(C.BestFineRatio>1+strict&C.BestFineRatio<=1+nominal,:);
assert(height(affected)>0);rows=cell(height(affected)*3,1);m=0;
for i=1:height(affected)
 id=char(affected.CaseID(i));A=load(fullfile(vendor,'research','data','derived','selected_designs',[id '.mat']),'caseRow','sectionIDs');
 cfg=study_case_config(A.caseRow,5);cfgFine=study_case_config(A.caseRow,1);
 assert(cfg.Optimization.GrowTolerance==nominal);
 model=lt_build_model(cfgFine);sections=lt_section_library(cfgFine);names=["commonRoleSmall","commonRoleMid","commonRoleLarge"];
 for k=1:numel(names)
  opt=struct('BudgetCalls',192,'StartType',char(names(k)),'EvaluationMode','screened','Resume',false);
  R=study_budget_search(cfg,opt);assert(R.HasFeasible);
  ids=R.BestFeasible.SectionIDs(:);
  mass=lt_compute_mass(model,sections,ids,cfgFine.Material);e=lt_analyze_envelope(model,sections,ids,cfgFine,'full');
  a=lt_envelope_feasible(e,cfgFine);
  alt=cfgFine;alt.Optimization.GrowTolerance=strict;
  b=lt_envelope_feasible(e,alt);
  ref=P(P.CaseID==string(id)&P.StartType==names(k),:);
  assert(height(ref)==1 && R.Budget.UsedCalls==ref.SearchCalls);
  assert(abs(mass-ref.Mass_kg)<1e-9*max(1,mass)&&abs(e.MaxConstraintRatio-ref.FineRatio)<1e-8);
  if names(k)=="commonRoleSmall"&&height(affected)==1
   assert(isequal(ids,A.sectionIDs(:)));
  end
  m=m+1;rows{m}=table(string(id),names(k),double(R.Budget.UsedCalls),mass,e.MaxConstraintRatio, ...
   string(e.GoverningConstraint.Name),a,b,strjoin(string(ids'),' '), ...
   'VariableNames',{'CaseID','Start','Evaluations','Mass_kg','MaxResponse','Governing','OriginalPass','TightPass','Sections'});
  fprintf('%s %s %.10f %.12f %d %d\n',id,names(k),mass,e.MaxConstraintRatio,a,b);
 end
end
T=vertcat(rows{:});writetable(T,fullfile(out,'tolerance_designs.csv'));
end

