function [cases,pairs,progress]=analysis_search_summary(phase,fixedPhase)

P=study_paths();out=fullfile(P.Results,phase);S=readtable(fullfile(out,'search_summary.csv'),TextType='string');
C=readtable(fullfile(out,'input_cases.csv'),TextType='string');
F=readtable(fullfile(P.Results,fixedPhase,'reference_features.csv'),TextType='string');
cases=C; n=height(C);
cases.PlannedStarts=repmat(3,n,1);cases.TerminalStarts=zeros(n,1);cases.FineFeasibleStarts=zeros(n,1);
cases.BestMass_kg=nan(n,1);cases.WorstStartMass_kg=nan(n,1);cases.StartSpread=nan(n,1);
cases.CatalogueLB_kg=nan(n,1);cases.FeasibleUpperToLowerGap=nan(n,1);cases.BestJobID=strings(n,1);
cases.BestFineRatio=nan(n,1);cases.TotalSearchCalls=zeros(n,1);cases.TotalFineCalls=zeros(n,1);
cases.KnownWallSeconds=zeros(n,1);cases.CostComplete=false(n,1);cases.Status=repmat("unresolved",n,1);pr={};
for i=1:n
 t=S(S.CaseID==C.CaseID(i),:);t=t(t.Terminal==1,:);cases.TerminalStarts(i)=height(t);
 good=t(t.FineFeasible==1 & isfinite(t.Mass_kg) & t.Mass_kg>0,:);cases.FineFeasibleStarts(i)=height(good);
 cases.TotalSearchCalls(i)=sum(t.SearchCalls);cases.TotalFineCalls(i)=sum(t.FineCalls);
 cases.CostComplete(i)=height(t)==3 && all(t.CostComplete==1);cases.KnownWallSeconds(i)=sum(t.SearchSeconds+t.FineSeconds,'omitnan');
 if ~isempty(good)
  [mass,k]=min(good.Mass_kg);cases.BestMass_kg(i)=mass;cases.WorstStartMass_kg(i)=max(good.Mass_kg);
  cases.StartSpread(i)=(cases.WorstStartMass_kg(i)-mass)/mass;cases.BestJobID(i)=good.JobID(k);cases.BestFineRatio(i)=good.FineRatio(k);
  cases.Status(i)="verified-budget-best";
 end
 bf=fullfile(P.Results,fixedPhase,char(C.CaseID(i)),'fixed_result.mat');
 if isfile(bf)
  q=load(bf,'cfg','model','sections');
  if isfield(q,'model')&&~isempty(q.model)
   bound=analysis_certified_bound(q.model,q.sections,q.cfg);cases.CatalogueLB_kg(i)=bound.MassLowerBound_kg;
  end
 end
 cases.FeasibleUpperToLowerGap(i)=cases.BestMass_kg(i)/cases.CatalogueLB_kg(i)-1;
 for j=1:height(t)
  file=fullfile(out,char(t.JobID(j)),'coarse_result.mat');if ~isfile(file),continue;end
  A=load(file,'R');tr=A.R.Trace; mask=tr.ChargedCall==1;tr=tr(mask,:);
  if isempty(tr),continue;end
  B=max(tr.SolverCallIndex);last=max(1,B-10);z=find(tr.SolverCallIndex<=last,1,'last');
  early=tr.BestFeasibleMass_kg(z);final=A.R.BestFeasibleMass_kg;gain=(early-final)/early;
  if ~isfinite(early)||~isfinite(final),gain=NaN;end
  a=tr.Accepted==1 & isfinite(tr.Mass_kg);lastAccept=NaN;if any(a),lastAccept=max(tr.SolverCallIndex(a));end
  pr{end+1}=table(t.JobID(j),B,gain,lastAccept,max(tr.Sweep),string(A.R.TerminationReason), ...
   'VariableNames',{'JobID','Calls','LastTenCallGain','LastAcceptedCall','MaxSweepVisited','Termination'});
 end
end
if isempty(pr),progress=table();else,progress=vertcat(pr{:});end
p={};fam=unique(C.FamilyID,'stable');
for i=1:numel(fam)
 t=cases(cases.FamilyID==fam(i),:);
 for a=1:height(t)-1
  for b=a+1:height(t)
   ma=t.BestMass_kg(a);mb=t.BestMass_kg(b);margin=2*(ma-mb)/(ma+mb);
   rangeSign=NaN;certificate=0;
   if isfinite(ma)&&isfinite(mb)
    if t.WorstStartMass_kg(a)<mb,rangeSign=-1;elseif t.WorstStartMass_kg(b)<ma,rangeSign=1;else,rangeSign=0;end
   end

   if isfinite(ma)&&ma<t.CatalogueLB_kg(b)*(1-1e-10),certificate=-1;end
   if isfinite(mb)&&mb<t.CatalogueLB_kg(a)*(1-1e-10),certificate=1;end
   screening=max(.01,5*max(t.StartSpread([a b])));
   p{end+1}=table(fam(i),t.Topology(a),t.Topology(b),ma,mb,margin,rangeSign,certificate,screening, ...
    'VariableNames',{'FamilyID','TopologyA','TopologyB','MassA_kg','MassB_kg','SignedMargin','ObservedStartRangeSign','CatalogueCertificateSign','ExploratoryScreeningMargin'});
  end
 end
end
if isempty(p),pairs=table();else,pairs=vertcat(p{:});end
writetable(cases,fullfile(out,'case_comparison.csv'));writetable(pairs,fullfile(out,'pair_comparison.csv'));writetable(progress,fullfile(out,'search_progress.csv'));
end
