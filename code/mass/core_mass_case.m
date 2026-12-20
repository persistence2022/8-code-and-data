function C=core_mass_case(stageRoot,caseID,out,context)
core_mass_init(stageRoot);folder=fullfile(out,char(caseID));if ~isfolder(folder),mkdir(folder);end
done=fullfile(folder,'completed.mat');
if isfile(done),core_cache_manifest('verify',folder,context);a=load(done,'C');C=a.C;assert(strcmp(C.Context,context));return;end
diary(fullfile(folder,'execution.log'));guard=onCleanup(@()diary('off'));
p=jsondecode(fileread(fullfile(stageRoot,'protocol','formal_mass_initial.json')));bp=jsondecode(fileread(fullfile(stageRoot,'protocol','continuous_direction_stability_initial.json')));
a=load(fullfile(stageRoot,'inputs','mass',[char(caseID) '.mat']));d=a.caseData;cfg=core_portable_config(d);timer=tic;rows={};starts=cell(numel(p.Starts),1);nominalMass=inf;nominalIDs=[];nominalMax=inf;searchCalls=0;fineCalls=0;
for j=1:numel(p.Starts)
 name=char(p.Starts{j});stem=fullfile(folder,name);op=struct('BudgetCalls',p.BudgetCallsPerStart,'StartType',name,'Resume',true,'CheckpointPath',[stem '_checkpoint.mat'],'TraceCSVPath',[stem '_trace.csv'],'Verbose',true);
 R=core_budget_search(cfg,op);save([stem '_search.mat'],'R','-v7.3');searchCalls=searchCalls+R.Budget.UsedCalls;S=struct('Name',name,'SearchMass_kg',R.BestFeasibleMass_kg,'Mass_kg',inf,'Pass',false,'IDs',[]);
 if R.HasFeasible
  ids=R.BestFeasible.SectionIDs;cf=cfg;cf.Analysis.AngleStepDeg=p.ValidationAngleStep_deg;
  for repair=0:p.RepairIterations
   t=tic;z=lt_analyze_envelope(d.Model,d.Sections,ids,cf,'full');z.Mass_kg=lt_compute_mass(d.Model,d.Sections,ids,cfg.Material);sec=toc(t);fineCalls=fineCalls+1;pass=z.MaxConstraintRatio<=1+p.FeasibilityTolerance;
   rows(end+1,:)={['nominal-' name],repair,1,'original',z.Mass_kg,z.MaxConstraintRatio,pass,NaN,NaN,NaN,sec};
   z=core_compact_envelope(z);save(sprintf('%s_validation_%02d.mat',stem,repair),'z','ids','cf','-v7.3');
   if pass,S.Pass=true;S.Mass_kg=z.Mass_kg;S.IDs=ids;if z.Mass_kg<nominalMass,nominalMass=z.Mass_kg;nominalIDs=ids;nominalMax=z.MaxConstraintRatio;end;break;end
   next=grow(ids,{z},false);if isequal(next,ids),break;end;ids=next;
  end
 end
 starts{j}=S;
end
qualified=false;commonMass=inf;commonIDs=nominalIDs;commonMax=inf;gridDelta=NaN;boxTrials=0;qualificationCalls=0;
if ~isempty(nominalIDs)
 ids=nominalIDs;
 for repair=0:p.RepairIterations
  allPass=true;responses=cell(numel(p.ConnectionScenarios),1);anyBoxFail=false;coarse=zeros(numel(responses),1);
  for j=1:numel(responses)
   [z,qs,sec]=scenario(ids,j,1,false);responses{j}=z;coarse(j)=z.MaxConstraintRatio;allPass=allPass && z.MaxConstraintRatio<=1+p.FeasibilityTolerance && all(cellfun(@(q)q.Pass,qs));anyBoxFail=anyBoxFail||any(cellfun(@(q)~q.Pass,qs));
   record('common-coarse',repair,j,1,z,qs,sec);saveScenario('coarse',repair,j,z,qs,ids);
  end
  if allPass
   fineMax=zeros(size(coarse));finalPass=true;
   for j=1:numel(responses)
    [z,qs,sec]=scenario(ids,j,p.RefinementAngleStep_deg,true);responses{j}=z;fineMax(j)=z.MaxConstraintRatio;finalPass=finalPass && z.MaxConstraintRatio<=1+p.FeasibilityTolerance && all(cellfun(@(q)q.Pass,qs));anyBoxFail=anyBoxFail||any(cellfun(@(q)~q.Pass,qs));
    record('common-final',repair,j,p.RefinementAngleStep_deg,z,qs,sec);saveScenario('final',repair,j,z,qs,ids);
   end
   gridDelta=max(abs(fineMax-coarse));
   if finalPass,qualified=true;commonIDs=ids;commonMass=lt_compute_mass(d.Model,d.Sections,ids,cfg.Material);commonMax=max(fineMax);break;end
  end
  next=grow(ids,responses,anyBoxFail);if isequal(next,ids),break;end;ids=next;
 end
end
C=struct('CaseID',char(caseID),'Context',context,'Partition',char(d.Row.Partition),'BlockID',char(d.Row.BlockID),'FamilyID',char(d.Row.FamilyID),'Topology',d.Row.Topology,'Nseg',d.Row.Nseg,'LowerBound_kg',d.Bound.MassLowerBound_kg,'NominalMass_kg',nominalMass,'NominalIDs',nominalIDs,'NominalMaxRatio',nominalMax,'CommonQualified',qualified,'CommonMass_kg',commonMass,'CommonIDs',commonIDs,'CommonMaxRatio',commonMax,'DirectionGridMaxDifference',gridDelta,'Starts',{starts},'SearchCalls',searchCalls,'NominalValidationCalls',fineCalls,'QualificationEnvelopeCalls',qualificationCalls,'StabilityBoxTrials',boxTrials,'ElapsedSeconds',toc(timer),'FinishedUTC',char(datetime('now','TimeZone','UTC')));
T=cell2table(rows,'VariableNames',{'Phase','Repair','AngleStep_deg','Scenario','Mass_kg','MaxConstraintRatio','EnvelopePass','Mesh4Pass','Mesh8Pass','BoxTrials','Seconds'});writetable(T,fullfile(folder,'qualification_trace.csv'));save(done,'C','-v7.3');core_writejson(fullfile(folder,'completed.json'),C);core_cache_manifest('seal',folder,context);
fprintf('COMPLETE %s nominal %.3f common %.3f qualified %d seconds %.1f\n',caseID,nominalMass,commonMass,qualified,C.ElapsedSeconds);
 function [z,qs,sec]=scenario(ids,j,step,with8)
  t=tic;c=p.ConnectionScenarios(j);k3=c.K3_kNm;if ischar(k3)||isstring(k3),k3=str2double(k3);end;conn=struct('Mode','physical','K2_kNm',c.K2_kNm,'K3_kNm',k3);cf=cfg;cf.Analysis.AngleStepDeg=step;
  o=beam_default_options();o.Segments=1;o.SecondOrder=false;o.AngleStep=step;o.ComputeFatigue=true;E=prepare_prepare_design(cf,ids,o,conn);E.CaseID=char(caseID);z=core_connection_envelope(E,'full');z.Mass_kg=lt_compute_mass(d.Model,d.Sections,ids,cfg.Material);qualificationCalls=qualificationCalls+1;
  meshes=p.MeshSegments(1);if with8,meshes=p.MeshSegments;end;qs=cell(numel(meshes),1);
  for m=1:numel(meshes),o.Segments=meshes(m);o.ComputeFatigue=false;E=prepare_prepare_design(cf,ids,o,conn);E.CaseID=char(caseID);H=core_prestress_harmonics(E);Q=core_continuous_stability(E,H,bp);qs{m}=Q;boxTrials=boxTrials+Q.Trials;end
  z=core_compact_envelope(z);sec=toc(t);
 end
 function record(phase,rep,j,step,z,qs,sec)
  n8=NaN;if numel(qs)>1,n8=qs{2}.Pass;end
  rows(end+1,:)={phase,rep,step,char(p.ConnectionScenarios(j).Name),z.Mass_kg,z.MaxConstraintRatio,z.MaxConstraintRatio<=1+p.FeasibilityTolerance,qs{1}.Pass,n8,sum(cellfun(@(q)q.Trials,qs)),sec};
 end
 function saveScenario(phase,rep,j,z,qs,ids)
  stem=sprintf('%s_%02d_%s',phase,rep,p.ConnectionScenarios(j).Name);save(fullfile(folder,[stem '.mat']),'z','qs','ids','-v7.3');
  for mm=1:numel(qs),writetable(qs{mm}.TrialTable,fullfile(folder,sprintf('%s_n%d_box.csv',stem,qs{mm}.Segments)));end
 end
 function next=grow(ids,envs,boxFail)
  next=ids;
  for ee=1:numel(envs)
   z=envs{ee};if isempty(z),continue;end;globalRatio=max(z.DisplacementConstraintRatio,z.Modal.ConstraintRatio);
   violated=find(z.GroupTable.MaxConstraintRatio>1+p.FeasibilityTolerance);if globalRatio>1+p.FeasibilityTolerance,violated=(1:numel(ids))';end
   for g=violated(:)'
    value=z.GroupTable.MaxConstraintRatio(g);mode=z.GroupTable.GoverningConstraint(g);if any(strcmpi(mode,{'strength','stability','slenderness'})),value=z.GroupTable.MaxUtilization(g);end
    if globalRatio>max(value,1+p.FeasibilityTolerance),value=globalRatio;mode="top-displacement-linear-screen";end
    q=lt_select_upgrade(ids(g),value,mode,d.Sections,cfg);if d.Sections.Area_mm2(q)>d.Sections.Area_mm2(next(g)),next(g)=q;end
   end
  end
  if boxFail
   for g=1:numel(ids),q=find(d.Sections.Area_mm2>=1.1*d.Sections.Area_mm2(ids(g)),1);if ~isempty(q)&&d.Sections.Area_mm2(q)>d.Sections.Area_mm2(next(g)),next(g)=q;end;end
  end
 end
end
