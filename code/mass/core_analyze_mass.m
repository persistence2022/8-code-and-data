function receipt=core_analyze_mass(stageRoot,runDir,out,archive)

stageRoot=core_mass_init(stageRoot);
if nargin<2||isempty(runDir),runDir=computation_archive(stageRoot,'mass');archive=true;end
if nargin<4,archive=true;end
if nargin<3||isempty(out),out=fullfile(stageRoot,'results','mass_analysis_reproduced',char(java.util.UUID.randomUUID));end
if ~isfolder(out),mkdir(out);end
inputRecords=computation_inputs(stageRoot,{runDir},archive);
if ~archive
 raw=jsondecode(fileread(fullfile(runDir,'execution_receipt.json')));assert(raw.CompletedCases==48);
end
f=dir(fullfile(runDir,'*','completed.json'));assert(numel(f)==48);
C=cell(numel(f),1);rows={};
for j=1:numel(f)
 c=jsondecode(fileread(fullfile(f(j).folder,f(j).name)));
 if j==1,context=c.Context;end
 assert(strcmp(c.Context,context),'Reproduction:MixedMassContexts','Case records belong to different runs.');
 if ~archive,core_cache_manifest('verify',f(j).folder,context);end
 C{j}=c;
 for dom=["nominal","common"]
  if dom=="nominal",u=c.NominalMass_kg;else,u=c.CommonMass_kg;if ~c.CommonQualified,u=inf;end;end
  if isempty(u),u=inf;end
  rows(end+1,:)={c.CaseID,c.FamilyID,c.BlockID,c.Partition,c.Topology,c.Nseg,char(dom),c.LowerBound_kg,u};
 end
end
T=cell2table(rows,'VariableNames',{'CaseID','FamilyID','BlockID','Partition','Topology','Nseg','Domain','Lower_kg','Upper_kg'});
for key={'CaseID','FamilyID','BlockID','Partition','Domain'},T.(key{1})=string(T.(key{1}));end
rr={};
for level=["A1","A2"]
 if level=="A1",keys=unique(T.FamilyID);else,keys=unique(T.BlockID);end
 for key=keys'
  for dom=["nominal","common"]
   if level=="A1",ix=T.FamilyID==key;else,ix=T.BlockID==key;end
   A=T(ix & T.Domain==dom & T.Topology==1,:);B=T(ix & T.Domain==dom & T.Topology==4,:);
   assert(isequal(sort(A.Nseg),sort(B.Nseg)));
   [ux,jx]=min(A.Upper_kg);[uy,jy]=min(B.Upper_kg);lx=min(A.Lower_kg);ly=min(B.Lower_kg);
   low=delta(lx,uy);high=delta(ux,ly);both=isfinite(ux)&&isfinite(uy);decision="unresolved";
   if both
    if high<=-.01,decision="supported";elseif low>-.01,decision="refuted";end
   end
   inc=NaN;if both,inc=delta(ux,uy);end
   rr(end+1,:)={char(level),char(key),char(A.BlockID(1)),char(A.Partition(1)),char(dom),A.Nseg(jx),B.Nseg(jy),lx,ux,ly,uy,low,high,inc,both,char(decision)};
  end
 end
end
I=cell2table(rr,'VariableNames',{'Level','Key','BlockID','Partition','Domain','N_X3','N_Lambda','L_X3_kg','U_X3_kg','L_Lambda_kg','U_Lambda_kg','DeltaLower','DeltaUpper','IncumbentDelta','BothFeasible','Decision'});
writetable(T,fullfile(out,'case_mass_bounds.csv'));writetable(I,fullfile(out,'contrast_intervals.csv'));
receipt=struct('Cases',numel(C),'Intervals',height(I),'Context',context,'ArchivedInput',archive,'OutputRelative',erase(out,[stageRoot filesep]),'MATLAB',version,'Scope','Read-only recomputation of frozen mass evidence; no optimization rerun.');
computation_verify_inputs(stageRoot,inputRecords);receipt.InputFiles=inputRecords;receipt.Pass=true;
core_writejson(fullfile(out,'receipt.json'),receipt);disp(receipt);
end
function d=delta(x,y)
if isinf(x),d=2;elseif isinf(y),d=-2;else,d=2*(x-y)/(x+y);end
end
