function [out,hit]=beam_evaluate_cached(E,ids,folder,sourceHash)

if ~isfolder(folder),mkdir(folder);end
payload=struct('Source',sourceHash,'Case',E.CaseID,'Options',E.Options,'Configuration',E.Cfg,'IDs',ids(:),...
 'Workbook',study_sha256(E.Cfg.Fatigue.MarkovWorkbook,true),'Spring',E.Springs,...
 'Geometry',E.Model.Nodes,'PhysicalLengths',E.Physical.Elements.Length_mm);
key=study_sha256(jsonencode(payload),false);file=fullfile(folder,[key '.mat']);hit=isfile(file);
if hit,S=load(file,'out','payload');assert(isequaln(S.payload,payload),'Beam:CachePayload','Cache mismatch.');out=S.out;return;end
try
 out=beam_envelope(E,ids);out.ExecutionSuccess=true;out.FailureIdentifier='';out.FailureMessage='';
catch ME
 if startsWith(ME.identifier,'Beam:Unstable') || contains(ME.identifier,'Mechanism') || strcmp(ME.identifier,'Beam:BeamColumnPole')
  out=struct('CaseID',E.CaseID,'Scenario',E.Options.Name,'ExecutionSuccess',false,'FailureIdentifier',ME.identifier,...
   'FailureMessage',ME.message,'MaxPhiScreenRatio',Inf,'MaxDirectRatio',Inf,'PhiScreenFeasible',false,'DirectFeasible',false,...
   'GroupConstraintRatio',Inf(height(E.Physical.Groups),1),'GroupDirectRatio',Inf(height(E.Physical.Groups),1),...
   'Mass_kg',sum(E.Physical.Elements.Length_mm.*E.Sections.Area_mm2(ids(E.Physical.Elements.GroupID)))*E.Cfg.Material.Density,...
   'Options',E.Options,'SectionIDs',ids,'Seconds',NaN,'FatigueEvaluated',false);
 else,rethrow(ME);end
end
save(file,'out','payload');
end
