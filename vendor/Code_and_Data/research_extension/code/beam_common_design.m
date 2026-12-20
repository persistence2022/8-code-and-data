function rows=beam_common_design(caseID,results,root,sourceHash)

selected=results(strcmp({results.CaseID},caseID)&~arrayfun(@(x)x.Options.IndependentMembers||x.Options.ContinuationControl,results));
o=selected(1).Options;E=beam_prepare(caseID,o);sec=E.Sections;ng=numel(E.OriginalIDs);ids=E.OriginalIDs;
allIDs=ids;
for j=1:numel(selected),if selected(j).Best.PhiScreenFeasible,allIDs(:,end+1)=selected(j).Best.SectionIDs;end,end
for g=1:ng
 used=allIDs(g,:);req=[max(sec.Area_mm2(used).*sec.FDesign_MPa(used)),max(sec.I_mm4(used)),max(sec.W_mm3(used).*sec.FDesign_MPa(used)),max(sec.RadiusGyration_mm(used))];
 good=find(sec.Area_mm2.*sec.FDesign_MPa>=req(1)&sec.I_mm4>=req(2)&sec.W_mm3.*sec.FDesign_MPa>=req(3)&sec.RadiusGyration_mm>=req(4));
 assert(~isempty(good),'Beam:NoDominatingCatalogueSection','No section dominates the proposed scenario vectors.');
 [~,j]=min(sec.Area_mm2(good));ids(g)=good(j);
end
folder=fullfile(root,'results','common',caseID);if ~isfolder(folder),mkdir(folder);end
rows=struct([]);values=cell(numel(selected),1);
for j=1:numel(selected)
 o=selected(j).Options;o.AngleStep=1;o.Stations=33;E=beam_prepare(caseID,o);
 [a,~]=beam_evaluate_cached(E,ids,fullfile(folder,'cache'),sourceHash);values{j}=a;
 if a.PhiScreenFeasible&&max([a.MaximumStrengthRatio,a.MaximumPhiScreenRatio,a.DisplacementRatio,a.MaximumFatigueRatio])>.995
  o.Segments=4;F=beam_prepare(caseID,o);[a4,~]=beam_evaluate_cached(F,ids,fullfile(folder,'cache'),sourceHash);values{j}=a4;a=a4;
 end
 row=struct('CaseID',caseID,'Scenario',o.Name,'Mass_kg',a.Mass_kg,'OverallMax',a.MaxPhiScreenRatio,...
  'DirectMax',a.MaxDirectRatio,'Accepted',a.PhiScreenFeasible,'SourceHash',sourceHash,'SectionVectorSHA256',study_sha256(jsonencode(ids),false));
 if isempty(rows),rows=row;else,rows(end+1)=row;end
end
save(fullfile(folder,'common_design.mat'),'ids','values','rows');writetable(struct2table(rows),fullfile(folder,'common_results.csv'));
end
