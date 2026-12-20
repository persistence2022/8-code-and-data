function export_geometry_releases()

root=fileparts(fileparts(fileparts(mfilename('fullpath'))));reg=readtable(fullfile(root,'inputs','mass','geometry_registry.csv'),TextType='string');rows={};cfgs={};
for i=1:height(reg)
 a=load(fullfile(root,'inputs','mass',[char(reg.CaseID(i)) '.mat']),'caseData');d=a.caseData;M=d.Model;
 for m=1:height(M.Elements)
  rows(end+1,:)={char(reg.CaseID(i)),m,M.Elements.MemberClass(m),M.Elements.Panel(m),M.Elements.NodeI(m),M.Elements.NodeJ(m),logical(M.Release(m,5)),logical(M.Release(m,11)),logical(M.Release(m,6)),logical(M.Release(m,12)),logical(M.Release(m,4)),logical(M.Release(m,10))};
 end
 cfgs{end+1}=struct('CaseID',char(reg.CaseID(i)),'FatigueMarkovWorkbook',d.Cfg.Fatigue.MarkovWorkbook,'FrequencyTubularWorkbook',d.Cfg.Frequency.TubularWorkbook,'FrequencyEnabled',d.Cfg.Frequency.Enabled,'SearchAngleStep_deg',d.Cfg.Analysis.AngleStepDeg,'Density',d.Cfg.Material.Density,'Utilization',d.Cfg.Design.UtilizationTarget,'GrowTolerance',d.Cfg.Optimization.GrowTolerance);
end
T=cell2table(rows,'VariableNames',{'CaseID','PhysicalMember','MemberClass','Panel','NodeI','NodeJ','M2ReleaseI','M2ReleaseJ','M3ReleaseI','M3ReleaseJ','TorsionReleaseI','TorsionReleaseJ'});writetable(T,fullfile(root,'checks','independent','geometry_release_input.csv'));
f=fopen(fullfile(root,'checks','independent','geometry_config_inputs.json'),'w','n','UTF-8');c=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(cfgs,PrettyPrint=true));fprintf('Exported %d geometry members in %d cases. No mechanics evaluated.\n',height(T),height(reg));
end
