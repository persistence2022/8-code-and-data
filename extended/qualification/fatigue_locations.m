function fatigue_locations(root,checks,out)
if ~isfolder(out),mkdir(out);end
old=path;restore=onCleanup(@()path(old));
addpath(fullfile(root,'code','mass'),fullfile(root,'code','mechanics'),fullfile(root,'code','analysis','matlab'));
oldThreads=maxNumCompThreads;restoreThreads=onCleanup(@()maxNumCompThreads(oldThreads));
core_mass_init(root);maxNumCompThreads(2);
p=jsondecode(fileread(fullfile(root,'protocol','formal_mass_initial.json')));
id='V03_N04_T4';
base=readtable(fullfile(root,'results','mass_analysis','qualified_designs.csv'),'TextType','string');
ref=readtable(fullfile(root,'results','mass_sampling','full_witness_sampling','scenario_results.csv'),'TextType','string');
stage=readtable(fullfile(checks,[id '_checks.csv']),'TextType','string');
a=load(fullfile(root,'inputs','mass',[id '.mat']),'caseData');
cfg=core_portable_config(a.caseData);
cfg.Analysis.AngleStepDeg=p.RefinementAngleStep_deg;
cfg.Fatigue.FibreAngles_deg=0:7.5:352.5;
cfg.Fatigue.SpatialFractions=0:.125:1;
o=beam_default_options();o.Segments=1;o.SecondOrder=false;o.ComputeFatigue=true;o.AngleStep=p.RefinementAngleStep_deg;
columns={'CaseID','Order','Scenario','ElementID','OriginalID','MemberClass','Panel','GroupID','SectionID',...
    'D_mm','T_mm','PeakDamage','DamageMy','DamageMz','Direction_deg','Fibre_deg','StationFraction','GlobalPeak'};
orders={'principal','forward','reverse'};
records={};
for i=1:3
 order=orders{i};
 for j=1:3
  c=p.ConnectionScenarios(j);
  if i==1
   ids=sscanf(char(base.CommonIDs(base.CaseID==id)),'%d');
   reference=ref.MaxFatigueDamage(ref.CaseID==id & ref.Scenario==c.Name);
  else
   match=stage.Orders==order & stage.Scenario==c.Name;
   ids=sscanf(char(stage.SectionIDs(match)),'%d');
   reference=stage.DamageFine(match);
  end
  assert(isscalar(reference)&&numel(ids)==height(a.caseData.Model.Groups));
  k3=c.K3_kNm;if ischar(k3)||isstring(k3),k3=str2double(k3);end
  conn=struct('Mode','physical','K2_kNm',c.K2_kNm,'K3_kNm',k3);
  E=prepare_prepare_design(cfg,ids,o,conn);E.CaseID=id;
  z=study_connection_envelope(E,'full');
  ft=z.Fatigue;
  assert(z.FatigueEvaluated && abs(ft.MaximumDamage-reference)<1e-9);
  e=E.Model.Elements;
  for m=1:height(e)
   g=e.GroupID(m);sid=ids(g);sec=E.Sections(sid,:);
   dy=ft.MemberMyDamageAtCriticalSite(m);dz=ft.MemberMzDamageAtCriticalSite(m);
   assert(abs(ft.MemberTotalDamage(m)-dy-dz)<1e-12);
   records(end+1,:)={id,order,char(c.Name),e.ElementID(m),e.OriginalElementID(m),e.MemberClass(m),e.Panel(m),g,sid,...
    sec.D_mm,sec.T_mm,ft.MemberTotalDamage(m),dy,dz,ft.MemberCriticalCombinationAngle_deg(m),...
    ft.MemberCriticalFibreAngle_deg(m),ft.MemberCriticalStationFraction(m),ft.CriticalElement==m};
  end
  fprintf('%s %s member %d peak %.9g\n',order,c.Name,ft.CriticalElement,ft.MaximumDamage);
 end
end
tab=cell2table(records,'VariableNames',columns);
writetable(tab,fullfile(out,'fatigue_by_member.csv'));
writetable(tab(tab.GlobalPeak,:),fullfile(out,'peak_sites.csv'));
end

