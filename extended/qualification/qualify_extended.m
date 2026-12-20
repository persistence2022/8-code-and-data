function qualify_extended(root,budget,out,batch)
if nargin<4, batch=[1 2]; end
if ~isfolder(out),mkdir(out);end
old=path;restore=onCleanup(@()path(old));
addpath(fullfile(root,'code','mass'),fullfile(root,'code','mechanics'),fullfile(root,'code','analysis','matlab'));
core_mass_init(root);
oldThreads=maxNumCompThreads(2); restoreThreads=onCleanup(@()maxNumCompThreads(oldThreads));
p=jsondecode(fileread(fullfile(root,'protocol','formal_mass_initial.json')));
bp=jsondecode(fileread(fullfile(root,'protocol','continuous_direction_stability_initial.json')));
assert(isequal(p.MeshSegments(:)',[4 8])&&numel(p.ConnectionScenarios)==3);
names={'D04_N03_T1','D04_N03_T4','V03_N04_T1','V03_N04_T4'};
orders={'forward','reverse'};
col={'CaseID','Orders','Scenario','Mass_kg','Ratio1','RatioHalf','RatioFine','DamageHalf','DamageFine',...
     'ModeFine','ResponsePass','N4Pass','N8Pass','N4Trials','N8Trials','UnresolvedLeaves',...
     'Residual','HarmonicError','Accepted','SectionIDs'};
for k=batch(:)'
 for i=[k k+2]
  id=names{i};
  a=load(fullfile(root,'inputs','mass',[id '.mat']),'caseData');
  d=a.caseData;cfg=core_portable_config(d);
  assert(isequal(cfg.Fatigue.FibreAngles_deg(:)',0:15:345)&&isequal(cfg.Fatigue.SpatialFractions(:)',0:.25:1));
  idsByOrder=cell(1,2);
  for r=1:2
   f=fullfile(budget,[id '_' orders{r} '.csv']);
   tab=readtable(f,'TextType','string');
   valid=find(tab.Feasible==1 & tab.ChargedCall==1);
   [best,j]=min(tab.Mass_kg(valid));
   row=valid(j);
   assert(abs(best-tab.BestFeasibleMass_kg(end))<1e-7);
   ids=sscanf(char(tab.SectionIDs(row)),'%d,');
   assert(numel(ids)==height(d.Model.Groups));
   mass=lt_compute_mass(d.Model,d.Sections,ids,cfg.Material);
   assert(abs(mass-best)<1e-7);
   idsByOrder{r}=ids;
  end
  same=isequal(idsByOrder{1},idsByOrder{2});
  records={};
  for r=1:(2-same)
   ids=idsByOrder{r}; mass=lt_compute_mass(d.Model,d.Sections,ids,cfg.Material);
   if same, label='both';else,label=orders{r};end
   for j=1:3
    tick=tic;
    one=measure(id,label,ids,cfg,mass,p,p.ConnectionScenarios(j),bp);
    one{20}=sprintf('%d ',ids);
    records(end+1,:)=one;
    fprintf('%s %s %s peak %.12g accepted %d (%.2f s)\n',id,label,one{3},one{7},one{19},toc(tick));
   end
  end
  tab=cell2table(records,'VariableNames',col);
  assert(height(tab)==(2-same)*3);
  assert(all(tab.Accepted==(tab.ResponsePass&tab.N4Pass&tab.N8Pass)));
  writetable(tab,fullfile(out,[id '_checks.csv']));
 end
end
end


function row=measure(id,name,ids,cfg,mass,p,c,bp)
k3=c.K3_kNm;if ischar(k3)||isstring(k3),k3=str2double(k3);end
conn=struct('Mode','physical','K2_kNm',c.K2_kNm,'K3_kNm',k3);
o=beam_default_options();o.Segments=1;o.SecondOrder=false;o.ComputeFatigue=true;
z=cell(1,3);ratios=zeros(1,3);Q=cell(1,3);
for q=1:3
 opt=cfg;
 if q==1,o.AngleStep=p.ValidationAngleStep_deg;else,o.AngleStep=p.RefinementAngleStep_deg;end
 opt.Analysis.AngleStepDeg=o.AngleStep;o.Segments=1;o.ComputeFatigue=true;
 if q==3
  opt.Fatigue.FibreAngles_deg=0:7.5:352.5;opt.Fatigue.SpatialFractions=0:.125:1;
 end
 E=prepare_prepare_design(opt,ids,o,conn);E.CaseID=id;
 if q==3
  assert(isequaln(base.Model,E.Model)&&isequaln(base.Sections,E.Sections)&&isequaln(base.Springs,E.Springs));
  z{q}=study_connection_envelope(E,'full');
 else
  z{q}=core_connection_envelope(E,'full');if q==2,base=E;end
 end
 assert(z{q}.FatigueEvaluated);
 ratios(q)=z{q}.MaxConstraintRatio;
 if q==3,continue;end
 o.ComputeFatigue=false;
 for seg=1:q
  o.Segments=p.MeshSegments(seg);F=prepare_prepare_design(opt,ids,o,conn);F.CaseID=id;
  H=core_prestress_harmonics(F);
  Q{q+seg-1}=core_continuous_stability(F,H,bp);
 end
end
assert(all(isfinite(ratios))&&all(ratios>0));
diffs=z{3}.Fatigue.MemberTotalDamage-z{2}.Fatigue.MemberTotalDamage;
assert(all(diffs>=-1e-12*max(1,abs(z{2}.Fatigue.MemberTotalDamage))));
assert(Q{1}.Pass==Q{2}.Pass&&Q{1}.Trials==Q{2}.Trials);
pass=all(ratios<=1+p.FeasibilityTolerance);stability=[Q{1}.Pass,Q{2}.Pass,Q{3}.Pass];
row={id,name,char(c.Name),mass,ratios(1),ratios(2),ratios(3),z{2}.MaxFatigueDamage,z{3}.MaxFatigueDamage,...
 char(z{3}.GoverningConstraint.Name),pass,all(stability(1:2)),stability(3),Q{2}.Trials,Q{3}.Trials,...
 Q{2}.UnresolvedLeafSectors+Q{3}.UnresolvedLeafSectors,max(cellfun(@(x)x.StaticResidual,Q)),...
 max(cellfun(@(x)x.HarmonicRelativeError,Q)),pass&&all(stability)};
assert(isscalar(row{17})&&isfinite(row{17})&&isscalar(row{18})&&isfinite(row{18}));
end

