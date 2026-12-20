function summary=alternate_start(root,out,requested)
if ~isfolder(out),mkdir(out);end
core_setup_paths(root);
source=computation_archive(root,'mass');
m=dir(fullfile(source,'*','completed.json'));
assert(numel(m)==48);
names=cell(50,1);checks=cell(48,1);
for i=1:48
 f=fullfile(m(i).folder,m(i).name);q=jsondecode(fileread(f));
 assert(q.CommonQualified&&numel(q.Starts)==2&&all([q.Starts.Pass]));
 assert(strcmp(q.Starts(1).Name,'commonRoleSmall')&&strcmp(q.Starts(2).Name,'commonRoleMid'));
 assert(isequal(q.Starts(1).IDs,q.CommonIDs)&&q.Starts(2).Mass_kg>=q.CommonMass_kg);
 names{i+2}=q.CaseID;checks{i}=core_file_hash(f);
end
names(1:2)={'D01_N05_T1';'V01_N05_T4'};
assert(numel(unique(names))==48);
if nargin<3,requested=1:50;end
assert(~isempty(requested)&&all(ismember(requested,1:50))&&numel(unique(requested))==numel(requested));
p=jsondecode(fileread(fullfile(root,'protocol','formal_mass_initial.json')));
bp=jsondecode(fileread(fullfile(root,'protocol','continuous_direction_stability_initial.json')));
assert(isequal(p.MeshSegments(:)',[4 8])&&numel(p.ConnectionScenarios)==3);
signature=identity(root,checks,names);
folder=fullfile(out,'cases',signature);
if ~isfolder(folder),mkdir(folder);end
col={'CaseID','Start','Scenario','Mass_kg','Ratio1','RatioHalf','RatioFine','DamageHalf','DamageFine',...
     'ModeFine','ResponsePass','N4Pass','N8Pass','N4Trials','N8Trials','UnresolvedLeaves',...
     'Residual','HarmonicError','Accepted'};
allRows={};computed=0;total=tic;
for idx=requested(:)'
 id=names{idx};whichStart=1+double(idx>2);
 c=jsondecode(fileread(fullfile(source,id,'completed.json')));
 s=c.Starts(whichStart);ids=double(s.IDs(:));a=load(fullfile(root,'inputs','mass',[id '.mat']),'caseData');
 d=a.caseData;cfg=core_portable_config(d);
 assert(numel(ids)==height(d.Model.Groups));
 mass=lt_compute_mass(d.Model,d.Sections,ids,cfg.Material);
 assert(abs(mass-s.Mass_kg)<1e-9*max(1,mass));
 assert(isequal(cfg.Fatigue.FibreAngles_deg(:)',0:15:345)&&isequal(cfg.Fatigue.SpatialFractions(:)',0:.25:1));
 for j=1:3
  destination=fullfile(folder,sprintf('%02d_%s_%d.mat',idx,id,j));
  tick=tic;
  if isfile(destination)&&isfile([destination '.sha256'])&&strcmp(core_file_hash(destination),strtrim(fileread([destination '.sha256'])))
   saved=load(destination,'part');part=saved.part;
  else
   one=measure(id,s.Name,ids,cfg,mass,p,p.ConnectionScenarios(j),bp);
   part=struct('context',signature,'ids',ids,'row',{one});
   save(destination,'part','-v7');
   h=fopen([destination '.sha256'],'wt');assert(h>=0);fprintf(h,'%s\n',core_file_hash(destination));fclose(h);
   computed=computed+1;
  end
  assert(strcmp(part.context,signature)&&isequal(part.ids,ids)&&strcmp(part.row{1},id)&&strcmp(part.row{2},s.Name));
  assert(strcmp(part.row{3},p.ConnectionScenarios(j).Name)&&abs(part.row{4}-mass)<1e-7);
  allRows(end+1,:)=part.row;
  fprintf('Assignment %d %s %s %s %.12g accepted %d (%.2f s)\n',idx,id,s.Name,part.row{3},part.row{7},part.row{end},toc(tick));
 end
end
T=cell2table(allRows,'VariableNames',col);
assert(height(T)==numel(requested)*3);
assert(all(T.Accepted==(T.ResponsePass&T.N4Pass&T.N8Pass)));
for i=1:48
 assert(strcmp(checks{i},core_file_hash(fullfile(m(i).folder,m(i).name))));
end
assert(strcmp(identity(root,checks,names),signature));
if numel(requested)==50
 assert(all(T.Accepted(strcmp(T.Start,'commonRoleSmall'))));
 writetable(T,fullfile(out,'alternate_envelopes.csv'));
else
 writetable(T,fullfile(out,'subset_envelopes.csv'));
end
summary=struct('Identity',signature,'Scenarios',height(T),'NewScenarios',computed,...
 'Assignments',numel(requested),'ResponsePass',sum(T.ResponsePass),'BothMeshes',sum(T.N4Pass&T.N8Pass),...
 'MaximumStaticResidual',max(T.Residual),'MaximumHarmonicError',max(T.HarmonicError),'Seconds',toc(total));
end

function v=identity(root,checks,names)
self=core_file_hash([mfilename('fullpath') '.m']);
v=study_sha256(jsonencode({core_mass_context(root),self,names,checks}),false);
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
