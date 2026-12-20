function summary=catalogue_designs(root,out,select)
if ~isfolder(out),mkdir(out);end
source=core_setup_paths(root);
f=fullfile(root,'inputs','inherited_prediction','results','confirmatory_initial','case_comparison.csv');
Q=readtable(f,'TextType','string');assert(height(Q)==80&&numel(unique(Q.CaseID))==80);
if nargin<3,select=1:height(Q);end
assert(all(ismember(select,1:height(Q)))&&numel(unique(select))==numel(select));
p=fullfile(source,'research','data','derived','selected_designs');
manifest=struct('Model',core_mass_context(root),'DesignTable',core_file_hash(f), ...
 'Function',core_file_hash([mfilename('fullpath') '.m']),'Runtime',version,'Machine',computer);
fingerprint=study_sha256(jsonencode(manifest),false);
cache=fullfile(out,'envelopes',fingerprint);
if ~isfolder(cache),mkdir(cache);end
S=cell(numel(select),1);new=0;clockStart=tic;
for j=1:numel(select)
 i=select(j);id=char(Q.CaseID(i));file=fullfile(p,[id '.mat']);
 job=fullfile(cache,[id '.mat']);shaFile=[job '.sha256'];
 if isfile(job)&&isfile(shaFile)&&strcmp(core_file_hash(job),strtrim(fileread(shaFile)))
  L=load(job,'row','proof');row=L.row;assert(strcmp(L.proof,fingerprint));
 else
  A=load(file,'caseRow','sectionIDs');cfg=study_case_config(A.caseRow,1);
  assert(strcmp(cfg.CaseName,id)&&cfg.Geometry.Topology==Q.Topology(i)&&cfg.Geometry.Nseg==Q.Nseg(i));
  assert(cfg.Geometry.Db==Q.Db_mm(i)&&cfg.Geometry.Eta==Q.Eta(i)&&cfg.Geometry.Edge==Q.Edge(i));
  assert(cfg.Analysis.AngleStepDeg==1 && cfg.Analysis.AnglePhaseDeg==0);
  assert(cfg.Design.UtilizationTarget==.8 && cfg.Optimization.GrowTolerance==1e-4);
  assert(cfg.Load.GravityAxialScale==1 && cfg.Load.GravityTransverseScale==1);
  model=lt_build_model(cfg);sections=lt_section_library(cfg);
  mass=lt_compute_mass(model,sections,A.sectionIDs,cfg.Material);
  e=lt_analyze_envelope(model,sections,A.sectionIDs,cfg,'full');
  [ok,state]=lt_envelope_feasible(e,cfg);
  assert(ok&&state.StructuralFeasible&&state.FatigueFeasible&&state.DoverTFeasible&&state.DisplacementFeasible);
  row=reference_envelope_metrics(e);row.CaseID=string(id);row.FamilyID=Q.FamilyID(i);
  row.Topology=Q.Topology(i);row.Nseg=Q.Nseg(i);row.Mass_kg=mass;
  row.Qualified=logical(ok);row.LocalRatio=e.MaxDoverTRatio;row.DisplacementRatio=e.DisplacementConstraintRatio;
  row=movevars(row,{'CaseID','FamilyID','Topology','Nseg','Mass_kg','Qualified'},'Before',1);
  assert(isfinite(mass)&&abs(mass-Q.BestMass_kg(i))<=1e-10*max(1,Q.BestMass_kg(i)));
  assert(isfinite(row.MaxConstraintRatio)&&abs(row.MaxConstraintRatio-Q.BestFineRatio(i))<=1e-8);
  proof=fingerprint;save(job,'row','proof','-v7');u=fopen(shaFile,'wt');assert(u>=0);fprintf(u,'%s\n',core_file_hash(job));fclose(u);
  new=new+1;
 end
 assert(row.CaseID==Q.CaseID(i)&&row.Qualified);
 S{j}=row;
 if mod(j,5)==0||j==numel(select)
  fprintf('Fixed designs %d of %d, elapsed %.1f s\n',j,numel(select),toc(clockStart));
 end
end
Z=vertcat(S{:});
assert(strcmp(core_mass_context(root),manifest.Model)&&strcmp(core_file_hash(f),manifest.DesignTable));
assert(strcmp(core_file_hash([mfilename('fullpath') '.m']),manifest.Function));
if isequal(select(:),(1:80)')
 assert(numel(unique(Z.FamilyID))==40);
 writetable(Z,fullfile(out,'catalogue_designs.csv'));
else
 writetable(Z,fullfile(out,'subset_designs.csv'));
end
summary=struct('Designs',height(Z),'Qualified',nnz(Z.Qualified),'NewCalculations',new, ...
 'MaxMassRelativeDifference',max(abs(Z.Mass_kg-Q.BestMass_kg(select(:)))./Q.BestMass_kg(select(:))), ...
 'MaxResponseDifference',max(abs(Z.MaxConstraintRatio-Q.BestFineRatio(select(:)))), ...
 'InputDigest',fingerprint,'ElapsedSeconds',toc(clockStart));
end

