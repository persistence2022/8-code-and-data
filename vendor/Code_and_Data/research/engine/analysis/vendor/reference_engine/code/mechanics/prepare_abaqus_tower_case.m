function prepare_abaqus_tower_case(designPath, outputDirectory)


stage=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(stage,'vendor','LatticeTowerMechanics','src'));
if nargin<2,outputDirectory=fullfile(stage,'results','abaqus_tower');end
if ~isfolder(outputDirectory),mkdir(outputDirectory);end
s=load(designPath,'cfgFine','model','sections','sectionIDs','envelope');
cfg=lt_validate_config(s.cfgFine);model=s.model;sections=s.sections;ids=s.sectionIDs(:);
assert(cfg.Load.GravityAxialScale==1 && cfg.Load.GravityTransverseScale==1, ...
    'Physical GRAV export requires both gravity scales equal one.');
checkModel=lt_build_model(cfg);
assert(isequal(model.Nodes,checkModel.Nodes),'Frozen geometry mismatch.');
assert(s.envelope.MaxConstraintRatio<=1, ...
    'Expected a feasible frozen design; no silent substitution.');
critical=s.envelope.CriticalLoadResponse;
lc=critical.LoadCase;angle=critical.AngleDeg;
assert(isfinite(lc)&&isfinite(angle),'Missing ULS controller.');
sys=lt_assemble_system(model,sections,ids,cfg);
row=cfg.Load.Matrix(lc,:);ext=lt_external_load_vector(model,row,deg2rad(angle));
loads=ext+row(5)*sys.FGravity;[u,audit]=lt_solve_loads(sys,loads,cfg);
residual=sys.K*u-loads;reaction=zeros(size(residual));
baseDofs=reshape((6*(model.BaseNodes(:)-1)+(1:6)).',[],1);
reaction(baseDofs)=residual(baseDofs);
n=height(model.Elements);members=struct([]);
for e=1:n
    c=sys.ElementCache{e};sec=sections(c.SectionID,:);
    members(e).ID=e;members(e).NodeI=model.Elements.NodeI(e);
    members(e).NodeJ=model.Elements.NodeJ(e);members(e).GroupID=c.GroupID;
    members(e).SectionID=c.SectionID;members(e).Length_mm=c.Length;
    members(e).Area_mm2=sec.Area_mm2;members(e).I_mm4=sec.I_mm4;
    members(e).J_mm4=sec.J_mm4;members(e).D_mm=sec.D_mm;members(e).T_mm=sec.T_mm;
    members(e).R=c.R;members(e).Release=logical(model.Release(e,:));
    members(e).EndForcesLocal=lt_recover_element_force_batch(c,u(c.Dofs),row(5)).';
    members(e).DistributedLoadLocal_N_per_mm=(c.QGravityLocal_N_per_mm*row(5)).';
end
payload.Schema='tower-independent-B33';payload.SourceDesignPath=char(designPath);
payload.Units='N, mm, tonne, s; displacements mm and rotations rad';
payload.Scope='One ULS load direction in a matched ideal elastic beam frame.';
payload.LoadCase=lc;payload.Angle_deg=angle;payload.GammaG=row(5);
payload.MaterialE=cfg.Material.E;payload.MaterialG=cfg.Material.G;
payload.Density_tonne_per_mm3=cfg.Material.Density/1000;
payload.Gravity_mm_per_s2=cfg.Material.Gravity*1000;
payload.Nodes=model.Nodes;payload.Members=members;
payload.BaseNodes=model.BaseNodes(:).';payload.TopSlaveNodes=model.TopSlaveNodes(:).';
payload.MasterNode=model.MasterNode;
payload.InactiveGlobalDofs=sys.Constraint.IndependentDofs(~sys.ActiveReducedDofs).';
payload.ExternalNodalLoads=reshape(ext,6,[]).';
payload.MatlabDisplacement=reshape(u,6,[]).';
payload.MatlabBaseReaction=reshape(reaction,6,[]).';
payload.MatlabSolveResidual=audit.MaximumRelativeResidual;
payload.FrozenEnvelopeRatio=s.envelope.MaxConstraintRatio;
payload.Mass_kg=lt_compute_mass(model,sections,ids,cfg.Material);
fid=fopen(fullfile(outputDirectory,'tower_case.json'),'w','n','UTF-8');
assert(fid>=0);cleanup=onCleanup(@()fclose(fid));
fprintf(fid,'%s',jsonencode(payload,'PrettyPrint',true));clear cleanup
writetable(struct2table(rmfield(members,{'R','Release','EndForcesLocal','DistributedLoadLocal_N_per_mm'})), ...
    fullfile(outputDirectory,'member_mapping.csv'));
save(fullfile(outputDirectory,'matlab_single_case_reference.mat'),'cfg','model','sections','ids','lc','angle','u','loads','reaction','audit');
fprintf('Exported %d members, %d nodes; case %d angle %.9g deg; ratio %.12g.\n', ...
    n,size(model.Nodes,1),lc,angle,payload.FrozenEnvelopeRatio);
end
