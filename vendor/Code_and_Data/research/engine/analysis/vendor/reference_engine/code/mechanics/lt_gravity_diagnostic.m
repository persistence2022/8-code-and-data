function diagnostic = lt_gravity_diagnostic(cfg, sectionID, loadCase, angleDeg, options)






if nargin<5,options=struct();end
if ~isfield(options,'Stations'),options.Stations=[0 .25 .5 .75 1];end
if ~isfield(options,'FiniteDifferenceSteps'),options.FiniteDifferenceSteps=[];end
validateattributes(options.Stations,{'numeric'},{'vector','real','finite','>=',0,'<=',1});
if ~isempty(options.FiniteDifferenceSteps)
    validateattributes(options.FiniteDifferenceSteps,{'numeric'},{'vector','real','finite','positive'});
end
cfg=lt_validate_config(cfg);
validateattributes(loadCase,{'numeric'},{'scalar','integer','>=',1,'<=',16});
validateattributes(angleDeg,{'numeric'},{'scalar','real','finite'});
model=lt_build_model(cfg);sections=lt_section_library(cfg);
sectionID=sectionID(:);
assert(numel(sectionID)==height(model.Groups),'One explicit section ID is required per model group.');
validateattributes(sectionID,{'numeric'},{'integer','positive','<=',height(sections)});
system=lt_assemble_system(model,sections,sectionID,cfg);
row=cfg.Load.Matrix(loadCase,:);gamma=row(5);
external=lt_external_load_vector(model,row,deg2rad(angleDeg));
stations=options.Stations(:).';
base=evaluateState(system,external+gamma*system.FGravity,cfg,model,sections,stations,gamma);
[du,tangentAudit]=lt_solve_loads(system,gamma*[system.FGravityAxial,system.FGravityTransverse],cfg);
n=height(model.Elements);ns=numel(stations);
dp=zeros(12,n,2);ds=zeros(6,n,ns,2);
for e=1:n
    cache=system.ElementCache{e};
    for component=1:2
        tangentCache=componentCache(cache,component);
        dp(:,e,component)=lt_recover_element_force_batch(tangentCache,du(cache.Dofs,component),gamma);
        for j=1:ns
            ds(:,e,j,component)=lt_section_force_at(dp(:,e,component), ...
                gamma*tangentCache.QGravityLocal_N_per_mm,cache.Length,stations(j));
        end
    end
end
[mass,groupMass]=lt_compute_mass(model,sections,sectionID,cfg.Material);
diagnostic.Config=cfg;
diagnostic.SectionID=sectionID;
diagnostic.LoadCase=loadCase;
diagnostic.AngleDeg=angleDeg;
diagnostic.Stations=stations;
diagnostic.Mass_kg=mass;
diagnostic.GroupMass_kg=groupMass;
diagnostic.GravityScales=system.GravityScales;
diagnostic.Response=base;
diagnostic.Derivative.Displacements=du;
diagnostic.Derivative.EndForcesLocal=dp;
diagnostic.Derivative.CutForcesLocal=ds;
diagnostic.Derivative.ComponentOrder={'GravityAxialScale','GravityTransverseScale'};
diagnostic.Derivative.SolveAudit=tangentAudit;
diagnostic.Derivative.StiffnessDerivativeIsZero=true;
diagnostic.Derivative.MassDerivativeIsZero=true;
diagnostic.Derivative.Scope='signed fixed-geometry/section linear response; no derivative of a maximum, active constraint, fatigue damage or optimized mass';
diagnostic.Summary=table(cfg.Geometry.Topology,loadCase,angleDeg,mass, ...
    system.GravityScales(1),system.GravityScales(2), ...
    max(base.MemberTable.Strength),max(base.MemberTable.Stability), ...
    max(base.MemberTable.BendingMoment_Nmm),max(base.MemberTable.CompressionForce_N), ...
    base.TopHorizontalDisplacement_mm,base.MaximumEquilibriumResidual, ...
    'VariableNames',{'Topology','LoadCase','Angle_deg','Mass_kg','GravityAxialScale', ...
    'GravityTransverseScale','MaxStrength','MaxStability','MaxBendingMoment_Nmm', ...
    'MaxCompressionForce_N','TopHorizontalDisplacement_mm','EquilibriumResidual'});
diagnostic.SourceScope='counterfactual local component loads on lattice members only; upper Fz, density, material stiffness and sections are unchanged';

nr=2*numel(options.FiniteDifferenceSteps);
Component=strings(nr,1);Step=zeros(nr,1);DifferenceRule=strings(nr,1);
DisplacementError=zeros(nr,1);EndForceError=zeros(nr,1);CutForceError=zeros(nr,1);
KChange=zeros(nr,1);MassChange=zeros(nr,1);MaximumEquilibriumResidual=zeros(nr,1);
calls=0;k=0;field={'GravityAxialScale','GravityTransverseScale'};
for component=1:2
    for h=options.FiniteDifferenceSteps(:).'
        k=k+1;Component(k)=string(field{component});Step(k)=h;
        cp=cfg;cp.Load.(field{component})=cfg.Load.(field{component})+h;
        sp=lt_assemble_system(model,sections,sectionID,cp);
        rp=evaluateState(sp,external+gamma*sp.FGravity,cp,model,sections,stations,gamma);
        if cfg.Load.(field{component})>=h
            cm=cfg;cm.Load.(field{component})=cfg.Load.(field{component})-h;
            sm=lt_assemble_system(model,sections,sectionID,cm);
            rm=evaluateState(sm,external+gamma*sm.FGravity,cm,model,sections,stations,gamma);
            divisor=2*h;DifferenceRule(k)="central";calls=calls+2;
        else
            sm=system;rm=base;divisor=h;DifferenceRule(k)="forward-at-nonnegative-boundary";calls=calls+1;
        end
        DisplacementError(k)=relativeError(reshape((rp.Displacements-rm.Displacements)/divisor,6,[]),reshape(du(:,component),6,[]));
        EndForceError(k)=relativeError((rp.EndForcesLocal-rm.EndForcesLocal)/divisor,dp(:,:,component));
        CutForceError(k)=relativeError((rp.CutForcesLocal-rm.CutForcesLocal)/divisor,ds(:,:,:,component));
        KChange(k)=max(norm(sp.K-system.K,'fro'),norm(sm.K-system.K,'fro'));
        mp=lt_compute_mass(model,sections,sectionID,cp.Material);
        MassChange(k)=abs(mp-mass);
        MaximumEquilibriumResidual(k)=max(rp.MaximumEquilibriumResidual,rm.MaximumEquilibriumResidual);
    end
end
diagnostic.FiniteDifference=table(Component,Step,DifferenceRule,DisplacementError, ...
    EndForceError,CutForceError,KChange,MassChange,MaximumEquilibriumResidual);
diagnostic.Cost.SystemAssemblies=1+calls;
diagnostic.Cost.BaseSolveRightHandSides=1;
diagnostic.Cost.TangentRightHandSides=2;
diagnostic.Cost.FiniteDifferenceRightHandSides=calls;
end

function state=evaluateState(system,loads,cfg,model,sections,stations,gamma)
[u,audit]=lt_solve_loads(system,loads,cfg);
n=height(model.Elements);ns=numel(stations);
p=zeros(12,n);cuts=zeros(6,n,ns);
Strength=zeros(n,1);Stability=Strength;CompressionForce_N=Strength;
BendingMoment_Nmm=Strength;BendingCriticalLocation_mm=Strength;EndBendingMoment_Nmm=Strength;
for e=1:n
    cache=system.ElementCache{e};
    p(:,e)=lt_recover_element_force_batch(cache,u(cache.Dofs),gamma);
    q=cache.QGravityLocal_N_per_mm*gamma;
    for j=1:ns,cuts(:,e,j)=lt_section_force_at(p(:,e),q,cache.Length,stations(j));end
    check=lt_check_element_batch(p(:,e),sections(cache.SectionID,:), ...
        cache.Length,model.Elements.MemberClass(e),cfg,q);
    Strength(e)=check.Strength;Stability(e)=check.Stability;
    CompressionForce_N(e)=check.CompressionForce_N;
    BendingMoment_Nmm(e)=check.BendingMoment_Nmm;
    BendingCriticalLocation_mm(e)=check.BendingCriticalLocation_mm;
    EndBendingMoment_Nmm(e)=check.EndBendingMoment_Nmm;
end
residual=system.K*u-loads;reactions=zeros(size(residual));
baseDofs=reshape((6*(model.BaseNodes(:)-1)+(1:6)).',[],1);
reactions(baseDofs)=residual(baseDofs);
[bf,bm]=lt_nodal_resultants(reactions,model.Nodes);
[ef,em,fs,ms]=lt_nodal_resultants(loads,model.Nodes);
forceResidual=norm(bf+ef)/fs;momentResidual=norm(bm+em)/ms;
state.MaximumEquilibriumResidual=max(forceResidual,momentResidual);
assert(state.MaximumEquilibriumResidual<=cfg.Analysis.EquilibriumTolerance,'Diagnostic global equilibrium failed.');
state.Displacements=u;
state.EndForcesLocal=p;
state.CutForcesLocal=cuts;
state.FullLoads=loads;
state.Reactions=reactions;
state.BaseForce_N=bf;state.BaseMoment_Nmm=bm;
state.ExternalForce_N=ef;state.ExternalMoment_Nmm=em;
state.TopDisplacement_mm=u(6*(model.MasterNode-1)+(1:3));
state.TopHorizontalDisplacement_mm=norm(state.TopDisplacement_mm(1:2));
state.SolveAudit=audit;
state.MemberTable=table((1:n).',model.Elements.GroupID,Strength,Stability, ...
    CompressionForce_N,BendingMoment_Nmm,BendingCriticalLocation_mm,EndBendingMoment_Nmm, ...
    'VariableNames',{'ElementID','GroupID','Strength','Stability','CompressionForce_N', ...
    'BendingMoment_Nmm','BendingCriticalLocation_mm','EndBendingMoment_Nmm'});
end

function cache=componentCache(cache,component)
if component==1
    cache.FGravityLocal=cache.FGravityAxialLocal;
    cache.QGravityLocal_N_per_mm=cache.QGravityAxialLocal_N_per_mm;
else
    cache.FGravityLocal=cache.FGravityTransverseLocal;
    cache.QGravityLocal_N_per_mm=cache.QGravityTransverseLocal_N_per_mm;
end
cache.ReleaseData.Fh=cache.FGravityLocal(cache.ReleaseData.Released);
end

function value=relativeError(actual,reference)


if isvector(reference)
    scale=max(1,norm(reference,inf));
else
    scale=max(1,max(abs(reshape(reference,size(reference,1),[])),[],2));
end
value=max(abs(actual-reference)./scale,[],'all');
end
