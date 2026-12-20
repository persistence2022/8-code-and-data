function r=prepare_stability_from_E(E,loadCase,angleDeg,prescribedPrestress)




options=E.Options;caseID=E.CaseID;ids=E.OriginalIDs;sys0=beam_assemble(E,ids);
gamma=E.Cfg.Load.Matrix(loadCase,5);
f=lt_external_load_vector(E.Model,E.Cfg.Load.Matrix(loadCase,:),deg2rad(angleDeg))+gamma*sys0.FGravity;
[u0,solveAudit]=lt_solve_loads(sys0,f,E.Cfg);ne=numel(sys0.ElementCache);P=zeros(ne,1);
nd=6*size(E.Model.Nodes,1);next=nd;inner=cell(ne,1);
for e=1:ne
 c=sys0.ElementCache{e};p=beam_recover_linear(c,u0(c.Dofs),gamma);P(e)=(p(1)-p(7))/2;
 nh=sum(isfinite(c.Springs));inner{e}=next+(1:nh);next=next+nh;
end
selfConsistentPrestress=P;
if nargin>=4 && ~isempty(prescribedPrestress)
 assert(isnumeric(prescribedPrestress)&&isreal(prescribedPrestress)&&numel(prescribedPrestress)==ne&&all(isfinite(prescribedPrestress(:))),'study:InvalidPrestress');
 P=prescribedPrestress(:);
end
ni=next-nd;nr=size(E.Model.Constraint.C,2);
C=struct('Elements',{sys0.ElementCache},'Prestress',P,'InternalDofs',{inner},...
 'TotalDofs',next,'Constraint',blkdiag(E.Model.Constraint.C,speye(ni)),...
 'Active',[find(sys0.ActiveReducedDofs(:));nr+(1:ni)']);
K0=initial_augmented_stability_matrix(C,0);nq=nnz(sys0.ActiveReducedDofs);
if ni>0
 Kcond=K0(1:nq,1:nq)-K0(1:nq,nq+1:end)*(K0(nq+1:end,nq+1:end)\K0(nq+1:end,1:nq));
else,Kcond=K0;end
err0=norm(Kcond-sys0.KActive,'fro')/norm(sys0.KActive,'fro');
assert(err0<1e-10,'Lattice:AugmentedCondensationMismatch','Augmented versus condensed zero-load operator relative error %.12g.',err0);
r=core_bracket_stability(@(alpha)initial_augmented_stability_matrix(C,alpha));
z=zeros(size(C.Constraint,2),1);z(C.Active)=r.ReducedMode;full=C.Constraint*z;
nodal=reshape(full(1:nd),6,[]).';normalizer=max(vecnorm(nodal(:,1:3),2,2));
assert(normalizer>0);nodal=nodal/normalizer;full=full/normalizer;
physicalNodes=1:size(E.Physical.Nodes,1);nphysical=numel(physicalNodes);
r.CaseID=char(caseID);r.Options=options;r.LoadCase=loadCase;r.AngleDeg=angleDeg;
r.ReferenceMass_kg=sum(E.Physical.Elements.Length_mm.*E.Sections.Area_mm2(ids(E.Physical.Elements.GroupID)))*E.Cfg.Material.Density;
r.PhysicalMemberCount=height(E.Physical.Elements);r.NumericalElementCount=height(E.Model.Elements);
r.PhysicalChordTotal_mm=sum(E.Physical.Elements.Length_mm);r.AugmentedCondensationRelativeError=err0;
r.FirstOrderSolveResidual=solveAudit.MaximumRelativeResidual;r.ReferencePrestress_N=P;
r.SelfConsistentReferencePrestress_N=selfConsistentPrestress;r.Connection=E.Connection;
basis=zeros(size(C.Constraint,2),size(r.ReducedModeBasis,2));basis(C.Active,:)=r.ReducedModeBasis;fb=C.Constraint*basis;
r.NormalizedNodalModeBasis=zeros(size(nodal,1),6,size(fb,2));
for j=1:size(fb,2),nj=reshape(fb(1:nd,j),6,[]).';den=max(vecnorm(nj(:,1:3),2,2));r.NormalizedNodalModeBasis(:,:,j)=nj/den;end
r.NodeCoordinates_mm=E.Model.Nodes;r.NormalizedNodalMode=nodal;r.NormalizedAugmentedMode=full;
r.SectionIDs=ids;r.PhysicalConnectivity=[E.Physical.Elements.NodeI,E.Physical.Elements.NodeJ];
r.PhysicalMemberClass=E.Physical.Elements.MemberClass;


np=height(E.Physical.Elements);modalMax=zeros(np,1);relativeMax=modalMax;energy=modalMax;energyM2=modalMax;energyM3=modalMax;energySpring=modalMax;
sampleRows=[];stations=linspace(0,1,33);
for e=1:ne
 c=sys0.ElementCache{e};h=find(isfinite(c.Springs));J=eye(12);B=J(:,h);J(:,h)=0;
 d=J*c.T*full(c.Dofs)+B*full(inner{e});
 plane=beam_beamcolumn_plane(c.SectionEI,c.Length,r.ModeEvaluationFactor*P(e),0);
 [vy,my]=beam_plane_fields(plane,d([2,6,8,12]),stations);
 [vz,mz]=beam_plane_fields(plane,d([3,5,9,11]).*[1;-1;1;-1],stations);
 displacement=c.R.'*[d(1)+(d(7)-d(1))*stations;vy;vz];
 ni0=E.Model.Elements.NodeI(e);nj0=E.Model.Elements.NodeJ(e);
 xyz=E.Model.Nodes(ni0,:).'+(E.Model.Nodes(nj0,:)-E.Model.Nodes(ni0,:)).'*stations;
 parent=E.Parent(e);pa=E.Physical.Elements.NodeI(parent);pb=E.Physical.Elements.NodeJ(parent);
 chord=E.Model.Nodes(pb,:)-E.Model.Nodes(pa,:);s=((xyz-E.Model.Nodes(pa,:).').'*chord.')/dot(chord,chord);
 base=nodal(pa,1:3).'+(nodal(pb,1:3)-nodal(pa,1:3)).'*s.';
 rel=displacement-base;rel=rel-chord.'*(chord*rel)/dot(chord,chord);
 modalMax(parent)=max(modalMax(parent),max(vecnorm(displacement,2,1)));
 relativeMax(parent)=max(relativeMax(parent),max(vecnorm(rel,2,1)));
 energy(parent)=energy(parent)+trapz(stations,(my.^2+mz.^2)/c.SectionEI)*c.Length/2;
 energyM2(parent)=energyM2(parent)+trapz(stations,mz.^2/c.SectionEI)*c.Length/2;
 energyM3(parent)=energyM3(parent)+trapz(stations,my.^2/c.SectionEI)*c.Length/2;
 localJoint=c.T*full(c.Dofs);relativeRotation=localJoint(h)-full(inner{e});
 energySpring(parent)=energySpring(parent)+.5*sum(c.Springs(h).'.*relativeRotation.^2);
 sampleRows=[sampleRows;repmat([parent,e],numel(stations),1),stations.',xyz.',displacement.'];
end
r.MemberModeSummary=table((1:np)',E.Physical.Elements.MemberClass,E.Physical.Elements.Length_mm,...
 modalMax,relativeMax,energy,energy/sum(energy),'VariableNames',{'MemberID','MemberClass','PhysicalLength_mm',...
 'MaximumTranslationMode','MaximumTransverseModeRelativeToChord','MaterialBendingEnergy','BendingEnergyFraction'});
r.MemberModeSummary.MaterialBendingEnergyM2=energyM2;r.MemberModeSummary.MaterialBendingEnergyM3=energyM3;
r.MemberModeSummary.RotationalSpringEnergy=energySpring;
r.PositiveMaterialBendingEnergy=sum(energy);r.PositiveRotationalSpringEnergy=sum(energySpring);
r.GlobalM2BendingFraction=sum(energyM2)/sum(energy);r.GlobalM3BendingFraction=sum(energyM3)/sum(energy);
r.LocalAxesNote='M2: local-z deflection/local-y rotation; M3: local-y deflection/local-z rotation. Fractions use positive material bending energy only.';
r.ModeShapeSamples=array2table(sampleRows,'VariableNames',{'PhysicalMember','NumericalElement','Station','X_mm','Y_mm','Z_mm','ModeX','ModeY','ModeZ'});
[~,r.DominantModeMember]=max(energy);r.DominantModeMemberClass=E.Physical.Elements.MemberClass(r.DominantModeMember);
r.DominantMemberBendingEnergyFraction=max(energy)/sum(energy);
rows=cell(0,7);legIDs=find(E.Physical.Elements.MemberClass==1);
for node=1:nphysical
 touch=legIDs(E.Physical.Elements.NodeI(legIDs)==node|E.Physical.Elements.NodeJ(legIDs)==node);
 if numel(touch)~=2,continue;end
 pair=[E.Physical.Elements.NodeI(touch),E.Physical.Elements.NodeJ(touch)];ends=pair(pair~=node);
 a=E.Model.Nodes(ends(1),:);b=E.Model.Nodes(ends(2),:);x=E.Model.Nodes(node,:);v=b-a;
 s=dot(x-a,v)/dot(v,v);straightResidual=norm(x-(a+s*v));
 if straightResidual>1e-7*max(1,norm(v)),continue;end
 def=nodal(node,1:3)-((1-s)*nodal(ends(1),1:3)+s*nodal(ends(2),1:3));
 transverse=def-dot(def,v)/dot(v,v)*v;
 rows(end+1,:)={node,x(3),ends(1),ends(2),s,norm(transverse),norm(nodal(node,1:3))};
end
r.CollinearLegJointModes=cell2table(rows,'VariableNames',{'Node','Elevation_mm','EndA','EndB',...
 'InterpolationFraction','RelativeTransverseMode','AbsoluteTranslationMode'});
r.Interpretation=['All consecutive collinear leg joints are reported; this includes physical mid-panel ',...
 'supports and panel boundaries. No node is declared an effective buckling support merely from connectivity. ',...
 'Mode displacement is normalized by the maximum translation over all numerical nodes.'];
r=rmfield(r,{'ReducedMode','ReducedModeBasis'});
end
