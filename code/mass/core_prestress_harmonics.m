function H=core_prestress_harmonics(E)

sys=beam_assemble(E,E.OriginalIDs);nl=size(E.Cfg.Load.Matrix,1);angles=[0 90 180 270 17.3];
nd=6*size(E.Model.Nodes,1);F=zeros(nd,nl*numel(angles));gamma=zeros(1,size(F,2));
for l=1:nl
 for j=1:numel(angles)
  k=(l-1)*numel(angles)+j;gamma(k)=E.Cfg.Load.Matrix(l,5);
  F(:,k)=lt_external_load_vector(E.Model,E.Cfg.Load.Matrix(l,:),deg2rad(angles(j)))+gamma(k)*sys.FGravity;
 end
end
[U,audit]=lt_solve_loads(sys,F,E.Cfg);ne=numel(sys.ElementCache);P=zeros(ne,2,nl,numel(angles));
for j=1:ne
 c=sys.ElementCache{j};q=beam_recover_linear(c,U(c.Dofs,:),gamma);
 for l=1:nl
  ix=(l-1)*numel(angles)+(1:numel(angles));P(j,1,l,:)=q(1,ix);P(j,2,l,:)=-q(7,ix);
 end
end
A=(P(:,:,:,1)+P(:,:,:,3))/2;B=(P(:,:,:,1)-P(:,:,:,3))/2;C=P(:,:,:,2)-A;
err=zeros(1,2);
for j=4:5
 pred=A+B*cosd(angles(j))+C*sind(angles(j));delta=pred-P(:,:,:,j);err(j-3)=max(abs(delta),[],'all');
end
scale=max(1,max(abs(P),[],'all'));assert(max(err)/scale<1e-10,'study:HarmonicReconstruction');
H=struct('A_N',A,'B_N',B,'C_N',C,'EndpointForces_N',P,'AuditAngles_deg',angles,'MaximumReconstructionError_N',max(err),'MaximumRelativeReconstructionError',max(err)/scale,'StaticResidual',audit.MaximumRelativeResidual,'NumericalPadding_N',1e-10*scale,'SourceCase',E.CaseID,'Connection',E.Connection,'ModelScope','Element-end compressions. Uniform dead gravity makes signed compression linear along each straight subsegment.');
H.ModelIdentity=core_model_identity(E);
end
