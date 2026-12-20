function Q=core_continuous_stability(E,H,protocol)

if nargin<2||isempty(H),H=core_prestress_harmonics(E);end
assert(isfield(H,'ModelIdentity') && strcmp(H.ModelIdentity,core_model_identity(E)),'study:ForceIdentityMismatch','Force harmonics do not match the supplied design and model.');
assert(protocol.AcceptanceFactor>=1,'study:InvalidAcceptanceFactor','The qualification factor must be at least one.');
sys=beam_assemble(E,E.OriginalIDs);ne=numel(sys.ElementCache);nd=6*size(E.Model.Nodes,1);next=nd;inner=cell(ne,1);
for j=1:ne,c=sys.ElementCache{j};inner{j}=next+(1:sum(isfinite(c.Springs)));next=next+numel(inner{j});end
ni=next-nd;nr=size(E.Model.Constraint.C,2);
Ctx=struct('Elements',{sys.ElementCache},'Prestress',zeros(ne,1),'InternalDofs',{inner},'TotalDofs',next,'Constraint',blkdiag(E.Model.Constraint.C,speye(ni)),'Active',[find(sys.ActiveReducedDofs(:));nr+(1:ni)']);
K0=initial_augmented_stability_matrix(Ctx,0);sc=1./sqrt(abs(diag(K0)));D=spdiags(sc,0,numel(sc),numel(sc));[~,flag]=chol(D*K0*D);assert(flag==0);
rows={};nl=size(E.Cfg.Load.Matrix,1);widths=protocol.AngleSectorWidths_deg;rootP=core_sector_prestress_upper(H,1:nl,0,360);
rootPass=test(rootP,0,0,360,0);leaves=true;
if ~rootPass
 for l=1:nl,leaves=visit(l,0,360,1)&&leaves;end
end
T=cell2table(rows,'VariableNames',{'LoadCase_0All','Left_deg','Right_deg','Level','Pass','MinimumScaledCholeskyDiagonal','Failure','MaximumCompression_N'});
Q=struct('ModelIdentity',H.ModelIdentity,'Pass',logical(leaves),'RootBoxPass',logical(rootPass),'AcceptanceFactor',protocol.AcceptanceFactor,'Trials',height(T),'UnresolvedLeafSectors',sum(~T.Pass & T.Level==numel(widths)),...
 'HarmonicRelativeError',H.MaximumRelativeReconstructionError,'StaticResidual',H.StaticResidual,'TrialTable',T,'RootPrestressUpper_N',rootP,'Connection',E.Connection,'Segments',E.Options.Segments,'Scope','A positive result is a numerical sufficient continuous-angle frozen-first-order-stress stability qualification. Failed boxes are unresolved, not physical failure.');
 function pass=visit(l,left,right,level)
  pp=core_sector_prestress_upper(H,l,left,right);pass=test(pp,l,left,right,level);
  if pass||level==numel(widths),return;end
  width=widths(level+1);edges=left:width:right;if edges(end)<right-1e-10,edges=[edges right];end
  pass=true;
  for ii=1:numel(edges)-1,pass=visit(l,edges(ii),edges(ii+1),level+1)&&pass;end
 end
 function pass=test(P,l,left,right,level)
  Ctx.Prestress=P;why='';margin=NaN;
  try
   K=initial_augmented_stability_matrix(Ctx,protocol.AcceptanceFactor);A=D*K*D;[R,flag]=chol((A+A.')/2);pass=flag==0;
   if pass,margin=min(diag(R));else,why='nonpositive-box-energy';end
  catch err
   if ismember(string(err.identifier),["Beam:UnstableInternalBeamMode","Beam:BeamColumnPole"]),pass=false;why=err.identifier;else,rethrow(err);end
  end
  rows(end+1,:)={l,left,right,level,pass,margin,why,max(P)};
 end
end
