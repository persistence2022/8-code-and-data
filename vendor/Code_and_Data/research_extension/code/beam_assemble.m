function sys=beam_assemble(E,ids,P)
model=E.Model;cfg=E.Cfg;n=height(model.Elements);nd=6*size(model.Nodes,1);
if nargin<3,P=zeros(n,1);end
ii=zeros(144*n,1);jj=ii;vv=ii;fg=zeros(nd,1);fi=fg;cache=cell(n,1);
for j=1:n
 z=(j-1)*144+(1:144);
 if isfield(E,'LinearCache')
  ref=E.LinearCache{j};el=beam_element_from_reference(ref,P(j));dofs=ref.Dofs;
  ii(z)=E.MatrixRows(z);jj(z)=E.MatrixColumns(z);
 else
  row=model.Elements(j,:);sid=ids(row.GroupID);s=E.Sections(sid,:);
  bow=[0,0,0];if isfield(E,'BowData'),bow=E.BowData(j,:);end
  el=beam_element(model.Nodes(row.NodeI,:),model.Nodes(row.NodeJ,:),s,cfg.Material,E.Springs(j,:),P(j),bow);
  dofs=lt_element_dofs(row.NodeI,row.NodeJ);[cols,rows]=meshgrid(dofs,dofs);ii(z)=rows(:);jj(z)=cols(:);
  el.Dofs=dofs;el.SectionID=sid;el.GroupID=row.GroupID;
 end
 vv(z)=el.KGlobal(:);fg(dofs)=fg(dofs)+el.FGravityGlobal;
 fi(dofs)=fi(dofs)+el.FImperfectionGlobal;
 cache{j}=el;
end
K=sparse(ii,jj,vv,nd,nd);K=(K+K.')/2;C=model.Constraint.C;Kr=C.'*K*C;
[active,audit]=lt_identify_active_reduced_dofs(Kr,cfg);Ka=Kr(active,active);
scale=1./sqrt(abs(diag(Ka)));D=spdiags(scale,0,numel(scale),numel(scale));Ks=D*Ka*D;
[U,flag]=chol((Ks+Ks.')/2);assert(flag==0,'Beam:UnstableInitialStress','Constrained initial-stress operator is not positive definite.');
sys=struct('K',K,'Constraint',model.Constraint,'KReduced',Kr,'KActive',Ka,'KScaled',Ks,...
 'ActiveReducedDofs',active,'ScalingMatrix',D,'CholeskyFactor',U,'ElementCache',{cache},'FGravity',fg,...
 'DofAudit',audit,'CharacteristicLength_mm',max(1,norm(max(model.Nodes)-min(model.Nodes))),...
 'PositiveDefinite',true,'MinimumScaledCholeskyDiagonal',min(diag(U)),'FImperfection',fi,...
 'AssemblyRows',ii,'AssemblyColumns',jj);
end
