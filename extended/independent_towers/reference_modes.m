function reference_modes(root,work)
oldpath=path;
guard=onCleanup(@()path(oldpath));
addpath(fullfile(root,'code','mechanics'),fullfile(root,'code','mass'),fullfile(root,'code','analysis','matlab'));
core_setup_paths(root);
oldthreads=maxNumCompThreads(2);
reset=onCleanup(@()maxNumCompThreads(oldthreads));
jobs=readtable(fullfile(work,'input_manifest.csv'),'TextType','string');
ref=readtable(fullfile(root,'results','mechanics','common_restraint','common_factors.csv'),'TextType','string');
assert(height(jobs)==16);
items=cell(height(jobs),1);
for i=1:height(jobs)
 m=jobs(i,:);
 id=char(m.CaseID);
 k2=m.K2_kNm; k3=m.K3_kNm;
 E=study_mechanics_prepare(root,id,m.Segments,k2,k3);
 ix=ref.CaseID==m.CaseID & ref.Segments==m.Segments & ref.Angle_deg==m.AngleDeg & ...
  ref.K2_kNm==k2 & ref.ForceK2_kNm==k2 & ref.K3_kNm==k3 & ref.ForceK3_kNm==k3;
 assert(nnz(ix)==1);
 alpha=ref.AlphaLower(ix)*(1-1e-8);
 sys=beam_assemble(E,E.OriginalIDs);
 [P,audit]=study_mechanics_reference(E,3,m.AngleDeg);
 assert(audit.MaximumRelativeResidual<1e-7);
 nd=6*size(E.Model.Nodes,1);
 last=nd;
 inner=cell(numel(sys.ElementCache),1);
 for e=1:numel(inner)
  nh=sum(isfinite(sys.ElementCache{e}.Springs));
  inner{e}=last+(1:nh);
  last=last+nh;
 end
 ni=last-nd;
 nr=size(E.Model.Constraint.C,2);
 C=struct('Elements',{sys.ElementCache},'Prestress',P,'InternalDofs',{inner},...
 'TotalDofs',last,'Constraint',blkdiag(E.Model.Constraint.C,speye(ni)),...
 'Active',[find(sys.ActiveReducedDofs(:));nr+(1:ni)']);
 K0=initial_augmented_stability_matrix(C,0);
 D=spdiags(1./sqrt(diag(K0)),0,size(K0,1),size(K0,2));
 K=D*initial_augmented_stability_matrix(C,alpha)*D;
 K=(K+K.')/2;
 [~,flag]=chol(K);
 assert(flag==0);
 [v,l,flag]=eigs(K,1,0,'StartVector',sin((1:size(K,1)).'),'Tolerance',1e-11);
 residual=norm(K*v-l*v)/max(1,norm(K,'fro'));
 assert(l>0 && flag==0 && residual<1e-9);
 vec=zeros(size(C.Constraint,2),1);
 vec(C.Active)=D*v;
 u=C.Constraint*vec;
 nodal=reshape(u(1:nd),6,[]).';
 translation=nodal(:,1:3)/max(vecnorm(nodal(:,1:3),2,2));
 [~,j]=max(abs(translation(:)));
 translation=translation*sign(translation(j));
 count=size(translation,1);
 items{i}=table(repmat(m.Job,count,1),(1:count).',translation(:,1),translation(:,2),translation(:,3),...
 'VariableNames',{'Job','Node','Ux','Uy','Uz'});
 fprintf('%s %d nodes, scaled residual %.6g\n',m.Job,count,residual)
end
writetable(vertcat(items{:}),fullfile(work,'reference_modes.csv'));
end
