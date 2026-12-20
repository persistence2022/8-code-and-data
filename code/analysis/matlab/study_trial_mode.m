function summary=study_trial_mode(root,out,tasks)
if ~isfolder(out),mkdir(out);end
core_setup_paths(root);
base=computation_archive(root,'mass'); f=dir(fullfile(base,'*','completed.json'));assert(numel(f)==48);
ids={'C005_T1';'C005_T4'};key=cell(48,1);
for j=1:48
 p=fullfile(f(j).folder,f(j).name);s=jsondecode(fileread(p));assert(s.CommonQualified);
 ids{j+2,1}=s.CaseID;key{j}=core_file_hash(p);assert(strcmp(fullfile(base,s.CaseID),f(j).folder));
end
assert(numel(unique(ids))==50);
if nargin<3,tasks=1:100;end
assert(all(ismember(tasks,1:100))&&numel(unique(tasks))==numel(tasks));
context=signature(root,ids,key);
cache=fullfile(out,'states',context);if ~isfolder(cache),mkdir(cache);end
rows=cell(4*numel(tasks),1);pos=0;timer=tic;new=0;
for q=tasks(:)'
 id=ids{ceil(q/2)};n=4*(1+(mod(q,2)==0));
 file=fullfile(cache,sprintf('%s_n%d.mat',id,n));
 if isfile(file)&&isfile([file '.sha256'])&&strcmp(strtrim(fileread([file '.sha256'])),core_file_hash(file))
  data=load(file,'part');part=data.part;
 else
  part=solve(root,id,n);part.context=context;new=new+1;
  save(file,'part','-v7');o=fopen([file '.sha256'],'wt');assert(o>=0);fprintf(o,'%s\n',core_file_hash(file));fclose(o);
 end
 assert(strcmp(part.context,context)&&strcmp(part.id,id)&&part.n==n&&numel(part.data)==4);
 rows(pos+(1:4))=part.data;pos=pos+4;
 fprintf('%d %s n=%d, %.2f s\n',q,id,n,toc(timer));
end
assert(strcmp(context,signature(root,ids,key)));
X=struct2table(vertcat(rows{:}));
assert(height(X)==pos&&max(X.EigenResidual)<1e-7);
if numel(tasks)==100,nm='trial_modes.csv';else,nm='trial_modes_subset.csv';end
writetable(X,fullfile(out,nm));
summary=struct('Groups',pos,'Eigenproblems',4*pos,'NewDesignMeshes',new,'MaxResidual',max(X.EigenResidual),...
 'AffineError',max(X.AffineError),'GeometricError',max(X.GeometricError),'MaximumPoleRatio',max(X.PoleAtHH),'ElapsedSeconds',toc(timer));
end

function s=signature(root,ids,hashes)
base=computation_archive(root,'mass');
current=cellfun(@(a)core_file_hash(fullfile(base,a,'completed.json')),ids(3:end),'UniformOutput',false);
assert(isequal(current,hashes));
info=struct('IDs',{ids},'Source',core_file_hash([mfilename('fullpath') '.m']),...
 'Input',{hashes},'StructuralModel',core_mass_context(root),'ArchiveMap',core_file_hash(fullfile(root,'inputs','archive_selection.json')),...
 'Platform',computer,'Runtime',version);
s=study_sha256(jsonencode(info),false);
end

function part=solve(root,id,n)
L=2500;H=25000;corners=[L L;H L;L H;H H];angles=[30 60];tag={'FixedLL','FixedHH'};
E=study_mechanics_prepare(root,id,n,L,L);
T=cell(4,1);P=[];K=cell(4,1);
for j=1:4
 T{j}=prepare_apply_connection(E,struct('Mode','physical','K2_kNm',corners(j,1),'K3_kNm',corners(j,2)));
end
for b=1:2
 for j=1:2
  [v,info]=study_mechanics_reference(T{1+(b-1)*3},3,angles(j));assert(info.MaximumRelativeResidual<1e-7);
  P=[P v(:)];
 end
end
for j=1:4
 A=beam_assemble(T{j},T{j}.OriginalIDs);
 c=layout(T{j},A);
 if j==1
  C=c;
 else
  assert(isequal(c.Constraint,C.Constraint)&&isequal(c.InternalDofs,C.InternalDofs)&&isequal(c.Active,C.Active));
 end
 K{j}=initial_augmented_stability_matrix(c,0);
end
aff=norm((K{1}+K{4})-(K{2}+K{3}),'fro')/norm(K{4},'fro');
assert(aff<1e-12);
[G,rho,err]=work(C,P);
D=spdiags(1./sqrt(diag(K{1})),0,size(K{1},1),size(K{1},1));
for j=1:4
 A=D*K{j}*D;K{j}=(A+A')/2;
end
for i=1:4
 A=D*G{i}*D;G{i}=(A+A')/2;
end
data=cell(4,1);f=zeros(4,4);R=f;checks=zeros(4,1);spectra=zeros(4,1);
for j=1:4
 [U,flag,perm]=chol(K{j},'lower','vector');assert(flag==0);
 for i=1:4
  A=G{i}(perm,perm);
  op=struct('tol',1e-11,'maxit',1500,'disp',0,'p',32,'issym',true,'isreal',true,'v0',sin((1:size(A,1))'));
  [V,B,flag]=eigs(@(x)U\(A*(U'\x)),size(A,1),2,'largestreal',op);
  assert(flag==0);
  [mu,ix]=max(real(diag(B)));assert(mu>0);u=zeros(size(A,1),1);
  u(perm)=U'\V(:,ix);w=G{i}*u;z=K{j}*u;
  gp=u'*w;assert(gp>0);x=D\w;y=D\z;
  res=norm(x-mu*y)/(norm(x)+mu*norm(y));assert(res<1e-7);
  f(i,j)=(u'*z)/gp;
  checks(i)=max(checks(i),res);
  spectra(i)=max(spectra(i),abs(f(i,j)*mu-1));
  R(i,j)=(u'*(K{5-j}*u))/gp;
  if j==2||j==3
   den=(u'*(K{1}*u)+u'*(K{4}*u))/gp;
   assert(abs(f(i,j)+R(i,j)-den)<1e-7*den);
  end
 end
end
for i=1:4
 a=f(i,1);b=f(i,2);c=f(i,3);d=f(i,4);
 g=(a+d)/(b+c)-1;
 assert(all(isfinite(f(i,:)))&&max(f(i,:))*rho(i)<1&&spectra(i)<1e-7);
 assert(R(i,2)+b>=(a+d)*(1-1e-7)&&R(i,3)+c>=(a+d)*(1-1e-7));
 data{i}=struct('CaseID',id,'Angle_deg',angles(mod(i-1,2)+1),'Segments',n,'ForceField',tag{ceil(i/2)},...
  'LL',a,'HL',b,'LH',c,'HH',d,'HLmodeAtLH',R(i,2),'LHmodeAtHL',R(i,3),'Gamma_pct',100*g,...
  'FromHLtoLH_pct',100*(R(i,2)/c-1),'FromLHtoHL_pct',100*(R(i,3)/b-1),...
  'PoleAtHH',d*rho(i),'AffineError',aff,'GeometricError',err(i),'EigenResidual',checks(i),'RayleighError',spectra(i));
end
part=struct('id',id,'n',n,'data',{data});
end

function C=layout(E,A)
ne=numel(A.ElementCache);nd=6*size(E.Model.Nodes,1);
next=nd;inner=cell(ne,1);
for e=1:ne
 nr=nnz(isfinite(A.ElementCache{e}.Springs));inner{e}=next+(1:nr);next=next+nr;
end
ni=next-nd;nr=size(E.Model.Constraint.C,2);
C=struct('Elements',{A.ElementCache},'Prestress',zeros(ne,1),'InternalDofs',{inner},...
 'TotalDofs',next,'Constraint',blkdiag(E.Model.Constraint.C,speye(ni)),...
 'Active',[find(A.ActiveReducedDofs(:));nr+(1:ni)']);
end

function [G,rho,err]=work(C,P)
ne=numel(C.Elements);M=C.Constraint(:,C.Active);G=cell(4,1);err=zeros(4,1);
ii=cell(ne,1);jj=ii;vv=ii;w=ii;L=zeros(ne,1);ei=L;
R=diag([1 -1 1 -1]);iy=[2 6 8 12];iz=[3 5 9 11];
s=[.06943184420297371 .33000947820757187 .6699905217924281 .9305681557970262];
gw=[.1739274225687269 .3260725774312731 .3260725774312731 .1739274225687269];
for e=1:ne
 t=C.Elements{e};l=t.Length;L(e)=l;ei(e)=t.SectionEI;
 h=find(isfinite(t.Springs));Z=[t.T zeros(12,numel(h))];Z(h,:)=0;Z(h,13:end)=eye(numel(h));
 X=Z(iy,:);Y=R*Z(iz,:);
 Q=[36 3*l -36 3*l;3*l 4*l^2 -3*l -l^2;-36 -3*l 36 -3*l;3*l -l^2 -3*l 4*l^2]/(30*l);
 B=[(-6*s+6*s.^2)/l;1-4*s+3*s.^2;(6*s-6*s.^2)/l;-2*s+3*s.^2];
 T=l*B*diag(gw)*B';
 val=X'*Q*X+Y'*Q*Y;other=X'*T*X+Y'*T*Y;
 ids=[t.Dofs(:);C.InternalDofs{e}(:)];[a,b]=ndgrid(ids,ids);
 m=find(val~=0|other~=0);ii{e}=a(m);jj{e}=b(m);
 vv{e}=reshape(val(m),[],1)*P(e,:);w{e}=reshape(other(m),[],1)*P(e,:);
end
i=vertcat(ii{:});j=vertcat(jj{:});X=vertcat(vv{:});Y=vertcat(w{:});d=C.TotalDofs;
rho=max(max(P,0).*L.^2./(4*pi^2*ei),[],1);
for a=1:4
 k=M'*sparse(i,j,X(:,a),d,d)*M;G{a}=(k+k')/2;
 z=M'*sparse(i,j,Y(:,a),d,d)*M;z=(z+z')/2;
 err(a)=norm(G{a}-z,'fro')/norm(G{a},'fro');assert(err(a)<1e-12);
end
end
