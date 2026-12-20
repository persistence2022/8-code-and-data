function modal_work(root,out)
if ~isfolder(out),mkdir(out);end
old=path;guard=onCleanup(@()path(old));
addpath(fullfile(root,'code','mass'),fullfile(root,'code','mechanics'),fullfile(root,'code','analysis','matlab'),fullfile(root,'checks','numerical_checks'),fullfile(root,'checks','mechanism_checks'));
core_setup_paths(root);
nt=maxNumCompThreads(2);restore=onCleanup(@()maxNumCompThreads(nt));
L=2500;H=25000;
t=readtable(fullfile(root,'results','mass_analysis','qualified_designs.csv'),'TextType','string');assert(height(t)==48)
[valid,j0]=ismember(["D02_N06_T1","D03_N04_T1","V03_N04_T1","V03_N04_T4"],t.CaseID);assert(all(valid))
order=[j0 setdiff(1:48,j0)];s={};members={};tic
for k=order
 id=char(t.CaseID(k));base=study_mechanics_prepare(root,id,8,L,L);
 HL=prepare_apply_connection(base,struct('Mode','physical','K2_kNm',H,'K3_kNm',L));
 LH=prepare_apply_connection(base,struct('Mode','physical','K2_kNm',L,'K3_kNm',H));
 sys=beam_assemble(base,base.OriginalIDs);
 for theta=[30 60]
  p0=study_mechanics_reference(base,3,theta);r=work_spectrum(base,p0,1);
  for axis=[2 3]
   if axis==2,E=HL;else,E=LH;end
   p1=study_mechanics_reference(E,3,theta);
   r1=work_spectrum(E,p0,1);
   [b,du]=weights(E,beam_assemble(E,E.OriginalIDs),r1.FullModes(:,1));
   W=sum(p0.*b);assert(abs(W/sum(r1.SignedGeometricEnergyCoefficient(:,1))-1)<1e-8)
   delta=accumarray(base.Parent,(p1-p0).*b)/W;
   gain=r1.Factors(1)/r.Factors(1)-1;eta=sum(delta);
   assert(eta>-1)
   upper=r1.Factors(1)/(1+eta);
   [v,j]=max(delta);cl=base.Physical.Elements.MemberClass;
   dp=accumarray(base.Parent,(p1-p0),[],@mean)/1000;
   p=accumarray(base.Parent,p0,[],@mean)/1000;
   s(end+1,:)={id,theta,axis,r.Factors(1),r1.Factors(1),100*gain,100*eta,upper,j,cl(j),100*v,p(j),dp(j),r1.EigenResiduals(1),abs(r.ModeSignatures(:,1)'*r1.ModeSignatures(:,1))^2};
   if ismember(k,j0)
    for m=1:numel(delta)
     members(end+1,:)={id,theta,axis,m,cl(m),p(m),dp(m),100*delta(m),100*r1.MaterialBendingEnergy(m,1)/sum(r1.MaterialBendingEnergy(:,1))};
    end
   end
  end
 end
 fprintf('%s in %.1f s\n',id,toc)
 if mod(height(s),16)==0
  writetable(cell2table(s,'VariableNames',{'CaseID','Angle','Axis','RitzLL','RitzFixed','FixedGainPct','GeometricPct','UpperFactor','Member','Class','MemberWorkPct','MeanP0_kN','MeanDeltaP_kN','Residual','MAC'}),fullfile(out,'readapted.csv'))
  writetable(cell2table(members,'VariableNames',{'CaseID','Angle','Axis','Member','Class','MeanP0_kN','MeanDeltaP_kN','WorkPct','BendingPct'}),fullfile(out,'readapted_members.csv'))
 end
end
end
function [b,du]=weights(E,sys,f)
ne=numel(sys.ElementCache);nd=6*size(E.Model.Nodes,1);
b=zeros(ne,1);du=zeros(height(E.Physical.Elements),2);
for j=1:ne
 c=sys.ElementCache{j};h=find(isfinite(c.Springs));ix=nd+(1:numel(h));nd=nd+numel(h);
 v=c.T*f(c.Dofs);rel=v(h)-f(ix);v(h)=f(ix);
 for k=1:numel(h)
  ax=mod(h(k)-1,6)+1;
  if ax>=5
   du(E.Parent(j),ax-4)=du(E.Parent(j),ax-4)+4.5*c.Springs(h(k))*rel(k)^2;
  end
 end
 L=c.Length;Q=[36 3*L -36 3*L;3*L 4*L^2 -3*L -L^2;-36 -3*L 36 -3*L;3*L -L^2 -3*L 4*L^2]/(30*L);
 y=v([2 6 8 12]);z=v([3 5 9 11]).*[1;-1;1;-1];
 b(j)=0.5*(y'*Q*y+z'*Q*z);
end
assert(nd==numel(f)&&all(b>=-1e-20))
end
function r=work_spectrum(E,P,nm,exact)



if nargin<3,nm=6;end
sys=beam_assemble(E,E.OriginalIDs);ne=numel(sys.ElementCache);nd=6*size(E.Model.Nodes,1);
assert(numel(P)==ne&&all(isfinite(P)),'study:PrestressSize','Signed segment field must be finite and mesh-compatible.');
next=nd;inner=cell(ne,1);
for e=1:ne,nh=nnz(isfinite(sys.ElementCache{e}.Springs));inner{e}=next+(1:nh);next=next+nh;end
nr=size(E.Model.Constraint.C,2);ni=next-nd;
C=struct('Elements',{sys.ElementCache},'Prestress',P(:),'InternalDofs',{inner},...
 'TotalDofs',next,'Constraint',blkdiag(E.Model.Constraint.C,speye(ni)),...
 'Active',[find(sys.ActiveReducedDofs(:));nr+(1:ni)']);
K=initial_augmented_stability_matrix(C,0);ii=[];jj=[];gg=[];mm=[];
gp=[.06943184420297371 .33000947820757187 .6699905217924281 .9305681557970262];
gw=[.1739274225687269 .3260725774312731 .3260725774312731 .1739274225687269];
S=diag([1,-1,1,-1]);localMaps=cell(ne,1);hermite=cell(ne,1);bending=cell(ne,1);
for e=1:ne
 c=sys.ElementCache{e};L=c.Length;h=find(isfinite(c.Springs));J=eye(12);B=J(:,h);J(:,h)=0;Z=[J*c.T B];
 N=[1-3*gp.^2+2*gp.^3; L*(gp-2*gp.^2+gp.^3);3*gp.^2-2*gp.^3;L*(-gp.^2+gp.^3)].';
 D=[(-6*gp+6*gp.^2)/L;1-4*gp+3*gp.^2;(6*gp-6*gp.^2)/L;-2*gp+3*gp.^2].';
 D2=[(-6+12*gp)/L^2;(-4+6*gp)/L;(6-12*gp)/L^2;(-2+6*gp)/L].';
 Gp=P(e)*L*(D.'*diag(gw)*D);Ge=zeros(12);Ge([2 6 8 12],[2 6 8 12])=Gp;Ge([3 5 9 11],[3 5 9 11])=S*Gp*S;
 Me=zeros(12);H=zeros(12,12);
 for j=1:4
  A=zeros(3,12);A(1,[1 7])=[1-gp(j),gp(j)];A(2,[2 6 8 12])=N(j,:);A(3,[3 5 9 11])=N(j,:)*S;
  Me=Me+L*gw(j)*(A.'*A);H(3*j-2:3*j,:)=sqrt(L*gw(j))*c.R.'*A;
 end
 ids=[c.Dofs(:);inner{e}(:)];[cc,rr]=meshgrid(ids,ids);g=Z.'*Ge*Z;m=Z.'*Me*Z;
 ii=[ii;rr(:)];jj=[jj;cc(:)];gg=[gg;g(:)];mm=[mm;m(:)];
 localMaps{e}=Z;hermite{e}=H;bending{e}=D2;
end
Ga=sparse(ii,jj,gg,next,next);Ma=sparse(ii,jj,mm,next,next);
G=C.Constraint.'*Ga*C.Constraint;G=G(C.Active,C.Active);G=(G+G.')/2;
M=C.Constraint.'*Ma*C.Constraint;M=M(C.Active,C.Active);M=(M+M.')/2;
scale=1./sqrt(diag(K));D=spdiags(scale,0,numel(scale),numel(scale));Ks=D*K*D;Gs=D*G*D;
op=struct('tol',1e-13,'maxit',2000,'disp',0,'p',max(56,2*nm+1));
op.v0=sin((1:size(K,1))');[V,U,flag]=eigs(Gs,Ks,nm,'largestreal',op);
assert(flag==0,'study:SpectralConvergence','Generalized eigensolver did not converge.');
[mu,order]=sort(real(diag(U)),'descend');V=V(:,order);assert(all(mu>0),'study:InsufficientPositiveRoots','Requested roots must be positive.');
q=D*V;signatures=zeros(ne*12,nm);energies=zeros(height(E.Physical.Elements),nm,2);geometric=zeros(height(E.Physical.Elements),nm);spring=geometric;
residual=zeros(nm,1);
for j=1:nm
 den=sqrt(q(:,j).'*M*q(:,j));assert(den>0);q(:,j)=q(:,j)/den;
 residual(j)=norm(G*q(:,j)-mu(j)*K*q(:,j))/max(eps,norm(G*q(:,j))+abs(mu(j))*norm(K*q(:,j)));
end
reduced=zeros(size(C.Constraint,2),nm);reduced(C.Active,:)=q;full=C.Constraint*reduced;
for e=1:ne
 c=sys.ElementCache{e};ids=[c.Dofs(:);inner{e}(:)];d=localMaps{e}*full(ids,:);parent=E.Parent(e);
 signatures((e-1)*12+(1:12),:)=hermite{e}*d;
 by=bending{e}*d([2 6 8 12],:);bz=bending{e}*S*d([3 5 9 11],:);
 energies(parent,:,1)=energies(parent,:,1)+.5*c.SectionEI*c.Length*(gw*(bz.^2));
 energies(parent,:,2)=energies(parent,:,2)+.5*c.SectionEI*c.Length*(gw*(by.^2));
 h=find(isfinite(c.Springs));rel=c.T*full(c.Dofs,:);rel=rel(h,:)-full(inner{e},:);
 spring(parent,:)=spring(parent,:)+.5*sum(c.Springs(h).'.*(rel.^2),1);

 L=c.Length;D1=[(-6*gp+6*gp.^2)/L;1-4*gp+3*gp.^2;(6*gp-6*gp.^2)/L;-2*gp+3*gp.^2].';
 sy=D1*d([2 6 8 12],:);sz=D1*S*d([3 5 9 11],:);
 geometric(parent,:)=geometric(parent,:)+.5*P(e)*L*(gw*(sy.^2+sz.^2));
end
for j=1:nm,[~,ix]=max(abs(signatures(:,j)));if signatures(ix,j)<0,signatures(:,j)=-signatures(:,j);full(:,j)=-full(:,j);end,end
total=sum(energies,3);[dominance,member]=max(total,[],1);class=E.Physical.Elements.MemberClass(member);
fractions=total./sum(total,1);classFrac=zeros(3,nm);
for c=1:3,classFrac(c,:)=sum(fractions(E.Physical.Elements.MemberClass==c,:),1);end
r=struct('Factors',1./mu,'EigenResiduals',residual,'Flag',flag,'ModeSignatures',signatures,...
 'FullModes',full,'MaterialBendingEnergy',total,'MaterialM2Energy',energies(:,:,1),'MaterialM3Energy',energies(:,:,2),...
 'SignedGeometricEnergyCoefficient',geometric,'RotationalSpringEnergy',spring,'DominantMember',member,...
 'DominantClass',class(:).','DominantMemberFraction',dominance./sum(total,1),'ClassBendingFraction',classFrac,...
 'GlobalM2BendingFraction',sum(energies(:,:,1),1)./sum(total,1),...
 'Metric','Integral of global centerline translation dot product along numerical segments, 4-point Gauss, fixed geometry and mesh; no per-state stiffness scaling.',...
 'Scope','Cubic Hermite signed-prestress Rayleigh-Ritz spectrum. Primary threshold remains independently computed exact stability-function result.');
assert(max(residual)<1e-7,'study:SpectralResidual','Generalized eigen residual exceeds declared tolerance.');
end
