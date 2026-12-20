function modal_study(destination,ids)
if nargin<2,ids={'V03_N04_T4','D02_N06_T1','V03_N04_T1','D03_N04_T1'};end
if ~isfolder(destination),mkdir(destination);end
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
prior=path;restorepath=onCleanup(@()path(prior));
addpath(fullfile(root,'code','mechanics'));core_setup_paths(root);
thr=maxNumCompThreads(2);restorethreads=onCleanup(@()maxNumCompThreads(thr));
summary=table;states=table;energies=table;curves=table;lines=table;
for m=1:numel(ids)
 id=char(ids{m});
 [s,z,g,p,h]=example(root,id);
 summary=[summary;s];states=[states;z];energies=[energies;g];curves=[curves;p];lines=[lines;h];
 fprintf('%s: Ritz midpoint %.8f, interpolation maximum %.8f, two-mode error %.8f (%%)\n',id,s.MidBoundPct,s.OptimalLowerPct,s.TwoMidErrorPct);
end
writetable(summary,fullfile(destination,'summary.csv'));
writetable(states,fullfile(destination,'states.csv'));
writetable(energies,fullfile(destination,'member_energy.csv'));
writetable(curves,fullfile(destination,'path.csv'));
writetable(lines,fullfile(destination,'centerlines.csv'));
end

function [s,z,g,p,h]=example(root,id)
n=8;theta=30;L=2500;H=25000;M=(H+L)/2;
E=study_mechanics_prepare(root,id,n,L,L);
[P,audit]=study_mechanics_reference(E,3,theta);
assert(audit.MaximumRelativeResidual<1e-7);
corners=[H L;L H;M M];tags=["HL","LH","M"];
z=table;g=table;h=table;
for j=1:3
 T=prepare_apply_connection(E,struct('Mode','physical','K2_kNm',corners(j,1),'K3_kNm',corners(j,2)));
 sys=beam_assemble(T,T.OriginalIDs);
 c=layout(T,sys);
 if j==1
  C=c;
  G=work(C,P);
 else
  assert(isequal(c.Active,C.Active)&&isequal(c.InternalDofs,C.InternalDofs)&&isequal(c.Constraint,C.Constraint));
 end
 K{j}=initial_augmented_stability_matrix(c,0);
 [r]=shape(T,c,K{j},G,P);
 signatures(:,j)=r.ModeSignatures(:,1);
 factors(j)=r.Factors(1);
 [zz,gg,hh]=post(T,r,tags(j),id);
 z=[z;zz];g=[g;gg];h=[h;hh];
end
aff=norm((K{1}+K{2})/2-K{3},'fro')/norm(K{3},'fro');
assert(aff<1e-12);
N=size(G,1);D=spdiags(1./sqrt(diag(K{3})),0,N,N);
K1=D*K{1}*D;K1=(K1+K1')/2;
K0=D*K{2}*D;K0=(K0+K0')/2;
G=D*G*D;G=(G+G')/2;
[lh,v0,res0]=first(K0,G,D);[hl,v1,res1]=first(K1,G,D);
assert(max(abs([hl lh]./factors(1:2)-1))<1e-7);
W=[v0 v1];
K0r=W'*K0*W;K1r=W'*K1*W;Gr=W'*G*W;
K0r=(K0r+K0r')/2;K1r=(K1r+K1r')/2;Gr=(Gr+Gr')/2;
assert(rcond(K0r+K1r)>1e-10);
[~,vm,resm]=first((K0+K1)/2,G,D);
basis=[W vm];a0=basis'*K0*basis;a1=basis'*K1*basis;g3=basis'*G*basis;
assert(rcond(a0+a1)>1e-10);
path=zeros(21,10);
for j=1:21
 t=(j-1)/20;
 [lam,v,res]=first((1-t)*K0+t*K1,G,D);
 small=(1-t)*K0r+t*K1r;
 [R,flag]=chol(small);assert(flag==0);
 U=R'\Gr/R;fm=1/max(eig((U+U')/2));
 p0=small(1,1)/Gr(1,1);p1=small(2,2)/Gr(2,2);
 assert(fm>=lam*(1-1e-7)&&fm<=min(p0,p1)*(1+1e-7));
 err=100*(lam/((1-t)*lh+t*hl)-1);
 Ar=(1-t)*a0+t*a1;R3=chol((Ar+Ar')/2);U3=R3'\g3/R3;f3=1/max(eig((U3+U3')/2));
 assert(f3>=lam*(1-1e-7)&&f3<=fm*(1+1e-7));
 path(j,:)=[t lam err p0 p1 fm 100*(fm/lam-1) res f3 100*(f3/lam-1)];
 if j==11
  assert(abs(lam/factors(3)-1)<1e-7)
 end
end
p=array2table(path,'VariableNames',{'t','Factor','BoundPct','LHtrial','HLtrial','TwoModeFactor','TwoModeErrorPct','Residual','ThreeModeFactor','ThreeModeErrorPct'});
p=addvars(p,repmat(string(id),21,1),repmat("LL",21,1),'Before',1,'NewVariableNames',{'CaseID','Force'});
A=K1/hl;B=K0/lh;J=A-B;
lo=0;hi=1;left=v0;right=v1;lower=0;peak=NaN;
assert(left'*J*left>0&&right'*J*right<0)
maxres=max([path(:,8);res0;res1;resm]);
for j=1:21
 t=(lo+hi)/2;
 [lam,v,res]=first((1-t)*K0+t*K1,G,D);
 maxres=max(maxres,res);
 rate=lam/((1-t)*lh+t*hl);
 if rate>lower,lower=rate;peak=t;end
 if v'*J*v>0,lo=t;left=v;else,hi=t;right=v;end
end
if left'*G*right<0,right=-right;end
W=[left right];Q=W'*J*W;aa=0;bb=1;
for j=1:55
 f=(aa+bb)/2;v=[1-f;f];
 if v'*Q*v>0,aa=f;else,bb=f;end
end
v=W*v;den=v'*G*v;assert(den>0)
r1=(v'*A*v)/den;r2=(v'*B*v)/den;upper=max(r1,r2);
assert(abs(upper-lower)<1e-7&&abs(r1-r2)<1e-8&&upper>1);
mac=abs(signatures'*signatures).^2;
k=path(11,:);
s=struct('CaseID',string(id),'Segments',n,'LoadCase',3,'AngleDeg',theta,'Force',"LL",...
 'HL',hl,'LH',lh,'Mid',k(2),'EndpointDifferencePct',100*(lh/hl-1),...
 'MAC_HL_LH',mac(1,2),'MAC_HL_M',mac(1,3),'MAC_LH_M',mac(2,3),...
 'MidBoundPct',k(3),'OptimalT',peak,'TL',lo,'TU',hi,'OptimalLowerPct',100*(lower-1),'CommonUpperPct',100*(upper-1),...
 'MidFromHLerrorPct',100*(k(5)/k(2)-1),'MidFromLHerrorPct',100*(k(4)/k(2)-1),...
 'TwoMid',k(6),'TwoMidErrorPct',k(7),'MaxGridTwoErrorPct',max(path(:,7)),...
 'TestMaxTwoPct',max(path([2:10 12:20],7)),'TestMaxThreePct',max(path([2:10 12:20],10)),...
 'TestMedianTwoPct',median(path([2:10 12:20],7)),'TestMedianThreePct',median(path([2:10 12:20],10)),...
 'LargestResidual',max(maxres,max(z.Residual)),'AffineDefect',aff);
s=struct2table(s);
end
function [lam,v,res,mu2]=first(K,G,D)
[L,flag,order]=chol(K,'lower','vector');assert(flag==0);
n=size(K,1);gg=G(order,order);
opt=struct('tol',1e-13,'maxit',2000,'disp',0,'p',56,'issym',true,'isreal',true,'v0',sin((1:n)'));
[V,M,flag]=eigs(@(x)L\(gg*(L'\x)),n,2,'largestreal',opt);
assert(flag==0);
[mu,idx]=max(diag(M));mu2=min(diag(M));assert(mu>0)
v=zeros(n,1);v(order)=L'\V(:,idx);v(order)=L'\(L\(gg*v(order)));v=v/sqrt(v'*G*v);
lam=v'*K*v;u=D\(K*v);w=D\(G*v);
res=norm(u-lam*w)/(norm(u)+lam*norm(w));
assert(res<1e-7&&abs(mu*lam-1)<1e-7,'Modal residual %.8g, reciprocal mismatch %.8g',res,abs(mu*lam-1))
end

function [z,g,h]=post(E,r,tag,id)
ne=height(E.Physical.Elements);n=E.Options.Segments;
classes=["Leg";"Brace";"Crossbar"];cl=classes(E.Physical.Elements.MemberClass);pan=E.Physical.Elements.Panel;
b=r.MaterialBendingEnergy(:,1);den=sum(b);
v2=100*r.MaterialM2Energy(:,1)/den;v3=100*r.MaterialM3Energy(:,1)/den;
bb=100*b/den;ss=100*r.RotationalSpringEnergy(:,1)/den;
gg=100*r.SignedGeometricEnergyCoefficient(:,1)/sum(r.SignedGeometricEnergyCoefficient(:,1));
g=table(repmat(string(id),ne,1),repmat("LL",ne,1),repmat(tag,ne,1),(1:ne)',cl,pan,v2,v3,bb,ss,gg,...
 'VariableNames',{'CaseID','Force','Setting','Member','Class','Panel','M2Pct','M3Pct','BendingPct','SpringToBendingPct','SignedGeoPct'});
i=r.DominantMember(1);
z=table(string(id),"LL",tag,r.Factors(1),r.Factors(2),100*(r.Factors(2)/r.Factors(1)-1),...
 sum(v2),sum(v3),sum(ss),i,cl(i),pan(i),bb(i),sum(bb(cl=="Leg")),sum(bb(cl=="Brace")),sum(bb(cl=="Crossbar")),max(r.EigenResiduals),...
 'VariableNames',{'CaseID','Force','Setting','Factor','SecondFactor','GapPct','M2Pct','M3Pct','SpringToBendingPct','DominantMember','Class','Panel','DominantPct','LegPct','BracePct','CrossbarPct','Residual'});
v=r.FullModes(:,1);sys=beam_assemble(E,E.OriginalIDs);k=6*size(E.Model.Nodes,1);
s=(0:.25:1)';np=4*n+1;stations=linspace(0,1,np)';
Y=zeros(ne*np,6);
for j=1:n*ne
 c=sys.ElementCache{j};l=c.Length;
 hh=find(isfinite(c.Springs));u=c.T*v(c.Dofs);u(hh)=v(k+(1:numel(hh)));k=k+numel(hh);
 el=E.Model.Elements;xi=E.Model.Nodes(el.NodeI(j),:);xj=E.Model.Nodes(el.NodeJ(j),:);
 H=[1-3*s.^2+2*s.^3 l*(s-2*s.^2+s.^3) 3*s.^2-2*s.^3 l*(-s.^2+s.^3)];
 w=[u(1)+(u(7)-u(1))*s,H*u([2 6 8 12]),H*diag([1 -1 1 -1])*u([3 5 9 11])]*c.R;
 pos=(E.Parent(j)-1)*np+mod(j-1,n)*4+(1:5);
 Y(pos,:)=[(xi+s*(xj-xi))/1000,w];
end
assert(k==numel(v));
amp=max(vecnorm(Y(:,4:6),2,2));assert(amp>0);Y(:,4:6)=Y(:,4:6)/amp;
h=table(repmat(string(id),ne*np,1),repmat("LL",ne*np,1),repmat(tag,ne*np,1),repelem((1:ne)',np),repelem(cl,np),repmat(stations,ne,1),...
 Y(:,1),Y(:,2),Y(:,3),Y(:,4),Y(:,5),Y(:,6),...
 'VariableNames',{'CaseID','Force','Setting','Member','Class','Station','X_m','Y_m','Z_m','UX','UY','UZ'});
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
function G=work(C,P)
ne=numel(C.Elements);M=C.Constraint(:,C.Active);
ii=cell(ne,1);jj=ii;vv=ii;
R=diag([1 -1 1 -1]);iy=[2 6 8 12];iz=[3 5 9 11];
for e=1:ne
 t=C.Elements{e};l=t.Length;
 h=find(isfinite(t.Springs));Z=[t.T zeros(12,numel(h))];Z(h,:)=0;Z(h,13:end)=eye(numel(h));
 X=Z(iy,:);Y=R*Z(iz,:);
 Q=[36 3*l -36 3*l;3*l 4*l^2 -3*l -l^2;-36 -3*l 36 -3*l;3*l -l^2 -3*l 4*l^2]/(30*l);
 val=X'*Q*X+Y'*Q*Y;
 ids=[t.Dofs(:);C.InternalDofs{e}(:)];[a,b]=ndgrid(ids,ids);
 mask=find(val~=0);ii{e}=a(mask);jj{e}=b(mask);
 vv{e}=reshape(val(mask),[],1)*P(e);
end
d=C.TotalDofs;G=M'*sparse(vertcat(ii{:}),vertcat(jj{:}),vertcat(vv{:}),d,d)*M;
G=(G+G')/2;
end

function r=shape(E,C,K,G,P)
N=size(K,1);D=spdiags(1./sqrt(diag(K)),0,N,N);
Ks=D*K*D;Gs=D*G*D;
[lam,v,res,mu2]=first((Ks+Ks')/2,(Gs+Gs')/2,D);
V=C.Constraint(:,C.Active)*(D*v);
gp=[.06943184420297371 .33000947820757187 .6699905217924281 .9305681557970262];
gw=[.1739274225687269 .3260725774312731 .3260725774312731 .1739274225687269];
S=diag([1,-1,1,-1]);
ne=numel(C.Elements);nm=height(E.Physical.Elements);
signatures=zeros(ne*12,1);energies=zeros(nm,2);geometric=zeros(nm,1);spring=geometric;axial=0;torsion=0;
for e=1:ne
 c=C.Elements{e};L=c.Length;h=find(isfinite(c.Springs));
 d=c.T*V(c.Dofs);inner=C.InternalDofs{e};rel=d(h)-V(inner);
 d(h)=V(inner);parent=E.Parent(e);
 N=[1-3*gp.^2+2*gp.^3;L*(gp-2*gp.^2+gp.^3);3*gp.^2-2*gp.^3;L*(-gp.^2+gp.^3)].';
 D1=[(-6*gp+6*gp.^2)/L;1-4*gp+3*gp.^2;(6*gp-6*gp.^2)/L;-2*gp+3*gp.^2].';
 D2=[(-6+12*gp)/L^2;(-4+6*gp)/L;(6-12*gp)/L^2;(-2+6*gp)/L].';
 by=d([2 6 8 12]);bz=S*d([3 5 9 11]);
 xyz=c.R'*[d(1)+(d(7)-d(1))*gp;(N*by)';(N*bz)'];
 vals=xyz.*sqrt(L*gw);signatures((e-1)*12+(1:12))=vals(:);
 energies(parent,:)=energies(parent,:)+.5*c.SectionEI*L*gw*((D2*[bz by]).^2);
 geometric(parent)=geometric(parent)+.5*P(e)*L*gw*((D1*by).^2+(D1*bz).^2);
 spring(parent)=spring(parent)+.5*sum(c.Springs(h)'.*rel.^2);
 axial=axial+.5*c.AxialStiffness*(d(1)-d(7))^2;
 torsion=torsion+.5*c.TorsionStiffness*(d(4)-d(10))^2;
end
den=sum(energies,'all')+sum(spring)+axial+torsion;
assert(abs(den/lam*2-1)<1e-7&&abs(sum(geometric)*2-1)<1e-7)
signatures=signatures/norm(signatures);
[~,ix]=max(abs(signatures));if signatures(ix)<0,signatures=-signatures;V=-V;end
total=sum(energies,2);[~,member]=max(total);
r=struct('Factors',[lam;1/mu2],'EigenResiduals',res,'ModeSignatures',signatures,...
 'FullModes',V,'MaterialBendingEnergy',total,'MaterialM2Energy',energies(:,1),'MaterialM3Energy',energies(:,2),...
 'SignedGeometricEnergyCoefficient',geometric,'RotationalSpringEnergy',spring,'DominantMember',member);
end

