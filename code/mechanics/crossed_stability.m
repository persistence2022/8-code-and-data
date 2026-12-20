function [intervals,diagnostics]=crossed_stability(E,fields,compare)
if nargin<3,compare=false;end
sys=beam_assemble(E,E.OriginalIDs);
ne=numel(sys.ElementCache); assert(size(fields,1)==ne && all(isfinite(fields),'all'));
nd=6*size(E.Model.Nodes,1); next=nd; internal=cell(ne,1);
L=zeros(ne,1);EI=L; map=cell(ne,1); indexes=map;
for e=1:ne
 c=sys.ElementCache{e}; h=find(isfinite(c.Springs));
 internal{e}=next+(1:numel(h)); next=next+numel(h);
 L(e)=c.Length; EI(e)=c.SectionEI;
 R=[c.T zeros(12,numel(h))]; R(h,:)=0; R(h,12+(1:numel(h)))=eye(numel(h));
 map{e}=[R([2,6,8,12],:); diag([1,-1,1,-1])*R([3,5,9,11],:)];
 indexes{e}=[c.Dofs(:);internal{e}(:)];
end
ni=next-nd; nr=size(E.Model.Constraint.C,2);
C=struct('Elements',{sys.ElementCache},'Prestress',zeros(ne,1),'InternalDofs',{internal}, ...
 'TotalDofs',next,'Constraint',blkdiag(E.Model.Constraint.C,speye(ni)), ...
 'Active',[find(sys.ActiveReducedDofs(:));nr+(1:ni)']);
K0=initial_augmented_stability_matrix(C,0);
s=1./sqrt(abs(diag(K0))); D=spdiags(s,0,numel(s),numel(s));
Q0=D*K0*D; [~,flag]=chol((Q0+Q0.')/2); assert(flag==0);
rows=cell(ne,1); cols=rows; data=rows;
for e=1:ne
 [rr,cc,v]=find(map{e}); rows{e}=rr+(e-1)*8; cols{e}=indexes{e}(cc); data{e}=v;
end
B=sparse(vertcat(rows{:}),vertcat(cols{:}),vertcat(data{:}),8*ne,next)*C.Constraint(:,C.Active)*D;
a=reshape(1:8*ne,8,[])'; By=B(reshape(a(:,1:4)',[],1),:); Bz=B(reshape(a(:,5:8)',[],1),:);
[ii,jj]=ndgrid(1:4,1:4); ii=ii(:)'+4*(0:ne-1)';jj=jj(:)'+4*(0:ne-1)';
intervals=zeros(size(fields,2),2); diagnostics=[0,0];
for j=1:size(fields,2)
 f=fields(:,j); t0=f.*L.^2./EI;
 if compare && j==1
  C.Prestress=f; trial=min(0.5,5/max([0.1;abs(t0)]));
  A=D*initial_augmented_stability_matrix(C,trial)*D;
  diagnostics(1)=norm(A-matrix_at(trial),'fro')/norm(A,'fro');assert(diagnostics(1)<5e-12);
 end
 lo=0;hi=1;
 while stable(hi)
  lo=hi;hi=hi*2;assert(hi<=256);
 end
 while hi-lo>2e-9*max(1,hi)
  mid=(hi+lo)/2;
  if stable(mid),lo=mid;else,hi=mid;end
 end
 assert(lo>0);intervals(j,:)=[lo hi];
 if compare && j==size(fields,2)
  C.Prestress=f;
  for kk=1:2
   z=intervals(j,kk); A=D*initial_augmented_stability_matrix(C,z)*D;
   diagnostics(2)=max(diagnostics(2),norm(A-matrix_at(z),'fro')/norm(A,'fro'));
   [~,ch]=chol((A+A.')/2); assert((ch==0)==(kk==1));
  end
  assert(diagnostics(2)<5e-12);
 end
end
 function ok=stable(z)
  if any(z*t0>=4*pi^2*(1-1e-12)),ok=false;return;end
  A=matrix_at(z);[~,ch]=chol((A+A.')/2);ok=ch==0;
 end
 function A=matrix_at(z)
  t=z*t0;assert(all(abs(t)<100 & t<4*pi^2*(1-1e-12)));
  F=zeros(ne,3);
  for m=1:3
   v=ones(ne,1)/factorial(m); g=v;
   for l=1:70
    v=v.*(-t)/((m+2*l-1)*(m+2*l));g=g+v;
    if all(abs(v)<eps*max(1,abs(g))),break;end
   end
   F(:,m)=g;
  end
  den=F(:,2).^2-F(:,3).*F(:,1);
  assert(all(abs(den)>1e-12*max(abs(F(:,1))+abs(F(:,2)),abs(F(:,2))+abs(F(:,3))).^2));
  aa=(F(:,1)./den-12).*EI./L.^3;
  bb=(F(:,2)./den-6).*EI./L.^2;
  cc0=((F(:,2)-F(:,3))./den-4).*EI./L;
  dd=(F(:,3)./den-2).*EI./L;
  val=[aa bb -aa bb bb cc0 -bb dd -aa -bb aa -bb bb dd -bb cc0];
  H=sparse(ii(:),jj(:),val(:),4*ne,4*ne);
  A=Q0+By'*H*By+Bz'*H*Bz;
 end
end
