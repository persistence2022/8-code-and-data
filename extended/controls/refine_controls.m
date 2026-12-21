function refine_controls(root,out,tasks)
old=path; guard=onCleanup(@() path(old));
addpath(fullfile(root,'code','mass'),fullfile(root,'code','mechanics'),fullfile(root,'code','analysis','matlab'),fullfile(root,'checks','numerical_checks'),fullfile(root,'checks','mechanism_checks'));
core_setup_paths(root);
oldthreads=maxNumCompThreads(2); restore=onCleanup(@() maxNumCompThreads(oldthreads));
if ~isfolder(out),mkdir(out);end
if nargin<3,tasks=1:16;end
ids={'D04_N03_T1','V03_N04_T1','D04_N03_T4','V03_N04_T4'};
labels={'LL','HL','LH','HH'};
n=8;
for task=tasks
 tic
 id=ids{ceil(task/4)}; j=mod(task-1,4)+1;
 p=readtable(fullfile(root,'extended','polygon',sprintf('p_%s_8_%d.csv',id,j)));
 E=study_mechanics_prepare(root,id,n,p.K2,p.K3);
 harmonics=core_prestress_harmonics(E);assert(harmonics.StaticResidual<1e-7);
 [~,ix]=unique(E.Cfg.Load.Matrix,'rows','stable');assert(numel(ix)==14);
 avg=@(v) reshape(mean(v,2),size(v,1),[]);
 A=avg(harmonics.A_N);B=avg(harmonics.B_N);C=avg(harmonics.C_N);
 [bracket,cells,tstar,rstar]=refine(E,A,B,C,ix,p);
 count=size(cells,1);
 T=table(repmat(string(id),count,1),repmat(n,count,1),repmat(string(labels{j}),count,1),repmat(bracket(1),count,1),repmat(bracket(2),count,1),repmat(rstar,count,1),repmat(tstar,count,1),cells(:,1),cells(:,2),cells(:,3),'VariableNames',{'CaseID','Segments','Setting','Lower','Upper','UpperRow','UpperAngle_deg','CandidateRow','Start_deg','End_deg'});
 writetable(T,fullfile(out,sprintf('sectors_%s_%d.csv',id,j)))
 fprintf('%s %s [%.9f,%.9f] %d at %.6f deg %d sectors %.2f s\n',id,labels{j},bracket,rstar,tstar,count,toc)
end
end

function [bracket,cells,tstar,rstar]=refine(E,GA,GB,GC,ix,p)
sys=beam_assemble(E,E.OriginalIDs);
ne=numel(sys.ElementCache); assert(size(GA,1)==ne && all(isfinite(GA),'all'));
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

tstar=p.InnerAngle; rstar=p.InnerRow;
lo=p.OuterLower*(1-1e-7);hi=p.InnerUpper*(1+1e-7);
assert(~test(rstar,tstar,1,hi))
[th,r]=ndgrid(0:15:345,ix); alive=true(size(th));
for k=1:numel(ix)
 assert(test(ix(k),0,0,hi))
 for h=1:24
  alive(h,k)=~test(ix(k),th(h,k)+7.5,secd(7.5),hi);
 end
end
flank=alive|circshift(alive,1,1)|circshift(alive,-1,1);
cells=[r(flank) th(flank) th(flank)+15];
for it=1:6
 a=cells(:,2); b=cells(:,3); mids=(a+b)/2;
 for j=1:numel(mids)
  row=cells(j,1); theta=mids(j);
  if ~test(row,theta,1,hi)
   zlo=lo; zhi=hi;
   while zhi-zlo>1e-8*zhi
    z=(zlo+zhi)/2;
    if test(row,theta,1,z), zlo=z; else, zhi=z; end
   end
   hi=zhi; tstar=theta; rstar=row;
  end
 end
 next=[cells(:,1) a mids;cells(:,1) mids b]; keep=true(size(next,1),1);
 for j=1:size(next,1)
  keep(j)=~positive(next(j,:),hi*(1+1e-7));
 end
 cells=next(keep,:);
 assert(~isempty(cells));
end
cells=sortrows(cells);
high=hi;
while high-lo>1e-7*high
 z=(lo+high)/2; ok=true;
 for j=1:size(cells,1)
  if ~positive(cells(j,:),z), ok=false; break; end
 end
 if ok,lo=z;else,high=z;end
end
assert(all(arrayfun(@(j)positive(cells(j,:),lo),1:size(cells,1))))
assert(~test(rstar,tstar,1,hi))
assert(any(cells(:,1)==rstar & cells(:,2)<=tstar & cells(:,3)>=tstar))
bracket=[lo hi];
 function ok=positive(c,z)
  row=c(1); left=c(2); right=c(3);
  ok=test(row,(left+right)/2,secd((right-left)/2),z) && test(row,left,1,z) && test(row,right,1,z);
 end
 function ok=test(row,theta,radius,z)
  f=GA(:,row)+radius*(GB(:,row)*cosd(theta)+GC(:,row)*sind(theta));
  t0=f.*L.^2./EI;
  if any(z*t0>=4*pi^2*(1-1e-12)),ok=false;return;end
  K=matrix_at(z,t0);[~,ch]=chol((K+K.')/2);ok=ch==0;
 end
 function A=matrix_at(z,t0)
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
