function receipt=check_continuous_stability(dest)

root=fileparts(fileparts(fileparts(mfilename('fullpath'))));addpath(fullfile(root,'code','mechanics'));core_setup_paths(root);addpath(fullfile(root,'code','mass'));
if nargin<1||isempty(dest),dest=fullfile(root,'results','independent_diagnostics',char(java.util.UUID.randomUUID));end
if ~isfolder(dest),mkdir(dest);end

names={'D01_N06_T1','D01_N06_T4'};angles=[11.7 53.2 128.9 225.1 347.6];rows=cell(0,9);details={};
for ii=1:2
 in=load(fullfile(root,'checks','mass',[names{ii} '_harmonic_box.mat']));H=in.H;Q=in.Q;opt=beam_default_options();opt.Segments=Q.Segments;opt.ComputeFatigue=false;opt.SwayRatio=0;opt.BowRatio=0;
 E=prepare_prepare_design(in.cfg,in.ids,opt,H.Connection);sys=beam_assemble(E,E.OriginalIDs);nl=size(E.Cfg.Load.Matrix,1);ne=numel(sys.ElementCache);nd=6*size(E.Model.Nodes,1);F=zeros(nd,nl*numel(angles));gamma=zeros(1,size(F,2));

 for l=1:nl,for j=1:numel(angles)
  k=(l-1)*numel(angles)+j;lr=E.Cfg.Load.Matrix(l,:);a=deg2rad(angles(j));gamma(k)=lr(5);F(:,k)=gamma(k)*sys.FGravity;d=6*(E.Model.MasterNode-1)+(1:6);F(d,k)=F(d,k)+[lr(3)*cos(a);lr(3)*sin(a);lr(4);-lr(1)*sin(a);lr(1)*cos(a);lr(2)];
 end,end
 [U,audit]=lt_solve_loads(sys,F,E.Cfg);P=zeros(ne,2,nl,numel(angles));
 for e=1:ne,c=sys.ElementCache{e};p=beam_recover_linear(c,U(c.Dofs,:),gamma);for l=1:nl,ix=(l-1)*numel(angles)+(1:numel(angles));P(e,1,l,:)=p(1,ix);P(e,2,l,:)=-p(7,ix);end,end
 delta=0;violation=-Inf;scale=max(1,max(abs(P),[],'all'));
 for j=1:numel(angles),pred=H.A_N+H.B_N*cosd(angles(j))+H.C_N*sind(angles(j));delta=max(delta,max(abs(pred-P(:,:,:,j)),[],'all'));end
 T=Q.TrialTable;boxerror=0;cover=true;
 for z=1:height(T)
  ls=T.LoadCase_0All(z);if ls==0,ls=1:nl;end
  independent=zeros(ne,1);
  for e=1:ne
   best=-Inf;
   for l=ls,for ep=1:2
    a=H.A_N(e,ep,l);b=H.B_N(e,ep,l);c=H.C_N(e,ep,l);left=T.Left_deg(z);right=T.Right_deg(z);points=[left right];station=atan2(c,b)*180/pi;
    for turn=-1:2,s=station+360*turn;if s>=left&&s<=right,points(end+1)=s;end,end
    best=max(best,max(a+b*cos(points*pi/180)+c*sin(points*pi/180)));
   end,end
   independent(e)=max(0,best+H.NumericalPadding_N);
  end
  actual=core_sector_prestress_upper(H,ls,T.Left_deg(z),T.Right_deg(z));boxerror=max(boxerror,max(abs(actual-independent)));
  for l=ls,for j=1:numel(angles)
   if angles(j)>=T.Left_deg(z)&&angles(j)<=T.Right_deg(z)
    endpoints=P(:,:,l,j);violation=max(violation,max(endpoints-independent,[],'all'));
    for s=[.1 .33 .71 .9],interior=(1-s)*endpoints(:,1)+s*endpoints(:,2);violation=max(violation,max(interior-independent));end
   end
  end,end
 end
 for l=1:nl
  if Q.RootBoxPass,continue;end
  A=T(T.Pass & T.LoadCase_0All==l,:);[~,ord]=sort(A.Left_deg);A=A(ord,:);edge=0;
  for z=1:height(A),if A.Left_deg(z)>edge+1e-10,cover=false;break;end;edge=max(edge,A.Right_deg(z));end
  cover=cover&&edge>=360-1e-10;
 end


 next=nd;inner=cell(ne,1);for e=1:ne,c=sys.ElementCache{e};inner{e}=next+(1:sum(isfinite(c.Springs)));next=next+numel(inner{e});end
 ni=next-nd;nr=size(E.Model.Constraint.C,2);C=struct('Elements',{sys.ElementCache},'Prestress',Q.RootPrestressUpper_N,'InternalDofs',{inner},'TotalDofs',next,'Constraint',blkdiag(E.Model.Constraint.C,speye(ni)),'Active',[find(sys.ActiveReducedDofs(:));nr+(1:ni)']);
 rootpass=false;why='';try,K0=initial_augmented_stability_matrix(C,0);D=spdiags(1./sqrt(abs(diag(K0))),0,size(K0,1),size(K0,1));K=initial_augmented_stability_matrix(C,Q.AcceptanceFactor);[~,flag]=chol((D*K*D+D*K.'*D)/2);rootpass=flag==0;catch err,why=err.identifier;if ~ismember(string(why),["Beam:UnstableInternalBeamMode","Beam:BeamColumnPole"]),rethrow(err);end,end
 pass=delta/scale<1e-10 && boxerror<1e-8+1e-12*max(Q.RootPrestressUpper_N) && violation<1e-6 && rootpass==Q.RootBoxPass && cover==Q.Pass;
 rows(end+1,:)={names{ii},delta/scale,boxerror,violation,rootpass,cover,Q.Pass,height(T),pass};
 details{end+1}=struct('Case',names{ii},'SolveResidual',audit.MaximumRelativeResidual,'RootFailure',why,'Segments',Q.Segments,'LoadRows',nl,'Angles',angles,'EndpointForces_N',P);
end
T=cell2table(rows,'VariableNames',{'CaseID','HarmonicRelativeError','MaxSectorDiscrepancy_N','MaxContainmentViolation_N','RootBoxPass','ContinuousCoverPass','ProductionPass','RecordedTrials','VerificationPass'});
writetable(T,fullfile(dest,'continuous_stability_checks.csv'));save(fullfile(dest,'continuous_stability_checks.mat'),'T','details','-v7');receipt=struct('Pass',all(T.VerificationPass),'MATLAB',version,'Cases',2,'Angles_deg',angles,'Scope','Development-only implementation checks; positivity check shares the exact element operator, while forces/load map and sector extrema are independently reconstructed.');core_write_json(fullfile(dest,'continuous_stability_receipt.json'),receipt);disp(T);assert(receipt.Pass);
end
