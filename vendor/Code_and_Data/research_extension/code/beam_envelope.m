function out=beam_envelope(E,ids)




cfg=E.Cfg;model=E.Model;opt=E.Options;n=height(model.Elements);np=height(E.Physical.Elements);
angles=deg2rad(0:opt.AngleStep:360-opt.AngleStep);lc=repelem(opt.LoadCases(:),numel(angles));
aa=repmat(angles(:),numel(opt.LoadCases),1);nc=numel(lc);nd=6*size(model.Nodes,1);timer=tic;
sys0=beam_assemble(E,ids);Fext=zeros(nd,nc);F0=Fext;gamma=cfg.Load.Matrix(lc,5).';
E.LinearCache=sys0.ElementCache;E.MatrixRows=sys0.AssemblyRows;E.MatrixColumns=sys0.AssemblyColumns;
for j=1:nc
 Fext(:,j)=lt_external_load_vector(model,cfg.Load.Matrix(lc(j),:),aa(j));
 F0(:,j)=Fext(:,j)+gamma(j)*sys0.FGravity;
end
[u0,a0]=lt_solve_loads(sys0,F0,cfg);prestress=zeros(n,nc);
for e=1:n
 c=sys0.ElementCache{e};p=beam_recover_linear(c,u0(c.Dofs,:),gamma);
 prestress(e,:)=(p(1,:)-p(7,:))/2;
end
strength=zeros(np,1);phicheck=strength;direct=strength;fatigue=zeros(np,1);controller=nan(np,5);
maxDrift=0;maxResidual=a0.MaximumRelativeResidual;minChol=inf;maxAxialChange=0;maxAxialAbsoluteChange=0;
maxEquilibriumFirstOrder=0;stations=linspace(0,1,opt.Stations);
sidPhysical=ids(E.Physical.Elements.GroupID);s=E.Sections(sidPhysical,:);Lm=E.Physical.Elements.Length_mm;
K=cfg.Design.EffectiveLengthFactorBrace*ones(np,1);limit=cfg.Design.BraceSlendernessLimit*ones(np,1);
leg=E.Physical.Elements.MemberClass==1;K(leg)=cfg.Design.EffectiveLengthFactorLeg;limit(leg)=cfg.Design.LegSlendernessLimit;
lambda=K.*Lm./s.RadiusGyration_mm;phi=zeros(np,1);
for i=1:np,phi(i)=lt_stability_phi(lambda(i),s.Fy_MPa(i),cfg.Material.E,cfg.Design.ColumnCurve);end
slender=lambda./limit/cfg.Design.UtilizationTarget;dt=zeros(np,1);
for i=1:np,dt(i)=s.DoverT(i)/lt_round_tube_dover_t_limit(s(i,:),cfg);end
for j=1:nc
 if opt.SecondOrder
  sys=beam_assemble(E,ids,prestress(:,j));f=Fext(:,j)+gamma(j)*sys.FGravity+sys.FImperfection;[u,au]=lt_solve_loads(sys,f,cfg);
 else,sys=sys0;f=F0(:,j);u=u0(:,j);au=a0;end
 maxResidual=max(maxResidual,au.MaximumRelativeResidual);minChol=min(minChol,sys.MinimumScaledCholeskyDiagonal);
 vals=zeros(np,5);
 for e=1:n
  c=sys.ElementCache{e};d=c.Joint.H*(c.T*u(c.Dofs))+c.Joint.Hf*gamma(j)+c.HImperfection;p=c.KLocal*d-c.FGravityLocal*gamma(j)-c.FImperfectionLocal;
  by=c.PlaneY;bz=c.PlaneZ;by.Cq=by.Cq*gamma(j);by.qbar=by.qbar*gamma(j);bz.Cq=bz.Cq*gamma(j);bz.qbar=bz.qbar*gamma(j);
  [~,my,sy,vy]=beam_plane_fields(by,d([2,6,8,12]),stations);
  [~,mz,sz,vz]=beam_plane_fields(bz,d([3,5,9,11]).*[1;-1;1;-1],stations);
  Vy=vy;Vz=vz;
  N=-p(1)-c.QGravityLocal_N_per_mm(1)*gamma(j)*c.Length*stations;
  v=[max(abs(N)),max([0,-N]),max(hypot(my,mz)),max(hypot(Vy,Vz)),max(abs(p([4,10])))];
  parent=E.Parent(e);vals(parent,:)=max(vals(parent,:),v);
  maxAxialChange=max(maxAxialChange,abs((p(1)-p(7))/2-prestress(e,j))/max(1,abs(prestress(e,j))));
  maxAxialAbsoluteChange=max(maxAxialAbsoluteChange,abs((p(1)-p(7))/2-prestress(e,j)));
 end
 ro=s.D_mm/2;ri=ro-s.T_mm;
 tau=vals(:,4).*(ro.^2+ro.*ri+ri.^2)./(3*s.I_mm4)+vals(:,5).*ro./s.J_mm4;
 raw=hypot(vals(:,1)./s.Area_mm2+vals(:,3)./s.W_mm3,sqrt(3)*tau)./s.FDesign_MPa;
 ph=vals(:,2)./(phi.*s.Area_mm2.*s.FDesign_MPa)+vals(:,3)./(s.W_mm3.*s.FDesign_MPa);
 st=raw/cfg.Design.UtilizationTarget;pc=ph/cfg.Design.UtilizationTarget;
 take=pc>phicheck;controller(take,:)=[repmat(lc(j),sum(take),1),repmat(rad2deg(aa(j)),sum(take),1),vals(take,2:3),phi(take)];
 strength=max(strength,st);phicheck=max(phicheck,pc);direct=max(direct,st);
 ux=u(6*(model.MasterNode-1)+(1:2));maxDrift=max(maxDrift,norm(ux)/cfg.Design.TopDisplacementLimit);
 if ~opt.SecondOrder
  res=sys.K*u-f;react=zeros(nd,1);bd=reshape((6*(model.BaseNodes(:)-1)+(1:6)).',[],1);react(bd)=res(bd);
  [bf,bm]=lt_nodal_resultants(react,model.Nodes);[ef,em,fs,ms]=lt_nodal_resultants(f,model.Nodes);
  maxEquilibriumFirstOrder=max(maxEquilibriumFirstOrder,max(norm(bf+ef)/fs,norm(bm+em)/ms));
 end
end
if opt.ComputeFatigue
 f=beam_fatigue_envelope(model,sys0,E.Sections,ids,cfg,angles);
 fatigue=accumarray(E.Parent,f.MemberTotalDamage,[np,1],@max,0)/cfg.Fatigue.AllowableDamage;
end
memberDirect=max([direct,slender,dt,fatigue],[],2);memberPhi=max([memberDirect,phicheck],[],2);
group=E.Physical.Elements.GroupID;ng=max(group);mass=sum(Lm.*s.Area_mm2)*cfg.Material.Density;
out=struct('CaseID',E.CaseID,'Scenario',opt.Name,'Mass_kg',mass,'MemberStrengthRatio',strength,...
 'MemberPhiScreenRatio',phicheck,'MemberDirectRatio',memberDirect,'MemberConstraintRatio',memberPhi,...
 'MemberSlendernessRatio',slender,'MemberDoverTRatio',dt,'MemberFatigueRatio',fatigue,'Controller',controller,...
 'MaxDirectRatio',max([memberDirect;maxDrift]),'MaxPhiScreenRatio',max([memberPhi;maxDrift]),...
 'MaximumStrengthRatio',max(strength),'MaximumPhiScreenRatio',max(phicheck),'MaximumFatigueRatio',max(fatigue),...
 'DisplacementRatio',maxDrift,'MaximumSolveResidual',maxResidual,'MinimumScaledCholeskyDiagonal',minChol,...
 'MaximumFirstOrderEquilibriumResidual',maxEquilibriumFirstOrder,'MaximumPrestressRelativeChange',maxAxialChange,...
 'MaximumPrestressAbsoluteChange_N',maxAxialAbsoluteChange,'MaximumPrestressGlobalScaledChange',maxAxialAbsoluteChange/max(1,max(abs(prestress),[],'all')),...
 'GroupConstraintRatio',accumarray(group,memberPhi,[ng,1],@max),'GroupDirectRatio',accumarray(group,memberDirect,[ng,1],@max),...
 'Seconds',toc(timer),'Combinations',nc,'LinearFirstOrderPrestressSolves',nc,'SecondOrderSolves',nc*opt.SecondOrder,...
 'FatigueEvaluated',opt.ComputeFatigue,'Options',opt,'SectionIDs',ids,'PhysicalLength_mm',Lm);
out.DirectFeasible=out.MaxDirectRatio<=1+cfg.Optimization.GrowTolerance;
out.PhiScreenFeasible=out.MaxPhiScreenRatio<=1+cfg.Optimization.GrowTolerance;
end
