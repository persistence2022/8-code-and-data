function receipt=run_mechanics(stageRoot,mode)

if nargin<1||isempty(stageRoot),stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
stageRoot=char(java.io.File(stageRoot).getCanonicalPath());
if nargin<2,mode='formal';end
oldpath=path;cleanup=onCleanup(@()path(oldpath));core_setup_paths(stageRoot);assert(license('test','MATLAB')==1);
switch lower(char(mode))
 case 'smoke'
  core_environment(stageRoot);a=core_smoke_api(stageRoot);b=core_cache_benchmark(stageRoot);receipt=struct('Pass',a.Pass&&b.Pass,'API',a,'Cache',b);return
 case 'analyze'
  source=computation_archive(stageRoot,'physical');
  pointer=fullfile(stageRoot,'checks','mechanics','latest_formal_receipt.json');
  archive=~isfile(pointer);
  if ~archive,q=jsondecode(fileread(pointer));source=fullfile(stageRoot,'results','mechanics',['formal_' q.ContextSHA256(1:16)]);end
  if archive,computation_inputs(stageRoot,{source},true);end
  out=fullfile(stageRoot,'results','mechanics_analysis',char(java.util.UUID.randomUUID));
  receipt=core_analyze_mechanics(stageRoot,source,out);return
 case 'formal'
 otherwise,error('study:MechanicsMode','Use smoke, formal, or analyze.');
end
assert(isfile(fullfile(stageRoot,'checks','mechanics','api_smoke_receipt.json')),'study:SmokeRequired');
config=jsondecode(fileread(fullfile(stageRoot,'code','mechanics','mechanics_config.json')));context=core_mechanics_context(stageRoot);
out=fullfile(stageRoot,'results','mechanics',['formal_' context.SHA256(1:16)]);if ~isfolder(out),mkdir(out);end
core_write_json(fullfile(out,'source_input_context_before.json'),context);diary(fullfile(out,'execution.log'));stopDiary=onCleanup(@()diary('off'));
rows={};R=containers.Map('KeyType','char','ValueType','any');Emap=containers.Map('KeyType','char','ValueType','any');timer=tic;fresh=0;hits=0;
cases=string(config.Cases(:)).';angles=config.AnglesDeg(:).';k2s=str2double(string(config.PhysicalM2_kNm(:))).';
for id=cases
 for angle=angles
  for k2=k2s,calculate(id,angle,4,k2,inf,'own',[],'formal');end
  p0=get(id,angle,4,0,inf,'own');pi=get(id,angle,4,inf,inf,'own');
  for k2=k2s(k2s~=0),calculate(id,angle,4,k2,inf,'P0',p0.ReferencePrestress_N,'formal');end
  for k2=[0 2500],calculate(id,angle,4,k2,inf,'PInf',pi.ReferencePrestress_N,'formal');end
 end
end
assert(size(rows,1)==360);
for id=cases
 for angle=angles
  p0=get(id,angle,4,0,inf,'own');
  for k2=str2double(string(config.M3SensitivityM2_kNm(:))).'
   for k3=str2double(string(config.M3SensitivityM3_kNm(:))).'
    calculate(id,angle,4,k2,k3,'own',[],'formal');calculate(id,angle,4,k2,k3,'P0',p0.ReferencePrestress_N,'formal');
   end
  end
 end
end
assert(size(rows,1)==config.MaximumFormalN4States);T=writeRows();selection={};
for id=cases
 for k2=[0 2500 inf]
  angle=minimumAngle(id,k2,inf);selection(end+1,:)={char(id),k2,inf,angle,'primary'};calculate(id,angle,8,k2,inf,'own',[],'mesh');
 end
 for k3=[2500 25000]
  angle=minimumAngle(id,inf,k3);selection(end+1,:)={char(id),inf,k3,angle,'dual-axis'};
  calculate(id,angle,8,inf,k3,'own',[],'mesh');p0=calculate(id,angle,8,0,inf,'own',[],'mesh-reference');
  calculate(id,angle,8,inf,k3,'P0',p0.ReferencePrestress_N,'mesh');
 end
end
selection=cell2table(selection,'VariableNames',{'CaseID','K2_kNm','K3_kNm','SelectedAngleDeg','Family'});writetable(selection,fullfile(out,'mesh_selection.csv'));
angular={};
for id=cases
 for pair=[2500 inf;inf 2500].'
  k2=pair(1);k3=pair(2);center=minimumAngle(id,k2,k3);testAngles=mod(center+[-20 -10 10 20],360);
  angular(end+1,:)={char(id),k2,k3,center};
  for angle=testAngles,calculate(id,angle,4,k2,k3,'own',[],'angular');end
 end
end
writetable(cell2table(angular,'VariableNames',{'CaseID','K2_kNm','K3_kNm','CoarseMinimumAngleDeg'}),fullfile(out,'angular_selection.csv'));T=writeRows();
finish=core_mechanics_context(stageRoot);core_write_json(fullfile(out,'source_input_context_after.json'),finish);assert(strcmp(context.SHA256,finish.SHA256),'study:ContextChanged');
receipt=struct('Pass',true,'FreshSolves',fresh,'ValidatedCacheHits',hits,'UniqueStates',height(T),'FormalN4States',sum(T.Purpose=="formal"),...
 'MeshStates',sum(startsWith(T.Purpose,"mesh")),'AngularStates',sum(T.Purpose=="angular"),'ElapsedSeconds',toc(timer),...
 'IndependentConfirmation',false,'ContextSHA256',context.SHA256,'Output',out,'MATLAB',version,...
 'FinishedUTC',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss''Z''')));
core_write_json(fullfile(out,'formal_receipt.json'),receipt);core_write_json(fullfile(stageRoot,'checks','mechanics','latest_formal_receipt.json'),receipt);disp(receipt);
core_analyze_mechanics(stageRoot,out);
 function r=calculate(id,angle,n,k2,k3,field,P,purpose)
  key=stateKey(id,angle,n,k2,k3,field);if isKey(R,key),r=R(key);return;end
  o=beam_default_options();o.Segments=n;o.Kappa=0;o.ComputeFatigue=false;conn=struct('Mode','physical','K2_kNm',k2,'K3_kNm',k3);
  identity=struct('Schema',2,'ContextSHA256',context.SHA256,'CaseID',char(id),'OptionsJSON',jsonencode(o,ConvertInfAndNaN=false),...
   'ConnectionJSON',jsonencode(conn,ConvertInfAndNaN=false),'LoadCase',3,'AngleDeg',angle,'FieldTag',field,'PrescribedFieldSHA256',study_sha256(jsonencode(P)));
  identity.SHA256=study_sha256(jsonencode(identity));file=fullfile(out,[key '.mat']);
  if isfile(file)||isfile([file '.receipt.json'])
   r=initial_stability_cache_io('load',file,identity);cached=true;hits=hits+1;
  else
   ek=stateKey(id,0,n,k2,k3,'E');if ~isKey(Emap,ek),Emap(ek)=prepare_prepare_case(id,o,conn);end
   E=Emap(ek);r=prepare_stability_from_E(E,3,angle,P);r=rmfield(r,{'ModeShapeSamples','NormalizedAugmentedMode'});
   r.FieldTag=field;r.StateKey=key;r.InterventionNonEquilibrium=~strcmp(field,'own');
   if ~isempty(P),assert(isequal(P(:),r.ReferencePrestress_N),'study:FieldMismatch');end
   initial_stability_cache_io('save',file,identity,r);cached=false;fresh=fresh+1;
  end
  R(key)=r;m=r.MemberModeSummary;en=[sum(m.BendingEnergyFraction(m.MemberClass==1)),sum(m.BendingEnergyFraction(m.MemberClass==2)),sum(m.BendingEnergyFraction(m.MemberClass==3))];dm=r.DominantModeMember;
  ownPdiff=norm(r.ReferencePrestress_N-r.SelfConsistentReferencePrestress_N)/norm(r.SelfConsistentReferencePrestress_N);
  rows(end+1,:)={char(id),angle,n,k2,k3,field,purpose,r.StableLowerFactor,r.UnstableUpperFactor,dm,r.DominantModeMemberClass,...
   r.DominantMemberBendingEnergyFraction,en(1),en(2),en(3),r.GlobalM2BendingFraction,r.GlobalM3BendingFraction,...
   m.MaterialBendingEnergyM2(dm)/m.MaterialBendingEnergy(dm),r.PositiveRotationalSpringEnergy/r.PositiveMaterialBendingEnergy,...
   ownPdiff,r.ReferenceMass_kg,r.AugmentedCondensationRelativeError,r.FirstOrderSolveResidual,r.ScaledEigenResidual,r.FailureAtUpper,cached,key};
  if mod(size(rows,1),12)==0||n==8,fprintf('%d %s alpha%.9g class%d M2%.4g fresh%d hits%d elapsed%.1fs\n',size(rows,1),key,r.UnstableUpperFactor,r.DominantModeMemberClass,r.GlobalM2BendingFraction,fresh,hits,toc(timer));writeRows();end
 end
 function r=get(id,angle,n,k2,k3,field)
  r=R(stateKey(id,angle,n,k2,k3,field));
 end
 function angle=minimumAngle(id,k2,k3)
  ix=T.CaseID==id&T.Segments==4&T.K2_kNm==k2&T.K3_kNm==k3&T.FieldTag=="own"&T.Purpose=="formal";U=T(ix,:);[~,j]=min(U.CriticalUpper);angle=U.AngleDeg(j);
 end
 function t=writeRows()
  t=cell2table(rows,'VariableNames',{'CaseID','AngleDeg','Segments','K2_kNm','K3_kNm','FieldTag','Purpose','CriticalLower','CriticalUpper',...
   'DominantMember','DominantClass','DominantMemberBendingFraction','LegBendingFraction','BraceBendingFraction','CrossbarBendingFraction',...
   'GlobalM2BendingFraction','GlobalM3BendingFraction','DominantMemberM2Fraction','SpringToMaterialBendingEnergyRatio',...
   'AppliedToOwnPrestressRelativeDifference','ReferenceMass_kg','ZeroLoadCondensationError','StaticResidual','ScaledEigenResidual','FailureAtUpper','CacheHit','StateKey'});
  for col={'CaseID','FieldTag','Purpose','FailureAtUpper','StateKey'},t.(col{1})=string(t.(col{1}));end
  writetable(t,fullfile(out,'states.csv'));
 end
end
function key=stateKey(id,angle,n,k2,k3,field)
key=sprintf('%s_a%03g_n%d_K2%g_K3%g_%s',id,angle,n,k2,k3,field);
end
