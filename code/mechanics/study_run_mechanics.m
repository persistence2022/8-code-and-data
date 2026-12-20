function receipt=study_run_mechanics(stageRoot,mode)
stageRoot=char(java.io.File(stageRoot).getCanonicalPath());

if nargin<2,mode='formal';end
core_setup_paths(stageRoot);v=fullfile(stageRoot,'checks','mechanism_checks');
if strcmp(mode,'smoke'),receipt=study_mechanics_smoke(stageRoot);return;end
if strcmp(mode,'analyze')
 source=computation_archive(stageRoot,'biaxial');pointer=fullfile(v,'latest_receipt.json');archive=~isfile(pointer);
 if ~archive,q=jsondecode(fileread(pointer));source=fullfile(stageRoot,'results','mechanics','biaxial',['formal_' q.ContextSHA256(1:16)]);end
 if archive,computation_inputs(stageRoot,{source},true);end
 out=fullfile(stageRoot,'results','biaxial_analysis',char(java.util.UUID.randomUUID));
 receipt=study_analyze_mechanics(stageRoot,source,out);return
end
assert(strcmp(mode,'formal'),'study:Mode','Use smoke, formal, or analyze.');
smoke=jsondecode(fileread(fullfile(v,'smoke_receipt.json')));assert(smoke.Pass);
cfg=jsondecode(fileread(fullfile(stageRoot,'code','mechanics','study_mechanics_config.json')));
context=study_mechanics_context(stageRoot);out=fullfile(stageRoot,'results','mechanics','biaxial',['formal_' context.SHA256(1:16)]);
if ~isfolder(out),mkdir(out);end
core_write_json(fullfile(out,'context_before.json'),context);diary(fullfile(out,'execution.log'));closeDiary=onCleanup(@()diary('off'));
timer=tic;rows={};fresh=0;hits=0;seen=containers.Map;references=containers.Map;pathRows={};
for id=string(cfg.PrimaryCases(:)).'
 for angle=cfg.PrimaryDirectionsDeg(:).'
  for k2=cfg.PhysicalGrid_kNm(:).'
   for k3=cfg.PhysicalGrid_kNm(:).'
    for field=string(cfg.PrimaryForceFields(:)).',calc(id,angle,4,k2,k3,field,'primary',true);end
   end
  end
 end
end
assert(size(rows,1)==200);
for id=string(cfg.CrossShapeCases(:)).'
 for k2=cfg.CrossShapeGrid_kNm(:).'
  for k3=cfg.CrossShapeGrid_kNm(:).',calc(id,cfg.CrossShapeDirectionDeg,4,k2,k3,'own','cross-shape',true);end
 end
end
for id=string(cfg.PrimaryCases(:)).'
 for angle=cfg.PrimaryDirectionsDeg(:).'
  for field=string(cfg.PrimaryForceFields(:)).',calc(id,angle,8,2500,2500,field,'mesh',true);end
  pathK=logspace(log10(cfg.SpectralDensePathK3Range_kNm(1)),log10(cfg.SpectralDensePathK3Range_kNm(2)),cfg.SpectralDensePathCount);
  pathK([1 end])=cfg.SpectralDensePathK3Range_kNm(:).';
  for j=1:numel(pathK)
   b=calc(id,angle,4,cfg.SpectralDensePathK2_kNm,pathK(j),'P0','spectral-path',ismember(j,cfg.ExactDensePathCheckIndices));
   pathRows(end+1,:)={char(id),angle,j,pathK(j),b.Key};
  end
 end
end
T=writeRows();writetable(cell2table(pathRows,'VariableNames',{'CaseID','AngleDeg','PathIndex','K3_kNm','Key'}),fullfile(out,'path_index.csv'));
after=study_mechanics_context(stageRoot);assert(strcmp(after.SHA256,context.SHA256),'study:SourceDrift','Source/input/config changed during formal run.');
core_write_json(fullfile(out,'context_after.json'),after);
receipt=struct('Pass',true,'ContextSHA256',context.SHA256,'UniqueStates',height(T),'FreshStates',fresh,'CacheHits',hits,...
 'ExactThresholdStates',nnz(T.HasExact),'SpectralOnlyStates',nnz(~T.HasExact),'ElapsedSeconds',toc(timer),...
 'MATLAB',version,'SourceInputContextUnchanged',true,'OutputRelative',strrep(out,[stageRoot filesep],''),...
 'UTC',char(datetime('now','TimeZone','UTC')));
core_write_json(fullfile(out,'formal_receipt.json'),receipt);core_write_json(fullfile(v,'latest_receipt.json'),receipt);disp(receipt);

 function b=calc(id,angle,n,k2,k3,field,group,hasExact)
  field=char(field);key=sprintf('%s_a%03d_n%d_K2%.10g_K3%.10g_%s',id,angle,n,k2,k3,field);
  if isKey(seen,key),b=seen(key);assert(~hasExact||b.HasExact,'study:MissingExactAlias','Requested exact duplicate was previously spectral-only.');return;end
  E=study_mechanics_prepare(stageRoot,id,n,k2,k3);prescribed=[];
  if strcmp(field,'P0')
   refkey=sprintf('%s_a%03d_n%d',id,angle,n);
   if ~isKey(references,refkey)
    ref=study_mechanics_prepare(stageRoot,id,n,0,inf);[p0,audit]=study_mechanics_reference(ref,cfg.LoadCase,angle);
    references(refkey)=p0;save(fullfile(out,[refkey '_P0_reference.mat']),'p0','audit','-v7');
   end
   prescribed=references(refkey);
  end
  identity=struct('ContextSHA256',context.SHA256,'CaseID',char(id),'AngleDeg',angle,'LoadCase',cfg.LoadCase,'Segments',n,...
   'K2_kNm',k2,'K3_kNm',k3,'ForceField',field,'PrescribedForceSHA256',study_sha256(jsonencode(prescribed)),...
   'HasExact',hasExact,'SpectralModes',cfg.SpectralModes);digest=study_sha256(jsonencode(identity));file=fullfile(out,[key '.mat']);
  if isfile(file)
   rec=jsondecode(fileread([file '.receipt.json']));assert(strcmp(rec.IdentitySHA256,digest),'study:CacheIdentityMismatch','Existing state identity differs.');
   assert(strcmp(rec.MATSHA256,study_sha256(file,true)),'study:CacheByteMismatch','Existing state bytes differ from receipt.');
   a=load(file,'bundle');b=a.bundle;assert(isequaln(b.Identity,identity),'study:CacheEmbeddedIdentity','Embedded state identity differs.');hits=hits+1;
  else
   t=tic;
   if hasExact
    r=prepare_stability_from_E(E,cfg.LoadCase,angle,prescribed);P=r.ReferencePrestress_N;
   else
    [own,audit]=study_mechanics_reference(E,cfg.LoadCase,angle);P=prescribed;if isempty(P),P=own;end
    r=struct('ReferencePrestress_N',P,'SelfConsistentReferencePrestress_N',own,'FirstOrderSolveResidual',audit.MaximumRelativeResidual);
   end
   if hasExact,sp=study_mechanics_spectrum(E,P,cfg.SpectralModes,r);else,sp=study_mechanics_spectrum(E,P,cfg.SpectralModes);end
   b=struct('Identity',identity,'Key',key,'Group',group,'HasExact',hasExact,'Exact',r,'Spectrum',sp,'Seconds',toc(t));bundle=b;
   save(file,'bundle','-v7.3');rec=struct('IdentitySHA256',digest,'ContextSHA256',context.SHA256,'MATSHA256',study_sha256(file,true));core_write_json([file '.receipt.json'],rec);fresh=fresh+1;
  end
  seen(key)=b;sp=b.Spectrum;r=b.Exact;lo=nan;hi=nan;error=nan;mac=nan;cls=nan;M2=nan;
  if hasExact,lo=r.StableLowerFactor;hi=r.UnstableUpperFactor;error=(sp.Factors(1)-lo)/lo;mac=sp.ExactFirstModeMACs(1);cls=r.DominantModeMemberClass;M2=r.GlobalM2BendingFraction;end
  forceDiff=norm(r.SelfConsistentReferencePrestress_N-r.ReferencePrestress_N)/max(eps,norm(r.ReferencePrestress_N));
  rows(end+1,:)={key,char(id),angle,n,k2,k3,field,group,hasExact,lo,hi,sp.Factors(1),sp.Factors(2),sp.Factors(3),error,mac,...
   (sp.Factors(2)-sp.Factors(1))/sp.Factors(1),cls,M2,sp.DominantClass(1),sp.GlobalM2BendingFraction(1),forceDiff,max(sp.EigenResiduals),b.Seconds};
  writeRows();fprintf('%d %s exact=%d lambda=%.8g Ritz=%.8g MAC=%.5g\n',size(rows,1),key,hasExact,lo,sp.Factors(1),mac);
 end
 function T=writeRows()
  T=cell2table(rows,'VariableNames',{'Key','CaseID','AngleDeg','Segments','K2_kNm','K3_kNm','ForceField','Group','HasExact',...
   'ExactLowerFactor','ExactUpperFactor','RitzFactor1','RitzFactor2','RitzFactor3','RitzRelativeDifference','FirstModeMAC',...
   'RelativeSpectralGap12','ExactDominantClass','ExactGlobalM2Fraction','RitzDominantClass','RitzGlobalM2Fraction','OwnToAppliedForceRelativeDifference',...
   'MaximumEigenResidual','Seconds'});writetable(T,fullfile(out,'states.csv'));
 end
end
