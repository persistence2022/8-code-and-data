function receipt=run_reproduction(mode,outputDirectory)


if nargin<1,mode='smoke';end
root=fileparts(mfilename('fullpath'));
if nargin<2||isempty(outputDirectory),outputDirectory=fullfile(tempdir,['lattice_reproduction_' char(java.util.UUID.randomUUID)]);end
if ~isfolder(outputDirectory),mkdir(outputDirectory);end
oldpath=path;restore=onCleanup(@()path(oldpath));
addpath(fullfile(root,'code','mass'),fullfile(root,'code','mechanics'),fullfile(root,'code','analysis','matlab'),...
 fullfile(root,'checks','numerical_checks'),fullfile(root,'checks','mechanism_checks'));
core_setup_paths(root);entrySHA=core_file_hash([mfilename('fullpath') '.m']);assert(license('test','MATLAB')==1);
threads=4;
if any(strcmpi(mode,{'biaxial','physical-springs','common-restraint','crossed-restraint','alternate-start','trial-mode','brace-models'}))
 raw=strtrim(getenv('LATTICE_FACTOR_THREADS'));
 if ~isempty(raw)
  threads=str2double(raw);
  assert(ismember(threads,1:4),'Reproduction:ThreadCount','Choose an integer from 1 to 4.');
 end
end
previous=maxNumCompThreads(threads);
restoreThreads=onCleanup(@()maxNumCompThreads(previous));
switch lower(char(mode))
 case 'smoke'
  receipt=smoke(root,outputDirectory);
 case 'catalogue-designs'
  receipt=catalogue_designs(root,outputDirectory);
 case 'brace-models'
  receipt=brace_panel_models(root,outputDirectory);
 case 'alternate-start'
  receipt=alternate_start(root,outputDirectory);
 case 'trial-mode'
  receipt=study_trial_mode(root,outputDirectory);
 case 'common-restraint'
  receipt=study_common_restraint(root,outputDirectory);
 case 'crossed-restraint'
  receipt=crossed_restraint(root,outputDirectory);
 case 'mass'
  formal=core_mass_formal(root);source=fullfile(root,'results','mass',['formal_' formal.Context(1:16)]);
  analysis=core_analyze_mass(root,source,fullfile(outputDirectory,'mass_analysis'),false);receipt=struct('Formal',formal,'Analysis',analysis);
 case 'physical-springs'
  run_mechanics(root,'smoke');receipt=run_mechanics(root,'formal');
 case 'biaxial'
  study_mechanics_smoke(root);formal=study_run_mechanics(root,'formal');source=fullfile(root,formal.OutputRelative);
  analysis=study_analyze_mechanics(root,source);surface=study_surface_analysis(root,source,source);diagnostics=run_posthoc_mechanics(root,source,source);
  receipt=struct('Formal',formal,'Analysis',analysis,'Surface',surface,'Diagnostics',diagnostics);
 case 'directions'
  witness=computation_archive(root,'mass');initial=study_directional_refinement(root,witness);followup=study_directional_followup(root,witness);
  frontier=study_partition_frontier(root,fullfile(root,followup.RunRelative),witness);mesh=study_directional_mesh_check(root,fullfile(root,frontier.RunRelative),witness);
  receipt=struct('Initial',initial,'Followup',followup,'Frontier',frontier,'Mesh',mesh);
 case 'refined-envelopes'
  receipt=refine_witnesses(root,outputDirectory);
 case 'analyze-archives'
  mass=core_analyze_mass(root,computation_archive(root,'mass'),fullfile(outputDirectory,'mass'),true);ps=computation_archive(root,'physical');bs=computation_archive(root,'biaxial');
  computation_inputs(root,{ps,bs},true);physical=core_analyze_mechanics(root,ps,fullfile(outputDirectory,'physical'));biaxial=study_analyze_mechanics(root,bs,fullfile(outputDirectory,'biaxial'));
  surface=study_surface_analysis(root,biaxial.SourceDirectory,biaxial.OutputDirectory);receipt=struct('Mass',mass,'Physical',physical,'Biaxial',biaxial,'Surface',surface);
 case 'figures'
  figureRoot=fullfile(root,'Figure_Source_Code');
  if ~isfolder(figureRoot),figureRoot=fullfile(fileparts(root),'Figure_Source_Code');end
  assert(isfile(fullfile(figureRoot,'run_figures.m')),'Reproduction:FigureSources','Place Figure_Source_Code in Data and Code or beside that directory.');
  addpath(figureRoot);assert(strcmp(which('run_figures'),fullfile(figureRoot,'run_figures.m')),'Reproduction:FigurePath','Unexpected figure entry.');
  receipt=run_figures('export',outputDirectory);
  receipt.FigureSourceDirectory=figureRoot;
 otherwise
  error('Package:Mode','Use smoke, catalogue-designs, brace-models, alternate-start, trial-mode, common-restraint, crossed-restraint, mass, physical-springs, biaxial, directions, refined-envelopes, analyze-archives or figures.');
end
assert(strcmp(entrySHA,core_file_hash([mfilename('fullpath') '.m'])),'Reproduction:EntryChanged','The public entry changed during execution.');receipt.ReproductionEntrySHA256=entrySHA;receipt.EntryThreadLimit=threads;
core_writejson(fullfile(outputDirectory,'campaign_receipt.json'),receipt);
end

function receipt=refine_witnesses(root,out)
reg=readtable(fullfile(root,'inputs','mass','geometry_registry.csv'),'TextType','string');assert(height(reg)==48);
sourceRun=computation_archive(root,'mass');[context,files]=refinement_context(root,sourceRun);timer=tic;rows=cell(height(reg),1);
for j=1:height(reg),rows{j}=full_witness_sampling_case(root,reg.CaseID(j),out,context,sourceRun);end
T=vertcat(rows{:});assert(height(T)==144);writetable(T,fullfile(out,'scenario_results.csv'));
[after,~]=refinement_context(root,sourceRun);assert(strcmp(after,context));
receipt=struct('Pass',all(T.EnvelopeAccepted),'Cases',48,'FreshEnvelopeCalls',144,...
 'FreshSearchCalls',0,'FreshStabilityCalls',0,'Context',context,'SourceFiles',files,'ElapsedSeconds',toc(timer));
core_writejson(fullfile(out,'receipt.json'),receipt);
end

function [context,files]=refinement_context(root,sourceRun)
[~,files]=core_mass_context(root);
selected=computation_inputs(root,{sourceRun,fullfile(root,'inputs','archive_selection.json')},false);files=[files,selected];
for p={'checks/numerical_checks/full_witness_sampling_case.m','checks/numerical_checks/full_witness_sampling_protocol.json'}
 files(end+1)=struct('Path',p{1},'SHA256',core_file_hash(fullfile(root,p{1})));
end
[~,ix]=sort(string({files.Path}));files=files(ix);context=study_sha256(jsonencode(files),false);
end

function receipt=smoke(root,out)
diary(fullfile(out,'execution.log'));guard=onCleanup(@()diary('off'));
t=tic;rows={};
for n=[2 4 8]
 nd=2*(n+1);K=zeros(nd);G=K;L=1/n;
 kb=[12 6*L -12 6*L;6*L 4*L^2 -6*L 2*L^2;-12 -6*L 12 -6*L;6*L 2*L^2 -6*L 4*L^2]/L^3;
 gb=[36 3*L -36 3*L;3*L 4*L^2 -3*L -L^2;-36 -3*L 36 -3*L;3*L -L^2 -3*L 4*L^2]/(30*L);
 for e=1:n,d=2*(e-1)+(1:4);K(d,d)=K(d,d)+kb;G(d,d)=G(d,d)+gb;end
 active=setdiff(1:nd,[1 nd-1]);v=eig(K(active,active),G(active,active));a=min(v(v>0));rows(end+1,:)={n,a,pi^2,(a-pi^2)/pi^2};
end
Euler=cell2table(rows,'VariableNames',{'Segments','RitzFactor','EulerFactor','RelativeError'});
assert(all(diff(Euler.RelativeError)<0)&&Euler.RelativeError(end)<1e-4);writetable(Euler,fullfile(out,'euler.csv'));
E=study_mechanics_prepare(root,'C005_T1',4,2500,2500);r=prepare_stability_from_E(E,3,30);
sp=study_mechanics_spectrum(E,r.ReferencePrestress_N,6,r);
T=readtable(fullfile(computation_archive(root,'biaxial'),'states.csv'),'TextType','string');
q=T.CaseID=="C005_T1"&T.AngleDeg==30&T.Segments==4&T.K2_kNm==2500&T.K3_kNm==2500&T.ForceField=="own";
assert(nnz(q)==1);delta=abs(r.StableLowerFactor-T.ExactLowerFactor(q))/T.ExactLowerFactor(q);assert(delta<1e-8);
assert(max(sp.EigenResiduals)<1e-7&&max(abs(sum(sp.ModeSignatures.^2,1)-1))<1e-8);
save(fullfile(out,'tower.mat'),'r','sp','-v7.3');

a=load(fullfile(root,'inputs','mass','D01_N06_T1.mat'),'caseData');cfg=core_portable_config(a.caseData);
w=jsondecode(fileread(fullfile(computation_archive(root,'mass'),'D01_N06_T1','completed.json')));
o=beam_default_options();o.Segments=4;o.SecondOrder=false;o.ComputeFatigue=false;
E=prepare_prepare_design(cfg,w.CommonIDs,o,struct('Mode','physical','K2_kNm',2500,'K3_kNm',2500));E.CaseID='D01_N06_T1';
H=core_prestress_harmonics(E);sys=beam_assemble(E,E.OriginalIDs);l=3;angle=37.125;gamma=cfg.Load.Matrix(l,5);
f=lt_external_load_vector(E.Model,cfg.Load.Matrix(l,:),deg2rad(angle))+gamma*sys.FGravity;u=lt_solve_loads(sys,f,cfg);
P=zeros(numel(sys.ElementCache),2);for e=1:size(P,1),c=sys.ElementCache{e};z=beam_recover_linear(c,u(c.Dofs),gamma);P(e,:)=[z(1),-z(7)];end
prediction=H.A_N(:,:,l)+H.B_N(:,:,l)*cosd(angle)+H.C_N(:,:,l)*sind(angle);
harmonicError=max(abs(P-prediction),[],'all')/max(1,max(abs(P),[],'all'));assert(harmonicError<1e-10);
Q=core_continuous_stability(E,H,struct('AcceptanceFactor',1,'AngleSectorWidths_deg',[360 90 30 10 5]));assert(Q.Pass);
bad=H;bad.ModelIdentity='wrong-package-test';rejected=false;
try,core_continuous_stability(E,bad,struct('AcceptanceFactor',1));catch err,rejected=strcmp(err.identifier,'study:ForceIdentityMismatch');end
assert(rejected);save(fullfile(out,'harmonic_comparison.mat'),'H','Q','-v7.3');
resolved={'core_setup_paths','study_case_config','lt_default_config','beam_prepare','prepare_prepare_design','prepare_stability_from_E','study_mechanics_spectrum','core_continuous_stability'};
paths=cellfun(@which,resolved,'UniformOutput',false);assert(all(cellfun(@(p)startsWith(p,root),paths)));
receipt=struct('Pass',true,'ActualMATLAB',version,'Computer',computer,'LicenseTest',1,...
 'EulerMeshes',3,'FreshTowerBrackets',1,'FreshPositiveRitzModes',6,'ArchivedScalarRelativeDifference',delta,...
 'MaximumRitzResidual',max(sp.EigenResiduals),'FreshHarmonicModels',1,'AdditionalDirectLoadSolves',1,...
 'MaximumHarmonicScaledError',harmonicError,'FreshQualificationCalls',1,'ComparisonTrials',Q.Trials,...
 'WrongForceIdentityRejected',rejected,'ResultCacheUsed',false,'FullCampaignsRerun',false,...
 'ResolvedFunctions',{resolved},'ResolvedPaths',{paths},'ElapsedSeconds',toc(t));
fid=fopen(fullfile(out,'receipt.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(receipt,PrettyPrint=true));fclose(fid);disp(receipt);
end
