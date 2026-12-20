function receipt=core_mass_formal(stageRoot)
stageRoot=core_mass_init(stageRoot);core_mass_prepare(stageRoot);p=jsondecode(fileread(fullfile(stageRoot,'protocol','formal_mass_initial.json')));
[context,sources]=core_mass_context(stageRoot);out=fullfile(stageRoot,'results','mass',['formal_' context(1:16)]);if ~isfolder(out),mkdir(out);end
core_writejson(fullfile(out,'source_context.json'),struct('SHA256',context,'Files',sources,'MATLAB',version,'Protocol',p,'StartedUTC',char(datetime('now','TimeZone','UTC'))));
diary(fullfile(out,'driver.log'));guard=onCleanup(@()diary('off'));
reg=readtable(fullfile(stageRoot,'inputs','mass','geometry_registry.csv'),'TextType','string');timer=tic;pool=[];
workers=p.ParallelWorkers;
requested=getenv('LATTICE_WORKERS');
if ~isempty(requested)
 workers=str2double(requested);
 assert(isscalar(workers)&&isfinite(workers)&&workers>=0&&workers==floor(workers)&&workers<=p.ParallelWorkers);
end
if workers>1 && license('test','Distrib_Computing_Toolbox')
 pool=gcp('nocreate');
 if isempty(pool),pool=parpool('Processes',workers);end
 if ~isempty(requested),assert(pool.NumWorkers<=workers,'An existing pool exceeds the requested number of workers.');end
end
results=cell(height(reg),1);
for partition=["development","evaluation"]
 ix=find(reg.Partition==partition);fprintf('BEGIN %s: %d cases; context %s\n',partition,numel(ix),context);
 if ~isempty(pool)
  tmp=cell(numel(ix),1);parfor j=1:numel(ix),tmp{j}=core_mass_case(stageRoot,reg.CaseID(ix(j)),out,context);end
  results(ix)=tmp;
 else
  for j=ix',results{j}=core_mass_case(stageRoot,reg.CaseID(j),out,context);end
 end
 core_writejson(fullfile(out,[char(partition) '_receipt.json']),struct('CompletedCases',numel(ix),'Context',context,'FinishedUTC',char(datetime('now','TimeZone','UTC'))));
end
rows=cell(height(reg),14);for j=1:height(reg),c=results{j};rows(j,:)={c.CaseID,c.BlockID,c.Partition,c.Topology,c.Nseg,c.LowerBound_kg,c.NominalMass_kg,c.CommonQualified,c.CommonMass_kg,c.CommonMaxRatio,c.DirectionGridMaxDifference,c.SearchCalls,c.StabilityBoxTrials,c.ElapsedSeconds};end
T=cell2table(rows,'VariableNames',{'CaseID','BlockID','Partition','Topology','Nseg','LowerBound_kg','NominalMass_kg','CommonQualified','CommonMass_kg','CommonMaxRatio','GridDifference','SearchCalls','BoxTrials','Seconds'});writetable(T,fullfile(out,'mass_summary.csv'));
[endContext,endSources]=core_mass_context(stageRoot);assert(strcmp(endContext,context),'study:FormalSourceChanged','Code or inputs changed during formal execution.');core_writejson(fullfile(out,'source_context_after.json'),struct('SHA256',endContext,'Files',endSources));
receipt=struct('CompletedCases',height(reg),'QualifiedCases',sum(T.CommonQualified),'SearchCalls',sum(T.SearchCalls),'Context',context,'ElapsedSeconds',toc(timer),'ActualMATLAB',version,'Workers',0,'FinishedUTC',char(datetime('now','TimeZone','UTC')));if ~isempty(pool),receipt.Workers=pool.NumWorkers;end
core_writejson(fullfile(out,'execution_receipt.json'),receipt);core_writejson(fullfile(stageRoot,'results','mass','current_run.json'),struct('Directory',out,'Context',context));disp(receipt);
end
