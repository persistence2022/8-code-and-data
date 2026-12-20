function receipt=initial_run_stability_matrix(out)

root=fileparts(fileparts(mfilename('fullpath')));
if nargin<1,out=fullfile(fileparts(root),'checks','mechanics','stability_matrix_guarded');end
protocolFile=fullfile(out,'exploratory_protocol.json');assert(isfile(protocolFile),'Lattice:MissingProtocol','Freeze matrix protocol before execution.');
protocol=jsondecode(fileread(protocolFile));assert(protocol.IndependentConfirmation==false);
oldpath=path;cleanup=onCleanup(@()path(oldpath));
addpath(fullfile(root,'code'),fullfile(root,'research_extension','code'),fullfile(root,'research','engine','analysis','code'));reference_paths();
context=initial_stability_cache_context(root,protocolFile);
fid=fopen(fullfile(out,['context_' context.SHA256 '.json']),'w');fprintf(fid,'%s',jsonencode(context,PrettyPrint=true));fclose(fid);
diary(fullfile(out,'execution.log'));stopDiary=onCleanup(@()diary('off'));
rows={};timer=tic;cases=["C001_T1","C001_T4","C002_T1","C002_T4","C005_T1","C005_T4"];
for caseID=cases
 for kappa=[0,1,10,inf]
  for angle=0:30:330
   key=sprintf('%s_k%g_a%03d_n4',caseID,kappa,angle);file=fullfile(out,[key '.mat']);
   o=beam_default_options();o.Kappa=kappa;o.Segments=4;o.ComputeFatigue=false;
   identity=initial_stability_cache_identity(context,caseID,o,3,angle);
   if isfile(file)||isfile([file '.receipt.json']),r=initial_stability_cache_io('load',file,identity);cached=true;
   else
    r=initial_initial_stress_stability(caseID,o,3,angle);cached=false;
    r=rmfield(r,{'ModeShapeSamples','NormalizedAugmentedMode'});initial_stability_cache_io('save',file,identity,r);
   end
   m=r.MemberModeSummary;energy=[sum(m.BendingEnergyFraction(m.MemberClass==1)),...
    sum(m.BendingEnergyFraction(m.MemberClass==2)),sum(m.BendingEnergyFraction(m.MemberClass==3))];
   maxJoint=0;if height(r.CollinearLegJointModes)>0,maxJoint=max(r.CollinearLegJointModes.RelativeTransverseMode);end
   nPhysical=max(r.PhysicalConnectivity,[],'all');trans=vecnorm(r.NormalizedNodalMode(1:nPhysical,1:3),2,2);[maxNodeMode,maxNode]=max(trans);
   rows(end+1,:)={char(caseID),kappa,angle,r.StableLowerFactor,r.UnstableUpperFactor,...
    r.DominantModeMember,r.DominantModeMemberClass,r.DominantMemberBendingEnergyFraction,...
    energy(1),energy(2),energy(3),maxNode,maxNodeMode,maxJoint,r.ReferenceMass_kg,...
    r.AugmentedCondensationRelativeError,r.ScaledEigenResidual,r.PhysicalChordTotal_mm,cached};
   fprintf('%3d/288 %s alpha [%.9g, %.9g] dominant M%d class%d fraction %.6f cached%d elapsed%.1fs\n',...
    size(rows,1),key,r.StableLowerFactor,r.UnstableUpperFactor,r.DominantModeMember,r.DominantModeMemberClass,r.DominantMemberBendingEnergyFraction,cached,toc(timer));
   if mod(size(rows,1),12)==0,writeSummary(rows,out);end
  end
 end
end
finishedContext=initial_stability_cache_context(root,protocolFile);assert(strcmp(context.SHA256,finishedContext.SHA256),...
 'Lattice:CacheContextChangedDuringRun','Relevant code, inputs or protocol changed during execution.');
T=writeSummary(rows,out);receipt=struct('Pass',height(T)==288,'Rows',height(T),'ElapsedSeconds',toc(timer),...
 'ContextSHA256',context.SHA256,'FreshStates',sum(~T.ReusedCurrentMatrixResult),'ValidatedCacheHits',sum(T.ReusedCurrentMatrixResult),...
 'IndependentConfirmation',false,'Scope','Exploratory post-pilot LC3-only matrix; frozen original sections, perfect geometry, proportional signed prestress.',...
 'FinishedUTC',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss''Z''')));
f=fopen(fullfile(out,'matrix_receipt.json'),'w');fprintf(f,'%s',jsonencode(receipt,PrettyPrint=true));fclose(f);disp(receipt);
end
function T=writeSummary(rows,out)
T=cell2table(rows,'VariableNames',{'CaseID','ReferenceKappa','AngleDeg','CriticalLower','CriticalUpper',...
 'DominantMember','DominantClass','DominantBendingEnergyFraction','LegEnergyFraction','BraceEnergyFraction','CrossbarEnergyFraction',...
 'LargestPhysicalNodeModeID','LargestPhysicalNodeTranslationMode','MaximumCollinearLegJointRelativeMode',...
 'ReferenceMass_kg','ZeroLoadCondensationError','ScaledEigenResidual','PhysicalChordTotal_mm','ReusedCurrentMatrixResult'});
writetable(T,fullfile(out,'stability_matrix.csv'));
end
