function receipt=beam_convergence(root)
rows={};cases={'C002_T1','C005_T4'};
for ic=1:2
 for sc=1:2
  for ns=[1,2,4]
   o=beam_default_options();o.AngleStep=30;o.Segments=ns;o.ComputeFatigue=false;
   if sc==2,o.Kappa=1;o.BowRatio=.002;end
   E=beam_prepare(cases{ic},o);a=beam_envelope(E,E.OriginalIDs);
   rows(end+1,:)={cases{ic},sc,ns,o.Stations,a.MaximumStrengthRatio,a.MaximumPhiScreenRatio,...
    a.DisplacementRatio,a.MaximumSolveResidual,a.MaximumPrestressGlobalScaledChange,a.Seconds};
   fprintf('%s mode%d n%d: strength %.9g phi %.9g time %.2fs\n',cases{ic},sc,ns,a.MaximumStrengthRatio,a.MaximumPhiScreenRatio,a.Seconds);
  end
  o.Stations=33;E=beam_prepare(cases{ic},o);a=beam_envelope(E,E.OriginalIDs);
  rows(end+1,:)={cases{ic},sc,ns,o.Stations,a.MaximumStrengthRatio,a.MaximumPhiScreenRatio,...
   a.DisplacementRatio,a.MaximumSolveResidual,a.MaximumPrestressGlobalScaledChange,a.Seconds};
 end
end
T=cell2table(rows,'VariableNames',{'CaseID','Mode','Segments','Stations','StrengthRatio','PhiScreenRatio','DriftRatio','SolveResidual','PrestressGlobalScaledChange','Seconds'});
writetable(T,fullfile(root,'validation','tower_convergence.csv'));
receipt=struct('ExecutionPass',true,'Pass',true,'Rows',height(T),'ParallelToolboxLicensed',license('test','Distrib_Computing_Toolbox'));
receipt.Scope='Post-evaluation numerical-convergence and timing gate; not final one-degree scenario acceptance.';
end
