function receipt=core_smoke_api(stageRoot)
core_setup_paths(stageRoot);out=fullfile(stageRoot,'checks','mechanics');diary(fullfile(out,'api_smoke.log'));clean=onCleanup(@()diary('off'));timer=tic;rows={};
for id=["C005_T1" "C005_T4"]
 for k=[0 inf]
  o=beam_default_options();o.Kappa=k;o.Segments=4;o.ComputeFatigue=false;
  old=initial_initial_stress_stability(id,o,3,0);E=prepare_prepare_case(id,o,struct('Mode','original_kappa','Kappa',k));r=prepare_stability_from_E(E,3,0);
  p=prepare_prepare_case(id,o,struct('Mode','physical','K2_kNm',k,'K3_kNm',inf));rp=prepare_stability_from_E(p,3,0);
  factorError=max(abs([old.UnstableUpperFactor-r.UnstableUpperFactor,old.UnstableUpperFactor-rp.UnstableUpperFactor]));forceError=norm(old.ReferencePrestress_N-r.ReferencePrestress_N)/norm(old.ReferencePrestress_N);
  assert(factorError==0&&forceError==0);assert(abs(r.GlobalM2BendingFraction+r.GlobalM3BendingFraction-1)<1e-12);
  rows(end+1,:)={char(id),k,old.UnstableUpperFactor,r.UnstableUpperFactor,rp.UnstableUpperFactor,factorError,forceError};
 end
end
o=beam_default_options();o.Segments=4;o.ComputeFatigue=false;
for id=["C005_T1" "C005_T4"]
 E=prepare_prepare_case(id,o,struct('Mode','physical','K2_kNm',2500,'K3_kNm',2500));r=prepare_stability_from_E(E,3,30);
 for j=1:height(E.ConnectionEndpoints)
  ep=E.ConnectionEndpoints(j,:);assert(E.Springs(ep.NumericalElement,ep.LocalM2DOF)==2.5e9);assert(E.Springs(ep.NumericalElement,ep.LocalM2DOF+1)==2.5e9);
 end
 assert(isfinite(r.UnstableUpperFactor));fprintf('%s finite dual-axis smoke %.9g\n',id,r.UnstableUpperFactor);
end
T=cell2table(rows,'VariableNames',{'CaseID','Kappa','OriginalThreshold','GenericThreshold','PhysicalLimitThreshold','MaximumFactorDifference','PrestressRelativeDifference'});writetable(T,fullfile(out,'api_anchor_checks.csv'));
receipt=struct('Pass',true,'GenericAnchorComparisons',4,'PhysicalEndpointComparisons',4,'FiniteDualAxisSmokes',2,'ElapsedSeconds',toc(timer),'MATLAB',version,...
 'Source','Project mechanics implementation executed directly.');f=fopen(fullfile(out,'api_smoke_receipt.json'),'w');fprintf(f,'%s',jsonencode(receipt,PrettyPrint=true));fclose(f);disp(receipt);
end
