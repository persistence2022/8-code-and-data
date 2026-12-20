function receipt=study_mechanics_smoke(stageRoot)
core_setup_paths(stageRoot);out=fullfile(stageRoot,'checks','mechanism_checks');timer=tic;
rows={};
for n=[2 4 8]
 nd=2*(n+1);K=zeros(nd);G=K;L=1/n;
 kb=[12 6*L -12 6*L;6*L 4*L^2 -6*L 2*L^2;-12 -6*L 12 -6*L;6*L 2*L^2 -6*L 4*L^2]/L^3;
 gb=[36 3*L -36 3*L;3*L 4*L^2 -3*L -L^2;-36 -3*L 36 -3*L;3*L -L^2 -3*L 4*L^2]/(30*L);
 for e=1:n,d=2*(e-1)+(1:4);K(d,d)=K(d,d)+kb;G(d,d)=G(d,d)+gb;end
 active=setdiff(1:nd,[1 nd-1]);v=eig(K(active,active),G(active,active));factor=min(v(v>0));err=(factor-pi^2)/pi^2;
 rows(end+1,:)={n,factor,pi^2,err};
end
T=cell2table(rows,'VariableNames',{'Segments','RitzFirstFactor','EulerFirstFactor','RelativeError'});
assert(all(diff(T.RelativeError)<0)&&T.RelativeError(end)<1e-4,'study:EulerBenchmark','Euler spectrum must converge from above.');
writetable(T,fullfile(out,'euler_spectrum_benchmark.csv'));rows={};
for id=["C005_T1" "C005_T4" "D01_N05_T1"]
 E=study_mechanics_prepare(stageRoot,id,4,2500,2500);r=prepare_stability_from_E(E,3,30);s=study_mechanics_spectrum(E,r.ReferencePrestress_N,6,r);
 err=(s.Factors(1)-r.StableLowerFactor)/r.StableLowerFactor;
 assert(abs(err)<.001,'study:FirstSpectrumBenchmark','First Rayleigh-Ritz factor must match exact threshold within0.1%%.');
 assert(err>=-2e-6,'study:RitzOrdering','Conforming Ritz estimate should not be below exact threshold beyond numerical tolerance.');
 assert(max(abs(sum(s.ModeSignatures.^2,1)-1))<1e-8,'study:ModeMetric','Physical signatures must have unit norm.');
 rows(end+1,:)={char(id),r.StableLowerFactor,s.Factors(1),err,max(s.EigenResiduals),numel(s.Factors),s.ExactFirstModeMACs(1)};
 save(fullfile(out,[char(id) '_smoke.mat']),'r','s','-v7.3');
 fprintf('SMOKE %s exact %.9g Ritz %.9g relative %.5g\n',id,r.StableLowerFactor,s.Factors(1),err);
end
T=cell2table(rows,'VariableNames',{'CaseID','ExactLowerFactor','RitzFirstFactor','RelativeDifference','MaximumEigenResidual','PositiveModes','FirstModeMAC'});
writetable(T,fullfile(out,'spectral_smoke_comparison.csv'));
receipt=struct('Pass',true,'MATLAB',version,'ElapsedSeconds',toc(timer),'EulerMeshes',3,'TowerStates',height(T),...
 'MaximumFirstFactorRelativeDifference',max(abs(T.RelativeDifference)),'UTC',char(datetime('now','TimeZone','UTC')));
core_write_json(fullfile(out,'smoke_receipt.json'),receipt);disp(receipt);
end
