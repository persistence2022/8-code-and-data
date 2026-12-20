function receipt=run_full_witness_sampling(packageRoot,outputDirectory)

if nargin<2,outputDirectory=[];end
addpath(packageRoot);receipt=run_reproduction('refined-envelopes',outputDirectory);
end
