function stageRoot=core_mass_init(stageRoot)
if nargin<1||isempty(stageRoot),stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
stageRoot=char(java.io.File(stageRoot).getCanonicalPath());
addpath(fullfile(stageRoot,'code','mass'),fullfile(stageRoot,'code','mechanics'));
core_setup_paths(stageRoot);rng(20261015,'twister');maxNumCompThreads(4);
assert(license('test','MATLAB')==1);
end
