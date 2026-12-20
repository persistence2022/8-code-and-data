function summary=study_run_fixed(caseFile,phase,workers,topologies)
if nargin<3,workers=4;end
if nargin<4,topologies=1:6;end
summary=study_run_batch('fixed',caseFile,phase,0,workers,topologies);
end
