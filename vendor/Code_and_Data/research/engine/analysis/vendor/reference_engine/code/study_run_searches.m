function summary=study_run_searches(caseFile,phase,budget,workers,topologies)
if nargin<3,budget=48;end
if nargin<4,workers=4;end
if nargin<5,topologies=1:6;end
summary=study_run_batch('search',caseFile,phase,budget,workers,topologies);
end
