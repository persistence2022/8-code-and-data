function P=reference_paths()

P.Stage=fileparts(fileparts(mfilename('fullpath')));
P.Code=fullfile(P.Stage,'code');P.Data=fullfile(P.Stage,'data');
P.Results=fullfile(P.Stage,'results');P.Config=fullfile(P.Stage,'config');
P.Figures=fullfile(P.Stage,'figures');P.Logs=fullfile(P.Stage,'logs');
P.Baseline=fullfile(P.Stage,'vendor','reference_engine');
addpath(genpath(fullfile(P.Baseline,'code')));
addpath(fullfile(P.Baseline,'vendor','LatticeTowerMechanics','src'));
addpath(genpath(P.Code));
end
