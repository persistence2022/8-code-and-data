function P=study_paths()
P.Stage=fileparts(fileparts(mfilename('fullpath')));
P.Code=fullfile(P.Stage,'code');P.Data=fullfile(P.Stage,'data');
P.Config=fullfile(P.Stage,'config');P.Logs=fullfile(P.Stage,'logs');
P.Results=fullfile(P.Stage,'results');P.Figures=fullfile(P.Stage,'figures');
P.Vendor=fullfile(P.Stage,'vendor','LatticeTowerMechanics');
addpath(genpath(P.Code));addpath(fullfile(P.Vendor,'src'));
end
