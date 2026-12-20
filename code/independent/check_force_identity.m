function receipt=check_force_identity(dest)

root=fileparts(fileparts(fileparts(mfilename('fullpath'))));addpath(fullfile(root,'code','mechanics'));core_setup_paths(root);addpath(fullfile(root,'code','mass'));
if nargin<1||isempty(dest),dest=fullfile(root,'results','independent_diagnostics',char(java.util.UUID.randomUUID));end
if ~isfolder(dest),mkdir(dest);end

in=load(fullfile(root,'checks','mass','D01_N06_T1_harmonic_box.mat'));opt=beam_default_options();opt.Segments=in.Q.Segments;opt.ComputeFatigue=false;opt.SwayRatio=0;opt.BowRatio=0;E=prepare_prepare_design(in.cfg,in.ids,opt,in.H.Connection);H=core_prestress_harmonics(E);p=jsondecode(fileread(fullfile(root,'protocol','continuous_direction_stability_initial.json')));
names={'SectionIDs','ConnectionSpring','Geometry','LoadMatrix','Options'};rows=cell(0,3);
for j=1:numel(names)
 A=E;
 switch j
 case 1,A.OriginalIDs(1)=A.OriginalIDs(1)+1;
 case 2,k=find(isfinite(A.Springs),1);A.Springs(k)=A.Springs(k)+1;
 case 3,A.Model.Nodes(1,1)=A.Model.Nodes(1,1)+1;
 case 4,A.Cfg.Load.Matrix(1,1)=A.Cfg.Load.Matrix(1,1)+1;
 case 5,A.Options.Segments=A.Options.Segments+1;
 end
 caught=false;why='';try,core_continuous_stability(A,H,p);catch err,why=err.identifier;caught=strcmp(why,'study:ForceIdentityMismatch');end
 rows(end+1,:)={names{j},caught,why};
end
bad=p;bad.AcceptanceFactor=.999;caught=false;why='';try,core_continuous_stability(E,H,bad);catch err,why=err.identifier;caught=strcmp(why,'study:InvalidAcceptanceFactor');end;rows(end+1,:)={'SubunitAcceptanceFactor',caught,why};
T=cell2table(rows,'VariableNames',{'Mutation','ExpectedRejection','Identifier'});writetable(T,fullfile(dest,'force_identity_checks.csv'));receipt=struct('Pass',all(T.ExpectedRejection),'Checks',height(T),'Scope','Reject mismatched force caches; an identity key is provenance, not a cryptographic proof of the numeric contents of H.');core_write_json(fullfile(dest,'force_identity_receipt.json'),receipt);disp(T);assert(receipt.Pass);
end
