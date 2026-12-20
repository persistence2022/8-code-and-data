function receipts=export_c005_validation(segments,out)

if nargin<1,segments=8;end
stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(stageRoot,'code','mechanics'));core_setup_paths(stageRoot);
if nargin<2||isempty(out),out=fullfile(stageRoot,'results','independent_tower_export',char(java.util.UUID.randomUUID));end
if ~isfolder(out),mkdir(out);end
cases={'C005_T1',2500,Inf;'C005_T4',2500,Inf;'C005_T1',Inf,2500};receipts={};
for i=1:size(cases,1)
 caseID=cases{i,1};k2=cases{i,2};k3=cases{i,3};angle=30;lc=3;
 opt=beam_default_options();opt.Segments=segments;opt.ComputeFatigue=false;opt.SwayRatio=0;opt.BowRatio=0;
 cn=struct('Mode','physical','K2_kNm',k2,'K3_kNm',k3);
 E=prepare_prepare_case(caseID,opt,cn);sys=beam_assemble(E,E.OriginalIDs);M=E.Model;cfg=E.Cfg;
 for e=1:numel(sys.ElementCache),sys.ElementCache{e}.Area=E.Sections.Area_mm2(sys.ElementCache{e}.SectionID);end
 ext=lt_external_load_vector(M,cfg.Load.Matrix(lc,:),deg2rad(angle));
 loading=struct('BaseNodes',M.BaseNodes,'InactiveGlobalDofs',sys.Constraint.IndependentDofs(~sys.ActiveReducedDofs),...
   'GravityAcceleration_mm_per_s2',cfg.Load.Matrix(lc,5)*cfg.Material.Gravity*1000,'ExternalNodalLoads',ext);
 job=sprintf('joint_%s_k2_%g_k3_%g_a%d_n%d',caseID,k2,k3,angle,segments);
 folder=fullfile(out,job);if ~isfolder(folder),mkdir(folder);end
 exp=initial_write_abaqus_relative_model(fullfile(folder,[job '.inp']),M,sys.ElementCache,cfg.Material,loading,'buckling');
 exp.Job=job;exp.CaseID=caseID;exp.Connection=cn;exp.LoadCase=lc;exp.AngleDeg=angle;exp.Segments=segments;
 reference=prepare_stability_from_E(E,lc,angle);
 save(fullfile(folder,'matlab_reference.mat'),'reference','-v7');
 jsonref=struct('StableLowerFactor',reference.StableLowerFactor,'UnstableUpperFactor',reference.UnstableUpperFactor,...
   'NormalizedNodalMode',reference.NormalizedNodalMode,'NodeCoordinates_mm',reference.NodeCoordinates_mm,...
   'ReferencePrestress_N',reference.ReferencePrestress_N,'DominantModeMember',reference.DominantModeMember,...
   'DominantModeMemberClass',reference.DominantModeMemberClass,'DominantMemberBendingEnergyFraction',reference.DominantMemberBendingEnergyFraction,...
   'ZeroLoadCondensationError',reference.AugmentedCondensationRelativeError);
 write_json(fullfile(folder,'reference.json'),jsonref);write_json(fullfile(folder,'input_manifest.json'),exp);
 writetable(E.ConnectionEndpoints,fullfile(folder,'connection_endpoints.csv'));
 writetable(reference.MemberModeSummary,fullfile(folder,'member_modes.csv'));
 fprintf('%s MATLAB bracket [%.12g, %.12g], member%d class%d\n',job,reference.StableLowerFactor,reference.UnstableUpperFactor,reference.DominantModeMember,reference.DominantModeMemberClass);
 receipts{end+1}=exp;
end
write_json(fullfile(out,sprintf('export_receipt_n%d.json',segments)),struct('MATLAB',version,'FinishedUTC',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss''Z''')),'Exports',{receipts},'Scope','Selected C005 independent solver checks, not measured joint calibration.'));
end
function write_json(file,data)
f=fopen(file,'w','n','UTF-8');assert(f>0);c=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(data,PrettyPrint=true));
end
