function E=study_mechanics_prepare(stageRoot,caseID,segments,k2,k3)

core_setup_paths(stageRoot);o=beam_default_options();o.Segments=segments;o.ComputeFatigue=false;
c=struct('Mode','physical','K2_kNm',k2,'K3_kNm',k3);
if startsWith(string(caseID),'C005')
 E=prepare_prepare_case(caseID,o,c);return
end
a=load(fullfile(stageRoot,'inputs','mass',[char(caseID) '.mat']));d=a.caseData;
cfg=study_case_config(d.Row,d.Cfg.Analysis.AngleStepDeg);old=d.Cfg;test=cfg;
for path={{'Fatigue','MarkovWorkbook'},{'Frequency','TubularWorkbook'},{'Output','Directory'}}
 q=path{1};old.(q{1}).(q{2})='';test.(q{1}).(q{2})='';
end
assert(isequaln(old,test),'study:DesignConfigDrift','Only portable input/output paths may differ.');
p=fullfile(computation_archive(stageRoot,'mass'),char(caseID),'completed.json');
w=jsondecode(fileread(p));assert(w.CommonQualified,'study:NoQualifiedWitness','Expected archived common qualified witness.');
E=prepare_prepare_design(cfg,w.CommonIDs,o,c);E.CaseID=char(caseID);E.SourceCase=d.Row;
end
