function cfg=study_case_config(row,angleStep)

if nargin<2,angleStep=5;end
P=study_paths();cfg=lt_default_config();cfg.Version='elastic-frame-research';
cfg.CaseName=char(row.CaseID);cfg.Geometry.Topology=row.Topology;
cfg.Geometry.Edge=row.Edge;cfg.Geometry.Nseg=row.Nseg;
cfg.Geometry.Db=row.Db_mm;cfg.Geometry.Eta=row.Eta;
cfg.Load.GravityAxialScale=1;cfg.Load.GravityTransverseScale=1;
cfg.Analysis.AngleMode='grid';cfg.Analysis.AngleStepDeg=angleStep;
cfg.Analysis.AnglePhaseDeg=0;cfg.Analysis.LoadBatchSize=2048;
cfg.Frequency.Enabled=false;cfg.Fatigue.Enabled=true;
cfg.Optimization.Verbose=false;cfg.MultiResolution.Enabled=false;
cfg.Output.Directory=fullfile(P.Results,'unused_vendor_export');
cfg=lt_validate_config(cfg);
end
