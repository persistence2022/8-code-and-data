function cfg=core_portable_config(caseData)

cfg=caseData.Cfg;fresh=study_case_config(caseData.Row,cfg.Analysis.AngleStepDeg);
oldComparison=cfg;newComparison=fresh;
oldComparison.Fatigue.MarkovWorkbook='';newComparison.Fatigue.MarkovWorkbook='';
oldComparison.Frequency.TubularWorkbook='';newComparison.Frequency.TubularWorkbook='';
oldComparison.Output.Directory='';newComparison.Output.Directory='';
assert(isequaln(oldComparison,newComparison),'study:ConfigDrift','Regenerate geometry for changed scientific defaults; only declared file/output paths may be rebound.');
cfg.Fatigue.MarkovWorkbook=fresh.Fatigue.MarkovWorkbook;
cfg.Frequency.TubularWorkbook=fresh.Frequency.TubularWorkbook;
cfg.Output.Directory=fresh.Output.Directory;
assert(isfile(cfg.Fatigue.MarkovWorkbook),'study:MissingFatigueInput','The stage-local fatigue workbook is missing.');
end
