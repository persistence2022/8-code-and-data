function E=prepare_prepare_case(caseID,opt,connection)
stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));root=fullfile(stageRoot,'vendor','Code_and_Data');
a=load(fullfile(root,'research','data','derived','selected_designs',[char(caseID) '.mat']));cfg=study_case_config(a.caseRow,opt.AngleStep);
E=prepare_prepare_design(cfg,a.sectionIDs,opt,connection);E.CaseID=char(caseID);E.SourceCase=a.caseRow;
end
