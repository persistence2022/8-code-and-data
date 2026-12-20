function identity=initial_stability_cache_identity(context,caseID,options,loadCase,angleDeg)

identity=struct('Schema',1,'ContextSHA256',context.SHA256,'CaseID',char(caseID),...
 'OptionsJSON',jsonencode(options,ConvertInfAndNaN=false),'LoadCase',loadCase,'AngleDeg',angleDeg);
identity.SHA256=study_sha256(jsonencode(identity));
end
