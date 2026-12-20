function h=core_model_identity(E)

p=struct('Cfg',E.Cfg,'IDs',E.OriginalIDs,'Options',E.Options,'Nodes',E.Model.Nodes,'Elements',E.Model.Elements,'Sections',E.Sections,'Springs',E.Springs,'Connection',E.Connection);
h=study_sha256(jsonencode(p,ConvertInfAndNaN=false),false);
end
