function z=core_compact_envelope(z)

removed={};
if isfield(z,'FullDisplacements'),z=rmfield(z,'FullDisplacements');removed{end+1}='FullDisplacements';end
names={'TransferMy_MPa_per_Nmm','TransferMz_MPa_per_Nmm','PermanentMeanStress_MPa','MemberDamageMy'};
for j=1:numel(names),if isfield(z.Fatigue,names{j}),z.Fatigue=rmfield(z.Fatigue,names{j});removed{end+1}=['Fatigue.' names{j}];end;end
z.Storage=struct('OmittedRegenerableFields',{removed},'Reconstruction','core_connection_envelope or lt_analyze_envelope with saved config, catalogue and section vector. No acceptance field is omitted.');
end
