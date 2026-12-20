function records=computation_direction_inputs(stage,witnessRun,extra)
if nargin<3,extra={};end
[~,base]=core_mass_context(stage);paths=cell(1,numel(base));
for j=1:numel(base),paths{j}=fullfile(stage,base(j).Path);end
paths=[paths,{fullfile(stage,'code','analysis','matlab'),fullfile(stage,'inputs','directional'),fullfile(stage,'inputs','archive_selection.json')},extra];
for id={'D01_N06_T1','D01_N06_T4'},paths{end+1}=fullfile(witnessRun,id{1},'completed.json');end
records=computation_inputs(stage,paths,false);
end
