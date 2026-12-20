function finalize_native_figures

stage=fileparts(fileparts(fileparts(mfilename('fullpath'))));dirs=dir(fullfile(stage,'figures','F*'));dirs=dirs([dirs.isdir]);
assert(numel(dirs)==20);
for j=1:numel(dirs)
 folder=dirs(j).name;out=fullfile(dirs(j).folder,folder);ff=dir(fullfile(out,'F*.fig'));assert(numel(ff)==1);[~,stem]=fileparts(ff.name);r=jsondecode(fileread(fullfile(out,'figure_parameters.json')));
 if startsWith(folder,'F19_')||startsWith(folder,'F20_'),continue;end
 f=openfig(fullfile(out,ff.name),'invisible');scope='Recorded scientific data.';if isfield(r,'ScientificData'),scope=r.ScientificData;end
 study_export_figure(f,stage,folder,stem,r.FinalSize_mm,scope);fprintf('Final native export %s\n',stem);
end
end
