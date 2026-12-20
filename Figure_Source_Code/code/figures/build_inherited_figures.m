function build_inherited_figures(numbers)

here=fileparts(mfilename('fullpath'));stage=fileparts(fileparts(here));
builders={'build_figure02_geometry','build_figure03_certificates','build_figure04_domain','build_figure05_physical',...
 'build_figure06_intervention','build_figure07_dual_axis','build_figure08_validation','build_figure09_continuous',...
 '','','build_figure12_search_cost'};
if nargin<1,numbers=[2:9 12];end
for number=numbers
 j=number-1;
 feval(builders{j});id=sprintf('F%02d',j+1);dd=dir(fullfile(stage,'figures',[id '_*']));dd=dd([dd.isdir]);assert(numel(dd)==1);
 out=fullfile(dd.folder,dd.name);ff=dir(fullfile(out,[id '*.fig']));assert(numel(ff)==1);[~,stem]=fileparts(ff.name);
 receipt=jsondecode(fileread(fullfile(out,'figure_parameters.json')));f=openfig(fullfile(out,ff.name),'invisible');
 scope='Archived numerical evidence with native vector objects.';if isfield(receipt,'ScientificData'),scope=[scope ' ' receipt.ScientificData];end
 study_export_figure(f,stage,dd.name,stem,receipt.FinalSize_mm,scope);
 fprintf('Figure %s exported.\n',id);
end
end
