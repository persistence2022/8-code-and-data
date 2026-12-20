function files=build_workflow_diagram
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
stem=fullfile(root,'figures','F01_workflow','F01_workflow');
extensions={'.pptx','.pdf','.emf','.svg'};files=cell(size(extensions));
for j=1:numel(extensions),files{j}=[stem extensions{j}];assert(isfile(files{j}));end
fprintf('Figure 1 uses the editable PowerPoint source and its supplied vector exports.\n');
end
