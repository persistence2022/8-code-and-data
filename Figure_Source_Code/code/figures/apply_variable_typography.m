function changes=apply_variable_typography(f)

map=jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')),'variable_typography.json')));changes=struct('Old',{},'New',{});
objects=findall(f);props={'String','XTickLabel','YTickLabel','ZTickLabel','DisplayName'};
for i=1:numel(objects)
 h=objects(i);if strcmp(h.Type,'uimenu'),continue;end
 for j=1:numel(props)
  p=props{j};if ~isprop(h,p),continue;end
  old=h.(p);v=old;
  if ischar(v),v=replace_one(v);
  elseif iscell(v)&&all(cellfun(@ischar,v(:))),for k=1:numel(v),v{k}=replace_one(v{k});end
  elseif isstring(v),for k=1:numel(v),v(k)=string(replace_one(char(v(k))));end
  end
  if ~isequal(v,old),h.(p)=v;end
 end
end
 function s=replace_one(s)
  k=find(strcmp({map.Old},s),1);
  if ~isempty(k),changes(end+1)=struct('Old',s,'New',map(k).New);s=map(k).New;end
 end
end
