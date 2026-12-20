function count=apply_figure_wording(f,figureID)

here=fileparts(mfilename('fullpath'));
map=jsondecode(fileread(fullfile(here,'figure_text_map.json')));
map=map.Replacements(strcmp({map.Replacements.FigureID},figureID));
count=0;hh=findall(f);properties={'String','XTickLabel','YTickLabel','ZTickLabel','DisplayName'};
for j=1:numel(hh)
 if strcmp(get(hh(j),'Type'),'uimenu'),continue;end
 for k=1:numel(properties)
  prop=properties{k};if ~isprop(hh(j),prop),continue;end
  value=get(hh(j),prop);original=value;
  if ischar(value)
   for n=1:numel(map),if strcmp(value,map(n).SourceText),value=map(n).DisplayText;count=count+1;break;end,end
  elseif iscell(value)&&all(cellfun(@ischar,value(:)))
   for t=1:numel(value),for n=1:numel(map),if strcmp(value{t},map(n).SourceText),value{t}=map(n).DisplayText;count=count+1;break;end,end,end
  elseif isstring(value)
   for t=1:numel(value),for n=1:numel(map),if strcmp(value(t),map(n).SourceText),value(t)=map(n).DisplayText;count=count+1;break;end,end,end
  end
  if ~isequal(value,original),set(hh(j),prop,value);end
 end
end
end
