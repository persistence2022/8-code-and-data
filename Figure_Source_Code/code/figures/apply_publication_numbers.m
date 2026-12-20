function changes=apply_publication_numbers(f,id)



here=fileparts(mfilename('fullpath'));map=jsondecode(fileread(fullfile(here,'publication_display_values.json')));map=map(strcmp({map.FigureID},id));changes={};
tt=findall(f,'Type','text');
for i=1:numel(map)
 m=map(i);found=[];
 for t=tt'
  if ~(ischar(t.String)||isscalar(string(t.String))),continue;end
  a=ancestor(t,'axes');if isempty(a),continue;end
  if max(abs(t.Position(:)-m.Position(:)))<1e-7&&max(abs(a.Position(:)-m.AxesPosition(:)))<1e-7,found=t;break;end
 end
 if isempty(found)
  for t=tt',if ischar(t.String)&&strcmp(t.String,m.Text),found=t;break;end,end
 end
 assert(~isempty(found),'Figures:DisplayBinding','Result annotation binding missing in %s',id);
 old=found.String;if ~strcmp(old,m.Text),found.String=m.Text;changes{end+1}=struct('Old',{old},'New',{m.Text});end
end
for h=findall(f)'
 if strcmp(h.Type,'uimenu'),continue;end
 for prop={'String','Label','XTickLabel','YTickLabel','ZTickLabel','DisplayName'}
  if ~isprop(h,prop{1}),continue;end;old=h.(prop{1});
  if ischar(old),new=wording(old);elseif iscellstr(old),new=cellfun(@wording,old,'UniformOutput',false);elseif isstring(old),new=arrayfun(@(s)string(wording(char(s))),old);else,continue;end
  if ~isequal(old,new),h.(prop{1})=new;changes{end+1}=struct('Old',{old},'New',{new});end
 end
end
if strcmp(id,'F06')
 for a=findall(f,'Type','axes')',if a.Position(1)>.6,a.Layer='bottom';end,end
 for t=findall(f,'Type','text')'
  if ~ischar(t.String),continue;end;a=ancestor(t,'axes');if isempty(a)||a.Position(1)<.6,continue;end
  if ~isempty(regexp(t.String,'^\+\d+\.\d{4}$','once')),t.Position(1)=-.15;t.HorizontalAlignment='right';t.Color=[.09 .14 .18];end
  if ~isempty(regexp(t.String,'^\d{3}\.\d{4}$','once')),v=str2double(t.String);t.Position(1)=v-5;t.HorizontalAlignment='right';t.Color=[1 1 1];t.BackgroundColor=[0 127/255 102/255];t.Margin=.4;end
 end
elseif strcmp(id,'F12')
 for t=findall(f,'Type','text')'
  if ischar(t.String)&&strcmp(t.String,'352.2270 t'),t.Position=[1.45 1.0011 0];end
 end
end
drawnow;
end
function s=wording(s)
pairs={...
'Lattice height: ','Lattice height ';...
'Upper contrast:  ','Upper contrast ';...
'Validated mass: small start (t)','Validated mass from small start (t)';...
'Validated mass: mid start (t)','Validated mass from mid start (t)';...
'Nominal repaired starts: ','Repaired nominal starts ';...
'Further common repair: ','Further common repair ';...
'Common 0.5° qualified: ','Qualified at 0.5°, ';...
'First 1° pass: ','Passed at 1°, ';...
'Continuous box trials: ','Continuous box trials ';...
'Envelopes on fine grids: ','Envelopes on fine grids ';...
'Batch wall time: ','Batch wall time ';...
'Search: ','Search ';...
'Compatible with current witnesses: ','Compatible witnesses, ';...
'Fibre: old/new','Fibre angles (°)';...
'Max scaled sector error: ','Maximum scaled sector error '};
for k=1:size(pairs,1),s=strrep(s,pairs{k,1},pairs{k,2});end
s=strrep(s,':',',');s=strrep(s,';',',');s=strrep(s,'—',', ');s=strrep(s,'–',' to ');
end
