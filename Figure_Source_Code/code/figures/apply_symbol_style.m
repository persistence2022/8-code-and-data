function changes=apply_symbol_style(f,id)



changes=struct('ObjectType',{},'Property',{},'Old',{},'New',{});
hh=findall(f);props={'String','Label','XTickLabel','YTickLabel','ZTickLabel','DisplayName'};
for h=hh'
 if strcmp(h.Type,'uimenu'),continue;end
 for j=1:numel(props)
  p=props{j};if ~isprop(h,p),continue;end;old=h.(p);v=old;
  if ischar(v),v=convert(v);
  elseif iscell(v)&&all(cellfun(@ischar,v(:))),for k=1:numel(v),v{k}=convert(v{k});end
  elseif isstring(v),for k=1:numel(v),v(k)=string(convert(char(v(k))));end
  end
  if ~isequal(v,old),h.(p)=v;changes(end+1)=struct('ObjectType',h.Type,'Property',p,'Old',{old},'New',{v});end
 end
 if strcmp(h.Type,'text')
  s=join(string(h.String));if (strcmp(id,'F03')&&contains(s,'\Delta {\itL}'))||(strcmp(id,'F20')&&s=="\Delta {\itD}"),h.FontWeight='normal';end
  if strcmp(id,'F02'),token=regexp(char(s),'^count = (\d+)$','tokens','once');if ~isempty(token),h.String={'count',['= ' token{1}]};h.VerticalAlignment='top';p=h.Position;p(2)=8.95;h.Position=p;end,end
  if strcmp(id,'F13')&&~isempty(regexp(char(s),'^\d+\.\d+ %$','once')),h.BackgroundColor='white';h.Margin=.6;end
 end
end
if strcmp(id,'F16')
 for a=findall(f,'Type','axes')'
  if isequal(a.XLim,[.5 5.5])&&isequal(a.YLim,[.5 5.5])
   a.XTickLabel={'250','1000','2500','10000','100000'};a.YTickLabel=a.XTickLabel;a.XTickLabelRotation=0;
  end
 end
end
drawnow;
 function s=convert(s)
  if strcmp(id,'F02')
   if contains(s,'\theta_{face}'),s=strrep(s,'\theta_{face}','{\it\theta}_{face}');end
   token=regexp(s,'^\{\\itn\}=(\d+)$','tokens','once');if ~isempty(token),s=['count = ' token{1}];end
  end
  if ismember(id,{'F05','F06'}),s=strrep(s,'{\itP}_{0}','{\bf\itP}_{0}');s=strrep(s,'{\itP}_{\infty}','{\bf\itP}_{\infty}');end
  if strcmp(id,'F06'),s=strrep(s,'{\itK}_{0}','{\bf\itK}_{0}');s=strrep(s,'{\itK}_{\infty}','{\bf\itK}_{\infty}');end
  if strcmp(id,'F03'),s=strrep(s,'{\it\Delta L}','\Delta {\itL}');end
  if strcmp(id,'F20'),s=strrep(s,'{\it\Delta D}','\Delta {\itD}');end
  s=regexprep(s,'(?<=\d)%',' %');
  degree=char(176);minus=char(8722);
  s=strrep(s,'40 to 50 deg',['40' degree ' to 50' degree]);
  s=strrep(s,'minimum of 0 and 30 deg',['minimum of 0' degree ' and 30' degree]);
  s=strrep(s,'(deg)',['(' degree ')']);
  s=regexprep(s,'(\d+(?:\.\d+)?)\s+deg(?![A-Za-z])',['$1' degree]);
  s=regexprep(s,'-(?=\d)',minus);
  s=strrep(s,'1 - translation MAC',['1 ' minus ' translation MAC']);
 end
end
