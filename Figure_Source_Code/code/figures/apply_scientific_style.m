function apply_scientific_style(f,id,stage)

if isappdata(f,'CompactLayout_mm'),return;end
here=fileparts(mfilename('fullpath'));cfg=jsondecode(fileread(fullfile(here,'unified_visual_style.json')));sc=cfg.source_matlab_width_mm/cfg.target_figure_width_mm;
P=cfg.palette;B=hex(P.X3);O=hex(P.Lambda);G=hex(P.teal);V=hex(P.purple);C=hex(P.sky);K=hex(P.ink);R=hex(P.reference);S=hex(P.structure);W=cfg.line_width_pt_at_target;M=cfg.markers_at_target;
aa=findall(f,'Type','axes');can=aa(arrayfun(@(a)max(abs(a.Position-[0 0 1 1]))<1e-8,aa));assert(numel(can)==1);
for a=aa'
 a.FontName=cfg.font_at_target.family;a.FontSize=cfg.font_at_target.tick_legend_pt*sc;a.LineWidth=W.axes*sc;a.GridColor=hex(P.grid);a.GridAlpha=.65;a.XMinorGrid='off';a.YMinorGrid='off';a.ZMinorGrid='off';
 if isprop(a,'GridLineWidth'),a.GridLineWidth=.35*sc;end
 if isprop(a,'LabelFontSizeMultiplier'),a.LabelFontSizeMultiplier=1;end
 if ~isequal(a,can),if isnumeric(a.XColor),a.XColor=K;end;if isnumeric(a.YColor),a.YColor=K;end;if isnumeric(a.ZColor),a.ZColor=K;end;end
end
for t=findall(f,'Type','text')'
 t.FontName=cfg.font_at_target.family;t.FontSize=cfg.font_at_target.annotation_pt*sc;
 if strcmp(t.Tag,'PublicationPanelLabel'),t.FontSize=cfg.font_at_target.panel_label_pt*sc;t.FontWeight='bold';t.Color=K;end
end
for a=aa'
 for t=[a.XLabel,a.YLabel,a.ZLabel],t.FontSize=cfg.font_at_target.axis_label_pt*sc;end
 if isequal(a,can),continue;end
 for h=findall(a,'Type','line')'
  if strcmp(h.LineStyle,'none'),h.LineWidth=M.edge_pt*sc;else,h.LineWidth=W.primary*sc;end
  if ~strcmp(h.Marker,'none'),h.MarkerSize=M.ordinary_pt*sc;end
 end
 for h=findall(a,'Type','stair')',h.LineWidth=W.primary*sc;end
 for h=findall(a,'Type','constantline')',if isprop(h,'Alpha'),h.Alpha=1;end;h.Color=R;h.LineWidth=W.reference*sc;if ~strcmp(h.LineStyle,'-'),h.LineStyle=':';end,end
 for h=findall(a,'Type','patch')',if isnumeric(h.EdgeColor),h.LineWidth=W.region_border*sc;end,end
end
for lg=findall(f,'Type','legend')',lg.FontName=cfg.font_at_target.family;lg.FontSize=cfg.font_at_target.tick_legend_pt*sc;lg.Box='off';lg.AutoUpdate='off';end
switch id
 case 'F02'
  for t=findall(f,'Type','text')',if contains(string(t.String),'Reference band from'),t.String='40 to 50 deg';end,end
  a=axcontains('YLabel','Angle projected');topology_display(a);
  top=aa(arrayfun(@(a)isempty(a.XLabel.String)&&isempty(a.YLabel.String)&&~isequal(a,can),aa));[~,o]=sort(arrayfun(@(a)a.Position(1),top));top=top(o);assert(numel(top)==2);
  for j=1:2,co=B;if j==2,co=O;end;for h=findall(top(j),'Type','line')',h.Color=co;h.LineWidth=W.ordinary_structure*sc;h.Tag='TopologyGeometry';end,end
  for h=findall(can,'Type','line')',h.LineWidth=3*sc;end
 case 'F03'
  a=axcontains('XLabel','Acceptance parameter');h=findall(a,'Type','line');assert(numel(h)==1);h.Color=O;h.LineWidth=W.bound_interval*sc;h.LineStyle='--';h.Tag='LambdaLowerBound';
  for h=findall(a,'Type','constantline')',if contains(h.DisplayName,'Archived'),h.Color=B;h.LineWidth=W.bound_interval*sc;h.LineStyle='-';h.Tag='X3QualifiedUpperBound';end,end
  a=axcontains('XLabel','Family rank');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==43);for j=1:40,ll(j).Color=hex(P.structure);ll(j).LineWidth=W.auxiliary*sc;end;ll(43).Color=O;ll(43).LineWidth=W.summary*sc;
 case 'F04'
  a=axcontains('YLabel','Angle projected');topology_display(a);
  small=aa(arrayfun(@(a)numel(findall(a,'Type','line'))==4,aa));assert(numel(small)==8);
  for a=small'
   ll=flipud(findall(a,'Type','line'));
   for j=1:2,h=ll(2*j-1);topo(h,j);h.LineStyle='--';h.MarkerFaceColor='w';h.MarkerSize=M.dense_pt*sc;h.LineWidth=W.bound_interval*sc;h.Tag='NecessaryLowerBound';h=ll(2*j);topo(h,j);h.Marker='d';h.MarkerFaceColor='w';h.MarkerSize=M.selected_pt*sc;h.Tag='SelectedLowerMinimum';end
  end
 case 'F05'
  for a=aa'
   if isequal(a,can),continue;end
   ll=flipud(findall(a,'Type','line'));
   if numel(ll)==4
    for j=1:4,topo(ll(j),ceil(j/2));ll(j).MarkerFaceColor='w';if mod(j,2),ll(j).LineStyle='-';else,ll(j).LineStyle='--';end;end
   elseif numel(ll)==12
    for j=1:4,h=ll(3*j-2);h.Color=R;h.LineWidth=W.bound_interval*sc;h=ll(3*j-1);h.Color=R;h.Marker='o';h.MarkerSize=M.selected_pt*sc;h=ll(3*j);topo(h,1+(j>2));h.Marker='d';h.MarkerFaceColor=h.Color;h.MarkerSize=M.selected_pt*sc;end
   end
  end
  keys=flipud(findall(can,'Type','line'));assert(numel(keys)==6);for j=1:4,topo(keys(j),ceil(j/2));keys(j).LineWidth=W.primary*sc;keys(j).MarkerSize=M.dense_pt*sc;end
 case 'F06' 
  a=axcontains('XLabel','Restraint at');bars=findall(a,'Type','bar');set(bars,'FaceColor',G);
  a=axcontains('XLabel','Axial field');bars=findall(a,'Type','bar');set(bars,'FaceColor',O);
  a=axcontains('XLabel','Normalized restraint');ll=findall(a,'Type','line');
  for h=ll'
   if strcmp(h.DisplayName,'0 deg'),h.Color=K;h.LineStyle='-';h.Marker='o';
   elseif strcmp(h.DisplayName,'30 deg'),h.Color=R;h.LineStyle='--';h.Marker='^';
   else,h.Color=G;h.LineStyle='-.';h.Marker='s';end
  end
 case 'F07'
  a=axcontains('XLabel','Physical');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==2);ll(1).Color=G;ll(2).Color=K;ll(1).LineStyle='-';ll(2).LineStyle='--';ll(1).Marker='o';ll(2).Marker='s';

  a=axcontains('YLabel','Material bending energy');bb=flipud(findall(a,'Type','bar'));cc=[R;G;V];for j=1:3,bb(j).FaceColor=cc(j,:);end
  pp=flipud(findall(can,'Type','patch'));assert(numel(pp)==31);for j=1:3,pp(j).FaceColor=cc(j,:);end
  T=readtable(fullfile(stage,'figures','F07_dual_axis_mechanisms','data','states.csv'),'TextType','string');ks=[0 250 1000 2500 10000 100000 Inf];ids=["C005_T1","C005_T1","C005_T4","C005_T4"];ang=[0 30 0 30];n=3;
  for i=1:4,for j=1:7,q=T(T.CaseID==ids(i)&T.AngleDeg==ang(i)&T.K2_kNm==ks(j)&isinf(T.K3_kNm)&T.Purpose=="formal"&T.FieldTag=="own",:);n=n+1;pp(n).FaceColor=.18*cc(q.DominantClass,:)+.82;pp(n).LineWidth=W.region_border*sc;end,end
 case 'F08'
  for t=findall(f,'Type','text')',if contains(string(t.String),'48 designs in 8 outer blocks'),t.String='48 designs, 8 outer blocks, 60,324 checks';end,end


  a=axcontains('YLabel','Relative discrepancy');lg=findall(f,'Type','legend');
  for h=lg',if any(string(h.String)=="Displacement"),h.Units='normalized';q=h.Position;p=a.Position;h.Location='none';h.Position=[p(1)+p(3)-q(3),p(2)+.58*p(4),q(3),q(4)];h.Color='white';end,end

  a=axcontains('YLabel','Factor relative discrepancy');set(findall(a,'Type','line'),'Color',B,'MarkerFaceColor',B);
  a=axcontains('YLabel','translation MAC');set(findall(a,'Type','line'),'Color',V,'MarkerEdgeColor',V);
  a=axcontains('YLabel','reconstruction');set(findall(a,'Type','line'),'Color',G,'MarkerFaceColor',G);
 case 'F09'
  a=axcontains('YLabel','Lower bound on');topology_display(a);for h=findall(a,'Type','line')',h.LineStyle='--';h.MarkerFaceColor='w';h.LineWidth=W.bound_interval*sc;end
  a=axcontains('YLabel','Wall time');topology_display(a);
  a=aa(arrayfun(@(a)hasnamedline(a,'End I'),aa));assert(numel(a)==1);
  ll=flipud(findall(a,'Type','line'));ll(1).Color=G;ll(1).LineStyle='-';ll(2).Color=V;ll(2).LineStyle='--';for j=3:numel(ll),ll(j).Color=K;ll(j).MarkerEdgeColor=K;ll(j).MarkerSize=M.dense_pt*sc;end
  a=aa(arrayfun(@(a)hasnamedline(a,'Actual maximum'),aa));assert(numel(a)==1);ll=flipud(findall(a,'Type','line'));ll(1).Color=K;ll(2).Color=G;ll(2).LineStyle='--';ll(2).LineWidth=W.bound_interval*sc;ll(3).Color=R;ll(3).LineStyle=':';ll(3).LineWidth=W.reference*sc;
 case 'F10'
  a=axcontains('XLabel','Mass (t)');a.XLabel.String='Mass (t), necessary {\itL} to qualified {\itU}';ll=flipud(findall(a,'Type','line'));assert(numel(ll)==144);
  for j=1:48,t=1+mod(j-1,2);for h=ll(3*j-2:3*j)',topo(h,t);end;ll(3*j-2).Marker='none';ll(3*j-2).LineWidth=W.bound_interval*sc;lo=ll(3*j-1);hi=ll(3*j);lo.MarkerFaceColor='w';lo.MarkerSize=M.dense_pt*sc;hi.MarkerFaceColor=hi.Color;hi.MarkerSize=M.dense_pt*sc;lo.Tag='NecessaryLowerEndpoint';hi.Tag='QualifiedUpperEndpoint';end
  a=axcontains('XLabel','Symmetric mass');for h=findall(a,'Type','line')',h.LineWidth=W.bound_interval*sc;h.MarkerSize=M.selected_pt*sc;end
  keys=flipud(findall(can,'Type','line'));assert(numel(keys)==2);for j=1:2,topo(keys(j),j);keys(j).LineWidth=W.bound_interval*sc;keys(j).MarkerSize=M.dense_pt*sc;end
 case 'F11'
  small=aa(arrayfun(@(a)numel(findall(a,'Type','line'))==6,aa));assert(numel(small)==8);
  for a=small'
   ll=flipud(findall(a,'Type','line'));
   for j=1:2,lo=ll(3*j-2);hi=ll(3*j-1);sel=ll(3*j);topo(lo,j);topo(hi,j);topo(sel,j);lo.LineStyle='--';hi.LineStyle='-';lo.MarkerFaceColor='w';hi.MarkerFaceColor=hi.Color;lo.MarkerSize=M.dense_pt*sc;hi.MarkerSize=M.dense_pt*sc;lo.LineWidth=W.bound_interval*sc;hi.LineWidth=W.bound_interval*sc;sel.Marker='d';sel.MarkerFaceColor=sel.Color;sel.MarkerSize=M.selected_pt*sc;lo.Tag='NecessaryLowerBound';hi.Tag='QualifiedUpperBound';sel.Tag='SelectedQualifiedMinimum';end
  end
  a=axcontains('YLabel','Symmetric contrast');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==24);for j=1:8,ll(3*j-2).LineWidth=W.bound_interval*sc;ll(3*j-1).MarkerSize=6*sc;ll(3*j).MarkerSize=6*sc;end
  keys=flipud(findall(can,'Type','line'));assert(numel(keys)==2);for j=1:2,topo(keys(j),j);keys(j).LineWidth=W.bound_interval*sc;keys(j).MarkerFaceColor=keys(j).Color;keys(j).MarkerSize=M.dense_pt*sc;end
 case 'F12'
  d=fullfile(stage,'figures','F12_search_and_qualification','data');T=readtable(fullfile(d,'start_comparison.csv'),'TextType','string');ids=unique(T.CaseID,'stable');a=axcontains('XLabel','Validated mass:');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==49);for j=1:48,q=T(T.CaseID==ids(j),:);topo(ll(j),1+(q.Topology(1)==4));end;ll(49).Color=R;ll(49).LineWidth=W.reference*sc;
  T=readtable(fullfile(d,'qualification_costs.csv'),'TextType','string');a=axcontains('YLabel','Elapsed time per case');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==48);for j=1:48,topo(ll(j),1+(T.Topology(j)==4));end
  a=axcontains('YLabel','Maximum acceptance');h=findall(a,'Type','line');h.Color=G;h.MarkerFaceColor='w';
  keys=flipud(findall(can,'Type','line'));assert(numel(keys)==2);for j=1:2,topo(keys(j),j);keys(j).MarkerFaceColor=keys(j).Color;end
 case 'F13'

  a=axcontains('XLabel','{\itL}_{\Lambda}');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==3);ll(1).Color=G;ll(1).LineWidth=W.bound_interval*sc;ll(2).Color=B;ll(2).MarkerSize=M.ordinary_pt*sc;ll(3).Color=V;ll(3).MarkerFaceColor=V;ll(3).MarkerSize=M.selected_pt*sc;
 case 'F14'
  a=axcontains('XLabel','Test factor');T=readtable(fullfile(stage,'figures','F14_directional_partition','data','n4_conditions.csv'),'TextType','string');betas=[1.0001 1.02 1.1 1.25 1.5];tx=findall(a,'Type','text');pp=flipud(findall(a,'Type','patch'));assert(numel(pp)==30);
  for row=1:6,tp=1;if row>3,tp=4;end;ks=[0 2500 25000];kv=ks(mod(row-1,3)+1);for col=1:5,q=T(T.Topology==tp&T.K2_kNm_rad==kv&abs(T.Beta-betas(col))<1e-8,:);if isempty(q),continue;end;code='U';co=hex(P.original);tc=K;if q.Method=="row partition",code='R';co=G;tc=[1 1 1];elseif q.Method=="angle partition",code='A';co=B;tc=[1 1 1];end;pp((row-1)*5+col).FaceColor=co;for t=tx',if max(abs(t.Position(1:2)-[col row]))<1e-8,t.String=sprintf('%s %d',code,q.Trials);t.Color=tc;end,end;end,end
  for t=findall(can,'Type','text')',z=string(t.String);if z=="Row partition",t.String='R row partition';elseif z=="Angle partition",t.String='A angle partition';elseif z=="Unresolved",t.String='U unresolved';t.Color=K;end,end
  a=aa(arrayfun(@(a)numel(findall(a,'Type','bar'))==3,aa));assert(numel(a)==1);bb=flipud(findall(a,'Type','bar'));bb(2).EdgeColor=K;bb(2).LineStyle='-';bb(2).LineWidth=W.region_border*sc;bb(3).EdgeColor=K;bb(3).LineStyle='--';bb(3).LineWidth=W.reference*sc;
  a=axcontains('YLabel','Wall time');T=readtable(fullfile(stage,'figures','F14_directional_partition','data','n4_conditions.csv'),'TextType','string');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==height(T));for j=1:height(T),co=hex(P.original);if T.Method(j)=="row partition",co=G;elseif T.Method(j)=="angle partition",co=B;end;ll(j).Color=co;ll(j).MarkerFaceColor=co;ll(j).MarkerEdgeColor=co;end
  for a=aa',for h=findall(a,'Type','patch')',h.LineWidth=W.region_border*sc;end,end
 case 'F15' 
  a=axcontains('XLabel','Material bending energy');bb=flipud(findall(a,'Type','bar'));assert(numel(bb)==2);bb(1).FaceColor=G;bb(2).FaceColor=V;
  a=axcontains('XLabel','Members ranked');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==6);ls={'-','--','-.'};
  for j=1:6,t=1+(j>3);col=B;mk='o';if t==2,col=O;mk='^';end;ll(j).Color=col;ll(j).LineStyle=ls{mod(j-1,3)+1};ll(j).Marker=mk;ll(j).MarkerFaceColor='w';ll(j).MarkerSize=M.dense_pt*sc;ll(j).MarkerIndices=[1 5 10 15 20 25];end

  for h=findall(can,'Type','line')'
   xx=h.XData;yy=h.YData;if isempty(xx)||isempty(yy),continue;end
   if abs(yy(1)-58)<1e-8,j=find(abs([18 46 69]-xx(1))<1e-8,1);if ~isempty(j),h.Color=K;h.LineStyle=ls{j};h.LineWidth=W.primary*sc;end
   elseif abs(yy(1)-53)<1e-8
    if abs(xx(1)-18)<1e-8,h.Color=B;h.Marker='o';else,h.Color=O;h.Marker='^';end;h.LineStyle='-';h.MarkerIndices=1;h.MarkerFaceColor='w';h.MarkerSize=M.dense_pt*sc;h.LineWidth=W.primary*sc;
   end
  end
  top=aa(~arrayfun(@(a)isequal(a,can),aa));top=top(arrayfun(@(a)a.Position(2)>.4,top));[~,ord]=sort(arrayfun(@(a)a.Position(1),top));top=top(ord);assert(numel(top)==3);ks=[0 2500 25000];cm=readmatrix(fullfile(here,'colormaps','batlow.txt'));lims=[-7 log10(.3)];
  for j=1:3
   a=top(j);p=a.Position;p(2)=(64-can.YLim(1))/diff(can.YLim);a.Position=p;d=fullfile(stage,'figures','F15_comparison_modes','data');n=sprintf('D01_N06_T1_k%d',ks(j));A=readtable(fullfile(d,[n '_mode_samples.csv']));E=readtable(fullfile(d,[n '_member_energy.csv']));[el,first]=unique(A.NumericalElement);mids=A.PhysicalMember(first);[found,ei]=ismember(mids,E.MemberID);assert(all(found));energies=E.BendingEnergyFraction(ei);ll=flipud(findall(a,'Type','line'));assert(numel(ll)==2*numel(el));
   for z=1:numel(el)
    energy=energies(z);v=max(0,min(1,(log10(max(energy,10^lims(1)))-lims(1))/diff(lims)));col=interp1(linspace(0,1,size(cm,1)),cm,v);
    h=ll(2*z-1);h.Color=S;h.LineWidth=W.undeformed_geometry*sc;h.Tag='UndeformedGeometry';
    h=ll(2*z);h.Color=col;h.LineWidth=(.55+.8*v)*sc;h.Tag='EnergyModeGeometry';
   end
  end
  drawbar('EnergyColourScale',[30 64.5 146 1.5],cm,lims,[-7 -5 -3 -1 log10(.3)],{'\leq10^{-7}','10^{-5}','10^{-3}','0.1','0.3'});
  t=text(can,3,65.25,'Energy fraction','FontName',cfg.font_at_target.family,'FontSize',cfg.font_at_target.annotation_pt*sc,'VerticalAlignment','middle','Tag','EnergyColourScale','Color',K);
 case 'F16'
  top=aa(arrayfun(@(a)~isempty(findall(a,'Type','surface')),aa));[~,o]=sort(arrayfun(@(a)a.Position(1),top));top=top(o);assert(numel(top)==2);
  for j=1:2,p=top(j).Position;p(2)=(98.34-can.YLim(1))/diff(can.YLim);top(j).Position=p;co=B;if j==2,co=O;end;h=findall(top(j),'Type','surface');h.FaceColor=.8+.2*co;h.EdgeColor=co;h.LineWidth=W.auxiliary*sc;h=findall(top(j),'Type','line');h.Color=co;h.MarkerEdgeColor=co;h.MarkerFaceColor=co;h.MarkerSize=M.dense_pt*sc;h.Marker='o';if j==2,h.Marker='^';end;end
  for t=findall(f,'Tag','PublicationPanelLabel')',if ismember(string(t.String),["(c)","(d)"]),p=t.Position;p(2)=80;t.Position=p;end,end
  heats=aa(arrayfun(@(a)numel(findall(a,'Type','patch'))==25,aa));[~,o]=sort(arrayfun(@(a)a.Position(1),heats));heats=heats(o);assert(numel(heats)==2);
  T=readtable(fullfile(stage,'figures','F16_biaxial_response','data','primary_states.csv'),'TextType','string');ks=[250 1000 2500 10000 100000];rat=cell(2,1);angles=[30 60];
  for d=1:2,Z=cell(2,1);for t=1:2,tp=[1 4];Z{t}=zeros(5);for i=1:5,for j=1:5,q=T(T.CaseID==sprintf('C005_T%d',tp(t))&T.AngleDeg==angles(d)&T.ForceField=="own"&T.K2_kNm==ks(j)&T.K3_kNm==ks(i),:);assert(height(q)==1);Z{t}(i,j)=q.ExactLowerFactor;end,end,end;rat{d}=Z{1}./Z{2};end
  span=max(abs([rat{1}(:);rat{2}(:)]-1));cm=readmatrix(fullfile(here,'colormaps','vik.txt'));
  for d=1:2
   a=heats(d);a.CLim=[1-span 1+span];colormap(a,cm);pp=flipud(findall(a,'Type','patch'));tx=findall(a,'Type','text');
   for i=1:5,for j=1:5,n=(i-1)*5+j;v=(rat{d}(i,j)-1+span)/(2*span);col=interp1(linspace(0,1,size(cm,1)),cm,v);pp(n).FaceColor=col;pp(n).LineWidth=W.region_border*sc;if rat{d}(i,j)>1,pp(n).EdgeColor=K;pp(n).LineWidth=W.reference*sc;else,pp(n).EdgeColor='none';end
    for t=tx',if max(abs(t.Position(1:2)-[j i]))<1e-8,linear=col/12.92;vhigh=col>.04045;linear(vhigh)=((col(vhigh)+.055)/1.055).^2.4;lum=sum(linear.*[.2126 .7152 .0722]);if 1.05/(lum+.05)>(lum+.05)/.05,t.Color=[1 1 1];else,t.Color=[0 0 0];end,end,end
   end,end
  end
  drawbar('RatioColourScale',[43 73.5 133 1.5],cm,[1-span 1+span],[.2 .6 1 1.4 1.8],{'0.2','0.6','1.0','1.4','1.8'});
  text(can,3,74.25,'Factor ratio','FontName',cfg.font_at_target.family,'FontSize',cfg.font_at_target.annotation_pt*sc,'VerticalAlignment','middle','Tag','RatioColourScale','Color',K);
 case 'F17'
  branch=aa(arrayfun(@(a)contains(string(a.YLabel.String),'Positive eigenvalue'),aa));assert(numel(branch)==4);cols=[B;O;G;V;C;R];modeStyles={'-','--','-.',':','-','--'};modeMarkers={'none','none','none','none','s','x'};
  for a=branch',ll=flipud(findall(a,'Type','line'));assert(numel(ll)==7);for j=1:6,ll(j).Color=cols(j,:);ll(j).LineWidth=W.primary*sc;ll(j).LineStyle=modeStyles{j};ll(j).Marker=modeMarkers{j};ll(j).MarkerIndices=[1 5 9 13];ll(j).MarkerSize=M.dense_pt*sc;ll(j).MarkerFaceColor='w';ll(j).Tag='DiscreteModeCorrespondence';end;ll(7).Color=K;ll(7).MarkerSize=M.dense_pt*sc;end
  keys=flipud(findall(can,'Type','line'));assert(numel(keys)==6);for j=1:6,keys(j).Color=cols(j,:);keys(j).LineWidth=W.primary*sc;keys(j).LineStyle=modeStyles{j};keys(j).Marker=modeMarkers{j};keys(j).MarkerIndices=1;keys(j).MarkerSize=M.dense_pt*sc;keys(j).MarkerFaceColor='w';end
  a=axcontains('YLabel','Matched');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==5);for j=1:4,topo(ll(j),1+mod(j-1,2));end;ll(5).Color=R;ll(5).LineWidth=W.reference*sc;
  a=axcontains('YLabel','Material M2 energy');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==4);for j=1:4,topo(ll(j),1+mod(j-1,2));ll(j).MarkerIndices=[1 4 7 10 13];ll(j).MarkerSize=M.dense_pt*sc;if j<=2,ll(j).MarkerFaceColor=ll(j).Color;else,ll(j).MarkerFaceColor='w';end;end
 case 'F18' 
  a=axcontains('XLabel','Selected local check');bb=flipud(findall(a,'Type','bar'));assert(numel(bb)==2);bb(1).FaceColor=G;bb(2).FaceColor=O;for h=findall(a,'Type','line')',h.Color=K;h.MarkerEdgeColor=K;h.MarkerSize=M.selected_pt*sc;end
  a=axcontains('XLabel','{\itk}_{3}');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==6);cols=[C;G;V];for j=1:6,ll(j).Color=cols(mod(j-1,3)+1,:);end

  delete(findall(can,'Tag','RestraintKey'));
  for t=findall(can,'Type','text')',z=string(t.String);if contains(z,'250 blue')||contains(z,'250 cyan')||startsWith(z,'D01: circles'),delete(t);end,end
  xx=[105 131 156];names={'250','2500','25000'};for j=1:3,line(can,[xx(j) xx(j)+6],[16 16],'Color',cols(j,:),'LineWidth',W.primary*sc,'Tag','RestraintKey');text(can,xx(j)+7,16,names{j},'FontName',cfg.font_at_target.family,'FontSize',cfg.font_at_target.annotation_pt*sc,'VerticalAlignment','middle','Tag','RestraintKey');end
  text(can,94,16,'{\itk}_{2}','FontName',cfg.font_at_target.family,'FontSize',cfg.font_at_target.annotation_pt*sc,'VerticalAlignment','middle','Tag','RestraintKey');
  xx=[105 143];names={'D01','D04'};styles={'-','--'};marks={'o','s'};for j=1:2,line(can,[xx(j) xx(j)+7],[10 10],'Color',K,'LineStyle',styles{j},'Marker',marks{j},'MarkerFaceColor','w','MarkerIndices',1,'MarkerSize',M.dense_pt*sc,'LineWidth',W.primary*sc,'Tag','RestraintKey');text(can,xx(j)+8,10,names{j},'FontName',cfg.font_at_target.family,'FontSize',cfg.font_at_target.annotation_pt*sc,'VerticalAlignment','middle','Tag','RestraintKey');end
 case 'F19'
  a=axcontains('YLabel','Elapsed time');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==8);
  for j=1:2,for k=1:4,h=ll((j-1)*4+k);topo(h,j);if k==4,h.Marker='_';h.MarkerSize=10*sc;h.LineWidth=W.summary*sc;h.Tag='SummaryMarker';else,h.LineWidth=W.auxiliary*sc;h.MarkerSize=M.dense_pt*sc;end,end,end
  for h=findall(can,'Type','line')',h.Color=hex(P.structure);h.LineWidth=W.table_rule*sc;end
 case 'F20'
  a=axcontains('XLabel','Station fraction');hh=flipud(findall(a,'Type','scatter'));assert(numel(hh)==2);hh(1).CData=G;hh(1).SizeData=(.55*M.dense_pt*sc)^2;hh(1).LineWidth=M.edge_pt*sc;hh(2).CData=R;hh(2).SizeData=(M.dense_pt*sc)^2;hh(2).LineWidth=M.edge_pt*sc;
  a=axcontains('XLabel','Scenario record');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==3);cols=[hex(P.original);G;V];for j=1:3,ll(j).Color=cols(j,:);ll(j).MarkerSize=M.dense_pt*sc;end
  a=axcontains('XLabel','Member index');ll=flipud(findall(a,'Type','line'));assert(numel(ll)==4);for j=1:4,h=ll(j);h.Color=B;if j>2,h.Color=O;end;h.MarkerEdgeColor=h.Color;h.Marker='o';if j>2,h.Marker='^';end;if mod(j,2),h.MarkerFaceColor='w';else,h.MarkerFaceColor=h.Color;end;h.MarkerSize=M.dense_pt*sc;end
  keys=flipud(findall(can,'Type','line'));for j=1:3,keys(j).Color=cols(j,:);keys(j).MarkerSize=M.dense_pt*sc;keys(j).LineWidth=M.edge_pt*sc;end
end
for a=aa'
 if isequal(a,can),continue;end
 for h=findall(a,'Type','line')'
  if strcmp(h.LineStyle,'none')&&~strcmp(h.Marker,'none')&&~strcmp(h.Tag,'SummaryMarker'),h.LineWidth=M.edge_pt*sc;end
 end
end
drawnow;
 function yes=hasnamedline(a,s)
  hh=findall(a,'Type','line');yes=false;for h=hh',if contains(h.DisplayName,s),yes=true;break;end,end
 end
 function topo(h,t)
  co=B;mk='o';if t==2,co=O;mk='^';end;h.Color=co;h.MarkerEdgeColor=co;h.Marker=mk;
  if isnumeric(h.MarkerFaceColor)&&max(abs(h.MarkerFaceColor-[1 1 1]))>1e-8,h.MarkerFaceColor=co;end
  h.Tag='TopologySeries';
 end
 function topology_display(a)
  for h=findall(a,'Type','line')',if contains(h.DisplayName,'X3'),topo(h,1);elseif contains(h.DisplayName,'\Lambda'),topo(h,2);end,end
 end
 function a=axcontains(prop,txt)
  test=arrayfun(@(a)contains(string(join(string(a.(prop).String),' ')),txt),aa);a=aa(test);assert(numel(a)==1,['Ambiguous scientific axis ' id ' ' txt]);
 end
 function drawbar(tag,pos,cm,lims,ticks,labs)
  delete(findall(can,'Tag',tag));n=size(cm,1);x=pos(1);y=pos(2);w=pos(3);h=pos(4);
  for q=1:n,patch(can,x+w*[q-1 q q q-1]/n,y+[0 0 h h],cm(q,:),'EdgeColor','none','Tag',tag);end
  for q=1:numel(ticks),xx=x+w*(ticks(q)-lims(1))/diff(lims);line(can,[xx xx],[y y-.5],'Color',K,'LineWidth',W.table_rule*sc,'Tag',tag);al='center';if q==1,al='left';elseif q==numel(ticks),al='right';end;text(can,xx,y-2.1,labs{q},'FontName',cfg.font_at_target.family,'FontSize',cfg.font_at_target.annotation_pt*sc,'HorizontalAlignment',al,'VerticalAlignment','middle','Color',K,'Tag',tag);end
 end
end
function c=hex(s),c=sscanf(s(2:end),'%2x%2x%2x').'/255;end
