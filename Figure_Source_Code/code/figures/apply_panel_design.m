function apply_panel_design(f,id,stage)
if isappdata(f,'PanelDesignComplete'),return;end
id=char(id);
map=jsondecode(fileread(fullfile(stage,'code','figures','unified_visual_style.json')));
B=hex(map.palette.X3); O=hex(map.palette.Lambda); G=hex(map.palette.teal);
P=hex(map.palette.purple); S=hex(map.palette.sky); I=hex(map.palette.ink);
R=hex(map.palette.reference); U=hex(map.palette.original); T=hex(map.palette.structure);
W=[1 1 1];light=[.925 .95 .963]; pale=[.945 .965 .975]; grey=[.95 .96 .965];
family='Times New Roman';
A=findall(f,'Type','axes');A=A(:);position=vertcat(A.Position);
can=A(all(abs(position-[0 0 1 1])<1e-4,2));assert(isscalar(can),'Missing layout axes.');
A=A(A~=can);orig=vertcat(A.Position);H=can.YLim(2);assert(can.XLim(2)==180);
lg=findall(f,'Type','legend');
for ll=lg'
    set(ll,'AutoUpdate','off','Box','off','Color','none','TextColor',I,'FontName',family,'FontSize',9.5);
    ll.ItemTokenSize=[23 11];
end
for ax=A'
    set(ax,'FontName',family,'XColor',I,'YColor',I,'ZColor',I,'GridColor',T,'GridAlpha',.6);
    if ax.View(2)==90
        ax.XGrid='off';ax.YGrid='off';ax.MinorGridLineStyle='none';
    end
end
for t=findall(f,'Type','text')'
    t.FontName=family;
    if isequal(t.Color,[0 0 0]),t.Color=I;end
end
switch id
 case 'F02'
    dropkey(53,56);
    a=at(.51,.1169);
    place(a,92,14.2,82.6,38.6);
    a.YLim=[0 8.95];a.YTick=0:2:8;
    for t=findobj(a,'Type','text')'
        if contains(join(string(t.String)),'count') && numel(string(t.String))==2
            n=regexp(char(join(string(t.String))),'(\d+)$','tokens','once');
            t.String=[n{1} ' pairs'];if strcmp(n{1},'1'),t.String='1 pair';end;t.Position(2)=8.58;t.VerticalAlignment='middle';t.FontSize=9.0;t.Color=I;
        elseif strcmp(string(t.String),'0 / 0')
            t.Position(2)=.56;t.Color=R;
        end
    end
    a.YLabel.String='Certificates at 1 % (count)';
    c=at(.51,.5454);place(c,92,74.2,82.6,49.5);
    c.YLabel.String='Projected brace angle (°)';
    letter('c',89,58.7);
    tile(101,58.7,G,'{\itu}_{g} = 0.8');tile(137,58.7,[.5 .55 .58],'{\itu}_{g} = 1.0');
    for n=1:2
        a=at(.025+.205*(n-1),.2057);
        place(a,4+37*(n-1),29,36.4,86.5);
    end
    t=bypos(3,122);t.Position(2)=122.3;
    for xy=[13 19 25],t=bypos(6,xy);t.Position(2)=xy-3.4;t.Position(1)=8;end
 case 'F03'
    a=at(.09,.6168);place(a,16,84.5,157,43.0);a.YLim=[-107 174];
    a.XLabel.String='Family rank at {\itu}_{g} = 0.8';
    for t=findobj(a,'Type','text')'
        if isequal(t.String,'C002')
            t.Position=[14 87 0];t.HorizontalAlignment='center';t.Color=I;t.FontWeight='bold';
            line(a,[14 14],[45 69],'LineWidth',.78,'Color',O,'Tag','PanelKey');
        elseif contains(string(t.String),'certified')
            t.String='1 % advantage region';t.Position=[29 -70 0];t.Color=G;
        end
    end
    emphasize(a);
    b=at(.09,.1241);place(b,16,15.8,73,44);
    for ll=lg'
        if contains(join(string(ll.String)),'Archived')
            ll.String={'{\itL}_{\Lambda}','{\itU}_{X3}'};ll.Location='northeast';
        else
            ll.Location='northwest';
        end
    end
    for t=findobj(b,'Type','text')'
        if contains(string(t.String),'approx'),t.Position(2)=417;t.Position(1)=.80515;end
    end
    for y0=[29,36,42],tt=bypos(100,y0);delete(tt);end
    for y0=[51,56],tt=bypos(103,y0);delete(tt);end
    delete(findobj(can,'Type','patch'));
    path=fullfile(stage,'figures','F03_mass_certificates','data');
    event=readtable(fullfile(path,'C002_first_loss.csv'),'TextType','string');
    event=event(event.Criterion=="one_percent",:);
    gp=readtable(fullfile(path,'C002_first_loss_groups.csv'),'TextType','string');
    assert(height(event)==1 && height(gp)==1 && event.EventID==gp.EventID);
    assert(event.BeforeContrastUpper_percent<0 && event.AfterContrastUpper_percent>0);
    D=[gp.OldD_mm gp.NewD_mm];t=[gp.OldT_mm gp.NewT_mm];x=[118,158];th=linspace(0,2*pi,257);
    for j=1:2
        rad=7.55*D(j)/max(D);r0=rad*(1-2*t(j)/D(j));
        patch(can,x(j)+rad*cos(th),53+rad*sin(th),O,'EdgeColor','none','Tag','PanelKey');
        patch(can,x(j)+r0*cos(th),53+r0*sin(th),W,'EdgeColor','none','Tag','PanelKey');
        if j==1,lab0='Before';else,lab0='After';end
        mid(x(j),53,lab0,'FontSize',8.7,'Color',I);
        mid(x(j),41.3,sprintf('{\\itD} = %d mm',D(j)));
        mid(x(j),35.8,sprintf('{\\itt} = %d mm',t(j)));
    end
    seg(128.5,53,147,53,I,'-',1.1);mark(147,53,I,'>',I,4);
    assert(gp.GroupMassChange_kg<0);
    mid(138,28.5,['\Delta{\itL}_{\Lambda} = {−}' sprintf('%.4f t',abs(gp.GroupMassChange_kg)/1000)],'Color',O,'FontSize',10.1);
    seg(101,24.5,175,24.5,T,'-',.65);mid(138,20,'Upper contrast (%)','Color',R);
    mid(118,12.8,['{−}' sprintf('%.4f',abs(event.BeforeContrastUpper_percent))],'FontWeight','bold','FontSize',10.5,'Color',G);
    mid(158,12.8,sprintf('%+.4f',event.AfterContrastUpper_percent),'FontWeight','bold','FontSize',10.5);
    seg(130,12.8,146,12.8,R,'-',.9);mark(146,12.8,R,'>',R,4);
 case 'F04'
    dropkey(145,147);
    sample(18,152.7,0,G,'none','s',G,'Development');
    sample(52,152.7,0,P,'none','o',W,'Evaluation');
    a=at(.09,.6804);place(a,16,108,67,38.8);
    a=at(.59,.6804);place(a,106,108,67,38.8);
    a.YLabel.String='Projected brace angle (°)';
    bb=A(orig(:,2)<.5);smallmultiples(bb);
    for z=bb'
        z.YLim=[26 223];z.YTick=40:40:200;
        if z.Position(2)<.24,place(z,z.Position(1)*180,14,32.3,32);else,place(z,z.Position(1)*180,55,32.3,31.8);end
    end
    letter('c',3,92);
    sample(17,92,10,B,'--','o',W,'X3');sample(40,92,10,O,'--','^',W,'\Lambda');
    sample(63,92,0,I,'none','d',W,'Minimum lower bound');
    tile(113,152.7,[.89 .96 .93],'40° to 50° reference band');
 case 'F05'
    a=at(.09,.6219);place(a,15.5,91,79.8,44.7);
    a.YLim=[3 8.3];a.YTick=3:8;a.XLim=[200 132000];a.XTick=[250 1000 2500 10000 100000];a.XTickLabel={'250','1000','2500','10 000','100 000'};
    a.XLabel.String='{\itk}_{2} (kN m/rad),  {\itk}_{3} = \infty';a.YLabel.String='Minimum stability factor';
    delete(lg);
    dropkey(62,70);
    b=at(.09,.1276);place(b,15.5,14.5,75,46);b.XLim=[-8 338];b.YLim=[4.45 8];
    c=at(.635,.1276);place(c,113.4,14.5,60.3,46);
    k=[250 1000 2500 10000 100000];r=zeros(2,5);
    for t=1:2
        m='o';if t==2,m='^';end
        u=findobj(a,'Type','line','Marker',m,'LineStyle','-');
        v=findobj(a,'Type','line','Marker',m,'LineStyle','--');
        assert(isscalar(u)&&isscalar(v)&&isequal(u.XData,v.XData,k));
        r(t,:)=u.YData-v.YData;u.MarkerSize=6.4;u.MarkerFaceColor=W;v.MarkerSize=3.2;v.MarkerFaceColor=v.Color;v.LineWidth=1.05;
    end
    d=axes('Parent',f,'Tag','PairedMinimaDifference','Units','normalized','Position',[.655 91/H .308 44.7/H],'FontName',family,'FontSize',9.5,'TickDir','out','Box','off','XScale','log','XLim',[200 132000],'YLim',[-.016 .026],'LineWidth',.69,'XColor',I,'YColor',I);
    hold(d,'on');d.XTick=[250 2500 100000];d.XTickLabel={'250','2500','100 000'};d.YTick=[-.01 0 .01 .02];d.XMinorTick='off';
    yline(d,0,':','LineWidth',.82,'Color',R,'Tag','PanelKey');
    line(d,k,r(1,:),'Color',B,'Marker','o','MarkerFaceColor',W,'MarkerSize',4.8,'LineWidth',1.32,'Tag','PairedDifference');
    line(d,k,r(2,:),'Color',O,'Marker','^','MarkerFaceColor',W,'MarkerSize',4.8,'LineWidth',1.32,'Tag','PairedDifference');
    xlabel(d,'{\itk}_{2} (kN m/rad)','FontSize',10.1);ylabel(d,'Own minus frozen minimum','FontSize',10.1);
    drawnow;d.YLabel.Units='normalized';d.YLabel.Position=[-.197 .5 0];
    sample(15,142,7.6,B,'-','o',W,'X3 own');sample(40,142,7.6,B,'--','o',B,'X3 frozen');
    sample(68,142,7.6,O,'-','^',W,'\Lambda own');sample(92,142,7.6,O,'--','^',O,'\Lambda frozen');
    sample(129,142,7,B,'-','o',W,'X3');sample(152,142,7,O,'-','^',W,'\Lambda');
    letter('b',3,73);letter('c',97,73);
    sample(15.5,72,8,B,'-','o',W,'X3, 2500');sample(15.5,66.3,8,B,'--','o',W,'X3, 10 000');
    sample(55,72,8,O,'-','^',W,'\Lambda, 2500');sample(55,66.3,8,O,'--','^',W,'\Lambda, 10 000');
    sample(111,70,0,R,'none','o',W,'12 directions');sample(143,70,0,B,'none','d',B,'');sample(146,70,0,O,'none','d',O,'16 directions');
 case 'F06'
    a=at(.09,.1605);place(a,16,19,68,50);
    a.YLabel.String='Stability factor ratio, X3 / \Lambda';a.XLabel.String='Normalized restraint, {\it\kappa}';
    lg.String={'0°','30°','Ratio of minima'};lg.Location='southeast';
    tile(52,123.1,[.93 .95 .96],'Equilibrium field for the stated restraint');
    target(22,75.4,'Equal factors');
    b=at(.625,.1605);place(b,110,19,29,50);b.XLim=[0 260];
    c=at(.835,.1605);place(c,144.5,19,30.3,50);c.XLim=[-3.2 3.2];c.XTick=[-3 0 3];c.XTickLabel={'−3','0','3'};
    for t=findobj(c,'Type','text')'
        if ~isscalar(string(t.String)),continue;end
        if startsWith(string(t.String),'+')
            t.Position(1)=-.23;t.HorizontalAlignment='right';t.Color=I;
        elseif contains(string(t.String),'−')||startsWith(string(t.String),'-')
            t.Position(1)=.23;t.HorizontalAlignment='left';t.Color=I;t.Interpreter='tex';t.String=['{−}' strtrim(extractAfter(t.String,1))];
        end
    end
    tile(109,75.4,G,'Restraint');tile(143,75.4,O,'Axial field');
    b.XLabel.String={'Fixed {\bf\itP}_{0}','Change (%)'};c.XLabel.String={'Fixed {\bf\itK}_{0}','Change (%)'};
    b.YAxis.TickLength=[.008 .008];c.YTick=[];
    for tt=findobj(can,'Type','text')'
        if tt.Position(2)==116,tt.Color=I;end
    end
    for k=1:4
        xx=32+k*32;
        if k<3,mark(xx-9.8,116,B,'o',B);else,mark(xx-9.8,116,O,'^',O);end
    end
 case 'F07'
    a=at(.09,.576);place(a,16,88,67.2,53.5);
    a.XLabel.String='{\itk}_{3} (kN m/rad)';
    b=at(.59,.576);place(b,106.2,88,67,53.5);
    for tt=findobj(can,'Type','text')'
        px=tt.Position(1);py=tt.Position(2);
        if py<56 && px>45
            if py==54,px=px-.5;end
            tt.Position(1)=31+(px-53)*1.208;
        end
        if py==60.5 && px>90,delete(tt);continue;end
        if py==74,tt.Position(1)=119;tt.String='{\itk}_{3} (kN m/rad),  {\itk}_{2} = \infty';end
    end
    for pc=findobj(can,'Type','patch')'
        if max(pc.YData)<54,pc.XData=31+(pc.XData-53)*1.208;
        elseif min(pc.YData)>57,delete(pc);end
    end
    letter('c',3,63.6);
    lab(15,63.6,'{\itk}_{2} (kN m/rad)');
    lab(7,54,'Case','FontWeight','bold');
    for y=[148 63.6]
        cs=[R;G;P];if y<100,cs=(cs*.18+.82);end
        tile(105,y,cs(1,:),'Leg');tile(124.5,y,cs(2,:),'Brace');tile(148.5,y,cs(3,:),'Crossbar');
    end
    target(24,148,'Equal minima');
    seg(5,57.3,176,57.3,T,'-',.62);seg(5,4.6,176,4.6,T,'-',.62);
 case 'F08'
    a=at(.10,.6051);b=at(.60,.6051);c=at(.825,.6051);d=at(.10,.1947);
    place(a,16.6,92.2,67.6,48.2);
    place(b,107.8,92.2,26.8,48.2);place(c,151.3,92.2,24,48.2);
    place(d,16.6,20.0,67.6,46.5);
    b.YLabel.String='Relative factor error';c.YLabel.Interpreter='tex';c.YLabel.String='Translation MAC deficit';
    c.YTick=[1e-8 1e-6 1e-4 1e-3];
    for e=[b c],e.XTickLabelRotation=35;end
    target(113.5,147.5,'Acceptance limit 10^{−3}');
    for ax=[a d]
        for hline=findall(ax,'Type','constantline')',hline.Label='';end
    end
    target(25,147.5,'Acceptance limit 10^{−5}');target(25,75.5,'Acceptance limit 10^{−10}');
    for t=findobj(can,'Type','text')'
        if t.Position(1)==97,t.Color=I;end
    end
    t=bypos(97,61);t.String='Geometry and mass bounds';
    t=bypos(100,55);t.String='48 designs, 8 blocks, 60 324 checks';
    t=bypos(97,48);t.String='Sector bounds and recursion';
    t=bypos(100,42);t.String='Maximum scaled error 3.7650 \times 10^{−13}';
    t=bypos(97,35);t.String='Six input checks';
    t=bypos(100,29);t.String='Changed identifiers and a factor below one';
    t=bypos(97,22);t.String='Witnesses and mass decisions';
    t=bypos(100,16);t.String='2352 checks, 64 contrasts, 32 choices';
    for yy=[61 48 35 22],seg(95.6,yy+1.6,95.6,yy-1.6,G,'-',1.3);end
 case 'F09'
    a=at(.09,.5778);b=at(.5706,.5778);c=at(.09,.1111);d=at(.5706,.1111);
    place(a,15.5,76,70,49);place(b,105,76,69.8,49);
    place(c,15.5,14,70,41.5);place(d,105,14,69.8,41.5);
    letter('c',3,61.5);letter('d',91,61.5);letter('b',91,131);
    c.YLabel.String='Lower stability bound';c.YLim=[1.8 4];c.YTick=[2 2.5 3 3.5 4];
    d.YLim=[-3 75];d.YTick=[0 20 40 60];
    a.XLim=[-6 366];a.XTick=0:90:360;
    endpoints=readtable(fullfile(stage,'figures','F09_continuous_direction','data','force_envelopes.csv'));
    delta=(endpoints.EndI_N-endpoints.EndJ_N)/1e3;
    assert(numel(delta)==1441 && max(delta)-min(delta)<1e-7);
    text(a,180,5.0,['{\itP}_{I} {−} {\itP}_{J} = ' sprintf('%.4f',mean(delta)) ' kN'],'Interpreter','tex','HorizontalAlignment','center','FontName',family,'FontSize',9.25,'Color',I,'Tag','PanelKey');
    for ll=lg'
        if contains(join(string(ll.String)),'End I')
            ll.Position(1:2)=[.202 .808];ll.String={'End I','End J','Direct recovery'};
        elseif contains(join(string(ll.String)),'Actual')
            ll.String={'Sampled maximum','10° sector bound','Full circle bound'};
            ll.Position(1:2)=[.646 .72];ll.ItemTokenSize=[21 11];
        elseif ll.Position(1)<.5
            ll.ItemTokenSize=[33 11];ll.Position(1:2)=[.315 .226];
        else
            ll.Location='northwest';
        end
    end
 case 'F10'
    dropkey(155,162);
    a=at(.125,.0814);b=at(.635,.0814);
    place(a,22,14.5,74.5,143.4);place(b,112.8,14.5,61,143.4);
    a.XLabel.String='Mass (t)';b.XLim=[-166 166];b.XTick=[-150 -100 -50 0 50 100 150];
    for ln=findobj(b,'Type','line')'
        if strcmp(ln.Marker,'|'),ln.Color=R;end
    end
    emphasize(b);
    lab(4,161.4,'Block / {\itN}','FontSize',9);
    for n=1:2
        col=B;mk='o';if n==2,col=O;mk='^';end
        x=22+21*(n-1);
        seg(x,165,x+9,165,col,'-');mark(x,165,col,mk,W);mark(x+9,165,col,mk,col);
        if n==1,lab(x+11.2,165,'X3');else,lab(x+11.2,165,'\Lambda');end
    end
    mark(62,165,I,'o',W);lab(64.6,165,'Lower {\itL}');
    mark(82,165,I,'o',I);lab(84.6,165,'Upper {\itU}');
    seg(116,165,125,165,R,'-');mark(116,165,R,'|',R,6);mark(125,165,R,'|',R,6);lab(127.4,165,'Interval');
    target(142,165,'{−}1 % threshold');
 case 'F11'
    dropkey(156,158);letter('b',3,55.2);
    bb=A(orig(:,2)>.3);smallmultiples(bb);
    for ax=bb'
        if ax.Position(2)>.63,place(ax,ax.Position(1)*180,116,32.4,38.2);
        else,place(ax,ax.Position(1)*180,71.5,32.4,38.2);end
        ax.YTick=[0 100 200 300 400 500];
        z=findobj(ax,'Type','line','Marker','diamond');assert(numel(z)==2);
        adjacent=(z(1).XData==z(2).XData && abs(z(1).YData-z(2).YData)<30);
        for vv=z'
            vv.MarkerSize=6.4;
            if adjacent,if vv.Color(3)>vv.Color(1),vv.MarkerSize=8;else,vv.MarkerSize=4.1;end,end
            for ln=findobj(ax,'Type','line','LineStyle','-')'
                if isequal(ln.Color,vv.Color)
                    ln.MarkerIndices=find(ln.XData~=vv.XData);
                end
            end
        end
    end
    sample(15,163,9,B,'-','o',B,'X3');
    sample(38,163,9,O,'-','^',O,'\Lambda');
    sample(59,163,10,I,'--','o',W,'Lower bound {\itL}');
    sample(100,163,10,I,'-','o',I,'Upper bound {\itU}');
    sample(143,163,0,I,'none','d',I,'Minimum {\itU}');
    a=at(.105,.0622);place(a,18,10.2,155,38.5);emphasize(a);
    blocks(35,54.4);target(118,54.4,'{−}1 % threshold');
 case 'F12'
    dropkey(142,145);
    a=at(.1,.5389);b=at(.615,.5389);c=at(.10,.0917);
    place(a,16,85.5,68.4,59.6);place(b,110.5,85.5,63,59.6);
    place(c,16,14.4,68.4,49.6);
    a.XLabel.String='Mass from small start (t)';a.YLabel.String='Mass from medium start (t)';
    for y=[151.6 71.7]
        topkeys(16,y);
        mark(40,y,I,'o',I);lab(43,y,'Development');
        mark(68.5,y,I,'o',W);lab(71.3,y,'Evaluation');
    end
    text(a,436,388,'Equal masses','Rotation',41,'Color',R,'FontName',family,'FontSize',9.3,'Tag','PanelKey');
    target(116,151.5,'Acceptance limit 1.000001');
    b.YLim=[.985 1.005];b.YTick=[.985 .99 .995 1 1.005];
    for tt=findobj(b,'Type','text')'
        if startsWith(string(tt.String),'1.0001'),tt.Position=[1.02 1.0034 0];tt.String='1.0001';tt.HorizontalAlignment='center';
        elseif contains(string(tt.String),'352.2270'),tt.Position=[1.47 1.0014 0];end
    end
    dropkey(17.5,63.3);
    lab(98,64.5,'Operation','FontWeight','bold');lab(175,64.5,'Count or time','HorizontalAlignment','right','FontWeight','bold');
    seg(97,68.2,176,68.2,I,'-',.72);seg(97,61.3,176,61.3,R,'-',.55);seg(97,8,176,8,I,'-',.72);
    col1={'Search calls','Accepted at 1°','Repaired starts','Qualified at 0.5°','Further repairs','Continuous box trials','Fine grid envelopes','Wall time, 4 workers'};
    col2={'96 \times 32 = 3072','95 / 96','1 / 96','48 / 48','0 / 48','432','385','1887.9335 s'};
    for j=1:8
        y=63.8-6.44*j;lab(98,y,col1{j});lab(175,y,col2{j},'HorizontalAlignment','right');
    end
 case 'F13'
    a=at(.1,.2937);b=at(.64,.2937);place(a,16,35,72.3,67.3);place(b,113,35,61.1,67.3);
    for t=findobj(b,'Type','text')'
        if ~contains(string(t.String),'%')||t==b.XLabel,continue;end
        t.Position(1)=t.Position(1)-3.5;t.HorizontalAlignment='right';t.Color=W;t.BackgroundColor='none';t.EdgeColor='none';t.FontWeight='bold';
    end
    b.XLabel.String='Required X3 mass reduction (%)';b.XLim=[0 100];
    blocks(113,109);
    sample(18,109,8,G,'-',[],W,'{\ity} = {\itqx}');target(55,109,'{\ity} = {\itq}');
    lg.Location='northeast';
    t=bypos(5,14);t.Position=[19 12 0];t.FontSize=10.5;t.Color=B;
    t=bypos(98,14);t.Position=[59 12 0];t.FontSize=10.5;t.Color=G;
    t=bypos(98,7);delete(t);
    letter('c',3,19);
    lab(19,19,'Reduce X3 mass','FontSize',9.3);
    lab(59,19,'Raise the \Lambda bound','FontSize',9.3);
    T0=readtable(fullfile(stage,'figures','F13_mass_decision_geometry','data','decision_geometry.csv'),'TextType','string');
    tags=string(T0.Level);compatible=T0.UpperX3OverUpperLambda<=1.99/2.01;
    assert(isequal(compatible,strcmpi(string(T0.LowerOnlyClosureCompatible),"true")));
    lab(103,19,'Compatible with the current \Lambda witness','FontSize',9.3);
    for j=1:2
        y=19.2-6.4*j;w=43;ix=tags==("A"+j);n=sum(ix);m=sum(compatible(ix));
        lab(103,y,sprintf('A%d',j));rect(113,y-1.5,w,3,light);rect(113,y-1.5,w*m/n,3,G);
        lab(159,y,sprintf('%d / %d',m,n));
    end
    seg(92,3,92,21.6,T,'-',.64);
 case 'F14'
    a=at(.16,.5636);b=at(.68,.5636);c=at(.16,.1046);d=at(.68,.1046);
    delete(lg);dropkey(68,70);
    place(a,26.6,82.7,64.7,48.6);place(b,121,82.7,52.5,48.6);
    a.XLabel.String='Test factor / full circle bound';
    tile(12,138,G,'R  Row');tile(33,138,B,'A  Sector');tile(56,138,U,'U  Unresolved');
    for t=findobj(a,'Type','text')'
        if ~isscalar(string(t.String)),continue;end
        if ~isempty(regexp(char(string(t.String)),'^[ARU] \d+','once')),t.FontSize=9.3;end
    end
    tile(116,138,G,'Full circle');tile(144,138,B,'90° sectors');
    tile(21,67.8,[.933 .949 .96],'Untested');lab(47,67.8,'Numbers denote trial counts','Color',R);
    letter('c',3,58);letter('d',101,58);
    place(c,26.6,14,64.7,37.5);place(d,121,14,52.5,37.5);
    for obj=findobj(c,'Type','bar')'
        obj.EdgeColor='none';
        if strcmp(obj.DisplayName,'Global'),obj.FaceColor=I;end
    end
    tile(15,58,I,'Global');tile(36,58,G,'Load row');tile(62,58,B,'Sector');
    mark(114,58,I,'o',I);lab(116.5,58,'X3');mark(126.5,58,I,'^',I);lab(129,58,'\Lambda');
    tile(139,58,G,'R');tile(151,58,B,'A');tile(163,58,U,'U');
    for p=findobj(d,'Type','line')',p.MarkerSize=4.6;p.MarkerEdgeColor=I;p.LineWidth=.45;end
    bc=findobj(c,'Type','bar');vals=vertcat(bc.YData);tot=sum(vals,1);
    for idx=1:6
        label=sprintf('1 + 16 + %d',round(tot(idx)-17));
        if tot(idx)>160,tx=tot(idx)-6;ha='right';cc=W;else,tx=tot(idx)+6;ha='left';cc=I;end
        text(c,tx,idx,label,'FontName',family,'FontSize',9,'HorizontalAlignment',ha,'VerticalAlignment','middle','Color',cc,'Tag','PanelKey');
    end
    lab(121,67.8,'16 rows, 14 load vectors','Color',R);
    d.XLim=[0 255];d.YLim=[0 15];d.YTick=0:5:15;
 case 'F15'
    delete(lg);dropkey(46,54);
    a=at(.1,.105);b=at(.65,.105);
    seg(13,127,21,127,T,'-',.72);lab(23,127,'Undeformed');
    pal=findobj(can,'Type','patch');xp=arrayfun(@(q)mean(q.XData),pal);[~,ixp]=sort(xp);
    for j=1:5,seg(68+2*j,127,70+2*j,127,pal(ixp(round(numel(ixp)*j/5))).FaceColor,'-',1.60);end
    lab(82,127,'Deformed');
    lab(121,127,'Stiffness (kN m/rad)','Color',R);
    for ii=1:3
        px=[46.8 105.3 163.8];ls0={'-','--','-.'};s0={'Original','2500','25 000'};
        sample(px(ii)-1.6,76.5,8,I,ls0{ii},[],W,'');mid(px(ii)+2.4,71.3,s0{ii},'FontSize',9.2);
    end
    letter('b',3,49.3);letter('c',99,49.3);
    place(a,16.7,14.3,70,28.3);a.XLim=[.3 25.5];a.YLim=[-3 107];a.YTick=[0 50 100];a.XTick=[1 5 10 15 20 25];
    a.XLabel.String='Member rank by bending energy';
    place(b,117,14.3,56.3,28.3);
    sample(15,51.6,8,I,'-',[],W,'Original');sample(42,51.6,8,I,'--',[],W,'2500');sample(65,51.6,8,I,'-.',[],W,'25 000');
    topkeys(17,46.3);target(46,46.3,'Rank 5');
    tile(126,49,G,'M2');tile(150,49,P,'M3');
 case 'F16'
    sample(17,155,6.5,B,'-','o',B,'X3, 30°');sample(106,155,6.5,O,'-','^',O,'\Lambda, 30°');
    for x=[3 92]
        ang='30°';if x>50,ang='60°';end
        lab(x+10,76,['X3 / \Lambda,  ' ang]);rect(x+43,74.4,4.4,3.2,W,'EdgeColor',I,'LineWidth',.76);
        lab(x+49,76,'Ratio > 1');
    end
    for a=A(orig(:,2)>.5)'
        a.XGrid='on';a.YGrid='on';a.ZGrid='on';a.GridColor=T;a.GridAlpha=.67;
    end
 case 'F17'
    dropkey(159,161);
    col=[B;O;G;P;S;R];style={'-','--','-.',':','-','--'};markers={'','','','','s','x'};
    lab(13,160.7,'Mode');
    for ii=1:6,sample(31+(ii-1)*25,160.7,9,col(ii,:),style{ii},markers{ii},W,num2str(ii));end

    for j=1:4
        r=ceil(j/2);k=mod(j-1,2);
        x0=3+89*k;xx=18.5+k*88.5;
        y0=[169 107.9];y1=[123.2 64.9];height0=[31.8 36.2];
        yref=[.6943 .3782];c=at(.11+.49*k,yref(r));
        place(c,xx,y1(r),65.5,height0(r));
        c.XLim=[210 125000];c.XMinorTick='off';c.XTick=[250 2500 100000];c.XTickLabel={'250','2500','10^{5}'};
        c.YLabel.String='Ritz factor, {\it\lambda}';
        c.XLabel.String='{\itk}_{3} (kN m/rad)';c.XLabel.FontSize=9.6;
        if k==0,c.YLim=[0 8.3];c.YTick=[0 2 4 6 8];sample(x0+13,y0(r),0,I,'none','o',W,['Lowest, X3 at ' num2str(r*30) '°']);
        else,c.YLim=[4 9];c.YTick=4:9;sample(x0+13,y0(r),0,I,'none','o',W,['Lowest, \Lambda at ' num2str(r*30) '°']);end
        letter(char(96+j),x0,y0(r));
        if r==1
            for ln=findobj(c,'Type','line')'
                if strcmp(ln.Marker,'none') && ismember(ln.LineStyle,{'--','-'}),ln.LineWidth=1.32;end
            end
        end
    end
    e=at(.11,.0856);f0=at(.60,.0856);
    place(e,18.5,14.5,65.5,28.2);place(f0,107,14.5,65.5,28.2);
    e.XLim=[-.035 1.035];e.YLim=[.92 1.007];e.YTick=[.92 .94 .96 .98 1];
    f0.XLim=[210 125000];f0.YLim=[-6 106];f0.YTick=[0 50 100];f0.XMinorTick='off';
    e.XLabel.String='Adjacent first mode {\itL}^{2} MAC';e.YLabel.String='Matched {\itL}^{2} MAC';
    f0.YLabel.String='M2 bending share (%)';
    for ln=findobj(f0,'Type','line')'
        isx=strcmp(ln.Marker,'o');isown=strcmp(ln.LineStyle,'-');
        ln.MarkerIndices=(1+double(~isown)+2*double(~isx)):4:numel(ln.XData);
        if isown,ln.MarkerFaceColor=ln.Color;else,ln.MarkerFaceColor=W;end
    end
    letter('e',3,47.8);letter('f',92,47.8);
    topkeys(14,47.8);sample(38,47.8,0,I,'none','o',I,'30°');sample(50,47.8,0,I,'none','o',W,'60°');target(62,47.8,'Equal');
    topkeys(104,47.8);sample(130,47.8,9,I,'-','o',I,'30°');sample(153,47.8,9,I,'--','o',W,'60°');
 case 'F18'
    a=at(.11,.5712);b=at(.62,.5712);c=at(.11,.166);d=at(.62,.166);
    place(a,18.5,87,65.5,55);place(b,111,87,62,55);
    place(c,18.5,16.9,65.5,43);place(d,111,16.9,62,43);
    a.XLim=[-.25 15];a.YLim=[0 102];a.YTick=0:20:100;
    a.XLabel.String='Gap to slice envelope (%)';a.YLabel.String='Cumulative share (%)';
    b.XLim=[.00135 170];b.YLim=[1e-4 100];b.XMinorTick='off';b.YMinorTick='off';
    b.XLabel.String='M2 bending share (%)';
    d.YLim=[.84 2.85];d.YTick=1:.5:2.5;
    c.YLim=[-.16 .067];c.YTick=[-.15 -.1 -.05 0 .05];c.YTickLabelMode='auto';
    c.XLabel.String='Local control';
    a.XTickLabelMode='auto';d.YTickLabelMode='auto';
    sub=axes('Parent',f,'Tag','DataMagnification','Units','normalized','Position',[.292 99/H .156 19/H],'Color',W,'Box','off','FontName',family,'FontSize',8.8,'TickDir','out','LineWidth',.65,'XColor',I,'YColor',I);
    hold(sub,'on');
    inputs=readtable(fullfile(stage,'figures','F18_mechanism_controls','data','two_slice_upper_bound.csv'),'TextType','string');
    for i=1:2
        if i==1,ii="C005_T1";colour=B;else,ii="C005_T4";colour=O;end
        vv=sort(100*inputs.RelativeUpperGap(inputs.CaseID==ii & strcmpi(string(inputs.InteriorOfHighBoundary),"true")));
        assert(length(vv)==32);
        stairs(sub,[0;vv;.5+max(vv)],[0;(1:32)'/32*100;100],'-','Color',colour,'LineWidth',1.18,'Tag','ExtraDetail');
    end
    sub.XLim=[0 .5];sub.YLim=[0 105];sub.YTick=[0 50 100];sub.XTick=[0 .25 .5];
    sub.XTickLabel={'0','0.25','0.5'};text(sub,.27,118,'Gap (%)','Tag','PanelKey','FontName',family,'FontSize',9,'HorizontalAlignment','center','Color',I);
    delete(lg);dropkey(2,12);
    letter('c',3,70.4);letter('d',94,70.4);
    sample(20,148,9,B,'-',[],W,'X3, 32 states');sample(55,148,9,O,'-',[],W,'\Lambda, 32 states');
    sample(114,148,0,B,'none','o',W,'X3');sample(132,148,0,O,'none','^',W,'\Lambda');
    tile(15,71,G,'Direct spring');tile(45,71,O,'Axial redistribution');
    sample(17,65.5,0,I,'none','d',W,'Own field finite difference');
    lab(105,71,'{\itk}_{2}');sample(113,71,7,S,'-',[],W,'250');sample(132,71,7,G,'-',[],W,'2500');sample(153,71,7,P,'-',[],W,'25 000');
    sample(110,65,8,I,'-','o',W,'D01');sample(131,65,8,I,'--','s',W,'D04');target(150,65,'Ratio = 1');
 case 'F19'
    a=at(.2,.5845);b=at(.625,.5845);
    place(a,35,69,47.7,49);place(b,111.8,69,61.5,49);
    a.XLim=[0 8.8];a.XTick=0:2:8;a.XTickLabel={'0','2','4','6','8'};
    b.XTickLabel={'Original','New','Original','New'};b.YLim=[0 5.85];
    dropkey(63,65);
    sample(117,125,7,B,'-','o',W,'X3');sample(150,125,7,O,'-','^',W,'\Lambda');
    for y0=[46 38 30 22 14],tt=bypos(6,y0);delete(tt);end
    yc=[46 37.5 29 20.5 12];th=linspace(0,2*pi,73);
    words={'Pool identical positive ranges','Estimate {\itp}_{\itj} by compiled binning','Test  {\itu}_{\itb} {\itz}_{\itj} < {\itS}_{k,{\itj}}  at the split','Adjust the split if needed','Sum both branches or use direct bins'};
    seg(9.6,46,9.6,12,G,'-',.8);
    for j=1:5
        patch(can,9.6+2.68*cos(th),yc(j)+2.68*sin(th),G,'EdgeColor','none','Tag','PanelKey');
        mid(9.6,yc(j),num2str(j),'Color',W,'FontWeight','bold','FontSize',9.1);
        lab(15,yc(j),words{j});
    end
    seg(56,20.5,81,20.5,G,'--',.92);seg(81,20.5,81,29,G,'-',.92);
    seg(81,29,67,29,G,'-',.92);mark(67,29,G,'<',G,4.2);
    mid(69,24.6,'Recheck','Color',G,'FontSize',9.0);
    for t=findobj(can,'Type','text')'
        if t.Position(1)>=156 && t.Position(2)<51
            t.HorizontalAlignment='right';t.Position(1)=175;
        elseif t.Position(1)==139
            t.Position(1)=137;t.HorizontalAlignment='center';
        end
        if strcmp(t.String,'Old / new kernel'),t.String='Original vs new';end
        if strcmp(t.String,'Max error'),t.String='Max. error';end
    end
    for t=findobj(can,'Type','text')'
        if t.Position(1)>90 && t.Position(2)<=47 && t.Position(2)>=20,t.Position(2)=47+(t.Position(2)-47)*1.34;end
    end
    seg(96,51.4,177,51.4,I,'-',.72);seg(96,8.5,177,8.5,I,'-',.72);
 case 'F20'
    a=at(.1,.5999);b=at(.625,.5999);c=at(.1,.1197);
    place(a,16.7,81,67.6,42);place(b,111,81,62.5,42);
    place(c,16.7,14.8,67.6,42);
    a.YLim=[-12 368];a.YTick=0:90:360;
    dropkey(122,126);
    mark(20,130,R,'o',W,4.3);lab(23,130,'Baseline sites');
    mark(54,130,G,'o',G,2.5);lab(57,130,'Added sites');
    sample(109,130,0,U,'none','o',W,'Original');sample(135,130,0,G,'none','+',G,'2500');sample(156,130,0,P,'none','^',W,'25 000');
    b.XLabel.String='Scenario record (48 designs \times 3)';b.YLim=[-.012 .236];
    c.XLim=[-3 202];c.YLim=[-.00015 .0034];c.XLabel.String='Member index within topology';
    c.YLabel.String='Miner damage increment, \Delta{\itD}';
    delete(lg);
    sample(18,65,0,B,'none','o',W,'X3 O');sample(34,65,0,B,'none','o',B,'X3 F');
    sample(50,65,0,O,'none','^',W,'\Lambda O');sample(66,65,0,O,'none','^',O,'\Lambda F');
    sub=axes('Parent',f,'Tag','DataMagnification','Units','normalized','Position',[.289 35.4/H .155 17/H],'Color',W,'Box','off','FontName',family,'FontSize',8.8,'TickDir','out','LineWidth',.65,'XColor',I,'YColor',I);
    hold(sub,'on');
    for v=findobj(c,'Type','line','Marker','o')'
        line(sub,v.XData,v.YData,'Color',B,'LineStyle','none','Marker','o','MarkerFaceColor',v.MarkerFaceColor,'LineWidth',.7,'MarkerSize',3.2,'Tag','ExtraDetail');
    end
    sub.YLim=[-8e-6 1.16e-4];sub.YTick=[0 5e-5 1e-4];sub.YAxis.Exponent=-5;
    sub.XLim=[-6 202];sub.XTick=[0 100 200];text(sub,128,1.01e-4,'X3','Color',B,'FontName',family,'FontSize',9.3,'FontWeight','bold','Tag','PanelKey');
    for t=findobj(can,'Type','text')'
        if t.Position(1)>=158 && t.Position(2)<58
            t.Position(1)=175.1;t.HorizontalAlignment='right';
        elseif t.Position(1)==132||t.Position(1)==131
            t.Position(1)=138.6;t.HorizontalAlignment='center';
        elseif t.Position(1)==114||t.Position(1)==112
            t.Position(1)=117.8;t.HorizontalAlignment='center';
        end
    end
    seg(96,58.8,177,58.8,I,'-',.72);seg(96,12.3,177,12.3,I,'-',.72);
end
for t=findall(can,'Type','text')'
    if numel(string(t.String))==1 && ~isempty(regexp(char(string(t.String)),'^\([a-z]\)$','once'))
        t.FontWeight='bold';t.FontSize=11.6;t.FontAngle='normal';t.HorizontalAlignment='left';
        t.VerticalAlignment='middle';t.Color=I;t.Tag='PanelLetter';
    end
end
setappdata(f,'PanelDesignComplete',true);
finish_panel_axes(f);
drawnow;
    function a=at(x,y)
        [match,nm]=min(sum(abs(orig(:,1:2)-[x y]),2));assert(match<.021,'Panel not found at %.4g %.4g',x,y);a=A(nm);
    end
    function a=place(a,x,y,w,h)
        a.Position=[x/180 y/H w/180 h/H];
    end
    function o=lab(x,y,s,varargin)
        o=text(can,x,y,s,'Interpreter','tex','FontName',family,'FontSize',9.5,'Color',I,'HorizontalAlignment','left','VerticalAlignment','middle','Tag','PanelKey',varargin{:});
    end
    function o=mid(x,y,s,varargin)
        o=lab(x,y,s,varargin{:});o.HorizontalAlignment='center';
    end
    function o=mark(x,y,c,m,fill,sz)
        if nargin<6,sz=4.8;end
        o=line(can,x,y,'Color',c,'LineStyle','none','Marker',m,'MarkerSize',sz,'MarkerFaceColor',fill,'LineWidth',.83,'Tag','PanelKey');
    end
    function o=seg(x,y,x2,y2,c,ls,lw)
        if nargin<7,lw=1.32;end
        o=line(can,[x x2],[y y2],'Color',c,'LineStyle',ls,'LineWidth',lw,'Tag','PanelKey');
    end
    function rect(x,y,w,h,c,varargin)
        patch(can,x+[0 w w 0],y+[0 0 h h],c,'EdgeColor','none','Tag','PanelKey',varargin{:});
    end
    function tile(x,y,col,s)
        rect(x,y-1.34,4.6,2.68,col);lab(x+5.8,y,s);
    end
    function sample(x,y,len,c,ls,m,fc,s)
        if len>0,seg(x,y,x+len,y,c,ls);end
        if ~isempty(m),mark(x+len/2,y,c,m,fc);end
        if ~isempty(s),lab(x+len+2.4,y,s);end
    end
    function target(x,y,s)
        seg(x,y,x+9,y,R,':',.88);lab(x+11,y,s);
    end
    function tt=bypos(x,y)
        tx=findobj(can,'Type','text');np=vertcat(tx.Position);ix=find(max(abs(np(:,1:2)-[x y]),[],2)<.08);assert(numel(ix)==1,'Missing canvas text at %.3g %.3g',x,y);tt=tx(ix);
    end
    function t=letter(ch,x,y)
        t=findobj(can,'Type','text','String',['(' ch ')']);assert(isscalar(t),'Missing panel identifier %s',ch);t.Position=[x y 0];
    end
    function dropkey(ylo,yhi)
        for tt=findobj(can,'Type','text')'
            if tt.Position(2)<ylo||tt.Position(2)>yhi||strcmp(tt.Tag,'PanelKey'),continue;end
            if isempty(regexp(char(string(tt.String)),'^\([a-z]\)$','once')),delete(tt);end
        end
        for v=findobj(can,'Type','line')'
            if ~strcmp(v.Tag,'PanelKey') && all(v.YData>=ylo & v.YData<=yhi),delete(v);end
        end
    end
    function emphasize(a)
        cs=findall(a,'Type','constantline');
        for cl=cs'
            if abs(cl.Value+1)<1e-6,cl.Color=I;cl.LineWidth=1.05;cl.LineStyle=':';end
        end
    end
    function topkeys(x,y)
        sample(x,y,0,B,'none','o',B,'X3');
        sample(x+11.8,y,0,O,'none','^',O,'\Lambda');
    end
    function blocks(x,y)
        tile(x,y,G,'Development');tile(x+32,y,P,'Evaluation');
    end
    function smallmultiples(bb)
        for z=bb'
            z.YGrid='off';z.TickLength=[.022 .02];z.FontSize=9;
            for nm=findobj(z,'Type','text')'
                if numel(string(nm.String))==1 && ~isempty(regexp(char(string(nm.String)),'^[DV]\d\d$','once'))
                    nm.Units='normalized';nm.Position=[.96 .965 0];nm.VerticalAlignment='top';nm.HorizontalAlignment='right';nm.FontWeight='bold';
                    if startsWith(nm.String,'D'),nm.Color=G;else,nm.Color=P;end
                end
            end
        end
    end
    function c=hex(s)
        c=sscanf(s(2:end),'%2x%2x%2x').'/255;
    end
end

