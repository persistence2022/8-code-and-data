function build_figure22_common
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
stem='F22_common_restraint';
folder=fullfile(root,'figures',stem,'data');
A=readtable(fullfile(folder,'common_steps.csv'),'TextType','string');
R=readtable(fullfile(folder,'design_ratios.csv'),'TextType','string');
assert(height(A)==1000 && height(R)==64)
A=A(~startsWith(A.CaseID,"C005"),:);
R=R(R.Segments==8,:);
assert(height(A)==960 && height(R)==32);
B=A(A.Segments==8,:);
assert(height(B)==480);
blocks=["D01" "D02" "D03" "D04" "V01" "V02" "V03" "V04"];
N=zeros(8,3);pairs=strings(8,3);
for g=1:8
 t=R(R.Comparison=="A1" & startsWith(R.Case,blocks(g)),:);
 assert(height(t)==3);
 t=sortrows(t,'Case');
 pairs(g,:)=t.Case';
 N(g,:)=str2double(extractAfter(t.Case,"_N"))';
 assert(all(diff(N(g,:))>0));
end
W=180;H=154;
[f,c]=figure_start(stem,W,H);
set(f,'DefaultAxesFontSize',9,'DefaultTextFontSize',9);
set(c,'Tag','CommonDesignComparisons','Clipping','off','FontSize',9);
ink=[23 36 46]/255;teal=[0 127 102]/255;violet=[119 85 142]/255;
slate=[104 116 125]/255;orange=[213 94 0]/255;blue=[0 114 178]/255;
rule=[206 215 221]/255;lt=[239 244 247]/255;mid=[227 235 241]/255;
x0=28.0;ww=17.2;right=x0+ww*8;centre=x0+ww*((1:8)-.5);
label(1.0,149.9,'(a)',11.4,ink,'left',true);
style={'gain','offset','opposite','loss'};
legends={'Reinforcing','Opposing','Sign change','Net loss'};
for k=1:4
 xl=[19.8 49.5 77.6 110.2];
 effect(xl(k),149.9,style{k});
 label(xl(k)+3.2,149.9,legends{k},9.2,ink,'left',false);
end
label(178.2,149.9,'L  2.5     H  25  MN m/rad',9.0,ink,'right',false);
barline(1,179,145.8,.55);
label(1.3,141.7,'Layout',9.1,ink,'left',false);
label(22.3,141.7,'Step',9.1,ink,'center',false);
texlabel(23.3,136.8,'{\itN}',9.6,ink,'center');
label(172.6,141.7,'Losses',9,ink,'center',false);
label(172.6,136.8,'of 24',8.9,ink,'center',false);
for g=1:8
 x=centre(g);
 label(x,141.7,char(blocks(g)),9.35,ink,'center',true);
 for q=1:3
  label(x+(q-2)*ww/3,136.8,num2str(N(g,q)),9,ink,'center',false);
 end
 if mod(g,2)==0,box(x-ww/2,45.7,ww,88.4,lt);end
end
for g=0:8
 line(c,[x0 x0]+g*ww,[45.7 144.2],'Color',rule,'LineWidth',.42);
end
barline(1,179,134.1,.58);
types=["k2","k2","k3","k3","both"];
held=[2500 25000 2500 25000 0];
axeslabels={'{\itk}_2   L','{\itk}_2   H','{\itk}_3   L','{\itk}_3   H','Both'};
plotids=["_T1","_T1","_T4","_T4"];degrees=[30 60 30 60];
ids=false(height(B),1);
for s=1:4
 yt=134.1-(s-1)*22.1;
 if s<3
  txt='X3';sym='o';col=blue;
 else
  txt=char(923);sym='^';col=orange;
 end
 mark(3.1,yt-8.6,sym,4.6,col,col,.6);
 label(6.3,yt-8.6,txt,9.7,col,'left',true);
 label(5.7,yt-14.0,[num2str(degrees(s)) char(176)],9.4,ink,'left',false);
 for row=1:5
  y=yt-(row-.5)*4.42;
  if row==5
   label(22.45,y,'Both',9.0,ink,'center',false);
  else
   texlabel(20.40,y,strtrim(axeslabels{row}(1:end-1)),9.15,ink,'center');
   line(c,[22.25 22.25],y+[-1.35 1.35],'Color',slate,'LineWidth',.58);
   label(24.32,y,axeslabels{row}(end),9,ink,'center',false);
  end
  total=0;
  taken=B.Axis==types(row)&B.Held_kNm==held(row)&B.Angle_deg==degrees(s);
  for g=1:8
   for q=1:3
    j=find(B.CaseID==pairs(g,q)+plotids(s)&taken);
    assert(isscalar(j)&&~ids(j));ids(j)=true;
    sf=B.FieldAtLowStiffnessSign(j);
    st=B.FieldAtHighStiffnessSign(j);
    assert(B.DirectSign(j)>0 && sf*st~=0 && B.NetSign(j)~=0);
    if B.NetSign(j)<0
     role='loss';total=total+1;
    elseif sf*st<0
     role='opposite';
    elseif sf>0
     role='gain';
    else
     role='offset';
    end
    effect(centre(g)+(q-2)*ww/3,y,role);
   end
  end
  if total>0,col2=orange;else,col2=slate;end
  label(172.55,y,num2str(total),9.2,col2,'center',total>0);
 end
 barline(1,179,yt-22.1,.62);
end
assert(all(ids));
label(1.0,40.2,'(b)',11.4,ink,'left',true);
label(14.0,40.2,'Lighter design',9.3,ink,'left',false);
mark(37.2,40.2,'o',4.8,blue,blue,.6);
label(40.0,40.2,'X3',9.6,blue,'left',true);
mark(52.0,40.2,'^',5.0,orange,orange,.6);
label(54.8,40.2,char(923),9.8,orange,'left',true);
box(64.8,37.9,5.0,4.7,mid);
label(67.3,40.0,'*',10.5,ink,'center',true);
label(71.5,40.2,'Separate panel counts',9.1,ink,'left',false);
line(c,[111.6 111.6],[38.25 42.15],'Color',ink,'LineWidth',.94);
for yy=[38.25 42.15],line(c,[110.45 112.75],[yy yy],'Color',ink,'LineWidth',.9);end
label(115.0,40.2,'Range at both angles for LL and HH',9.2,ink,'left',false);
barline(1,179,36.2,.55);
texlabel(23.3,29.5,'{\itN}',9.6,ink,'center');
label(2.4,24.4,'Mass',9.25,ink,'left',true);
texlabel(9.8,11.5,'{\itα}_{X3} / {\itα}_{Λ}',9.6,ink,'center');
texlabel(9.8,6.8,'LC3',9.1,ink,'center');
y0=0;y1=.5*ceil(2*max(R.MaxRatio));
assert(y1>y0);value=@(v) 2.5+(v-y0)*17.55/(y1-y0);
for g=1:8
 x=centre(g);
 box(x+.25*ww,1.30,ww*.25,30.25,lt);
 label(x,33.45,char(blocks(g)),9.35,ink,'center',true);
end
for g=0:8,line(c,[x0 x0]+g*ww,[1.4 35.55],'Color',rule,'LineWidth',.42);end
for z=[27.3 21.7],barline(1,179,z,.52);end
tick=.5;if (y1-y0)>2.55,tick=1;end
for val=y0:tick:y1+.01
 y=value(val);
 label(26,y,sprintf('%.1f',val),9.0,ink,'right',false);
 label(167.7,y,sprintf('%.1f',val),9.0,ink,'left',false);
 if val==1
  line(c,[x0 right],[y y],'Color',slate,'LineWidth',.72,'LineStyle','--');
 else
  barline(x0,right,y,.46);
 end
end
label(171.9,32.4,'X3',9.3,blue,'center',true);
label(172.0,28.55,'of 32',8.85,ink,'center',false);
label(172,24.4,num2str(sum(R.Lighter==1)),9.45,blue,'center',true);
seen=false(height(R),1);
for g=1:8
 x=centre(g);
 for q=1:4
  xx=x+(q-2.5)*ww/4;
  if q==4
   label(xx,29.1,'*',10.5,ink,'center',true);
   j=find(R.Comparison=="A2"&R.Case==blocks(g));
  else
   label(xx,29.5,num2str(N(g,q)),9,ink,'center',false);
   j=find(R.Comparison=="A1"&R.Case==pairs(g,q));
  end
  assert(isscalar(j)&&~seen(j));seen(j)=true;
  if R.Lighter(j)==1
   mark(xx,24.4,'o',4.55,blue,blue,.56);
  else
   assert(R.Lighter(j)==-1);
   mark(xx,24.4,'^',4.8,orange,orange,.56);
  end
  ratios=[R.Ratio30_2500(j),R.Ratio30_25000(j),R.Ratio60_2500(j),R.Ratio60_25000(j)];
  assert(abs(R.MinRatio(j)-min(ratios))<1e-10 && abs(R.MaxRatio(j)-max(ratios))<1e-10);
  yy=value([R.MinRatio(j) R.MaxRatio(j)]);
  line(c,[xx xx],yy,'Color',ink,'LineWidth',.93);
  for y=yy,line(c,xx+[-1.02 1.02],[y y],'Color',ink,'LineWidth',.88);end
  if R.MinRatio(j)<1
   mark(xx,yy(1),'o',4.5,orange,orange,.55);
   label(xx,yy(1)-3.12,sprintf('%.4f',R.MinRatio(j)),8.95,orange,'center',true);
  end
 end
end
assert(all(seen))
setappdata(f,'PanelDesignComplete',true);
set(f,'FileName','');
study_export_figure(f,root,stem,stem,[W H],'LC3 at 30 and 60 degrees, 48 designs, eight subsegments per member.');
 function label(x,y,str,fs,col,hor,bold)
  wt='normal';if bold,wt='bold';end
  text(c,x,y,str,'Color',col,'FontName','Times New Roman','FontWeight',wt,'FontSize',fs,...
   'Interpreter','none','HorizontalAlignment',hor,'VerticalAlignment','middle','Clipping','off');
 end
 function texlabel(x,y,str,fs,col,hor)
  text(c,x,y,str,'Color',col,'FontName','Times New Roman','FontSize',fs,'Interpreter','tex',...
   'HorizontalAlignment',hor,'VerticalAlignment','middle','Clipping','off');
 end
 function barline(xl,xr,y,lw)
  line(c,[xl xr],[y y],'Color',rule,'LineWidth',lw);
 end
 function box(x,y,sx,sy,col)
  patch(c,'XData',x+[0 sx sx 0],'YData',y+[0 0 sy sy],'FaceColor',col,'EdgeColor','none');
 end
 function mark(x,y,style,sz,color,fill,lw)
  line(c,x,y,'LineStyle','none','Marker',style,'MarkerEdgeColor',color,'MarkerFaceColor',fill,'MarkerSize',sz,'LineWidth',lw);
 end
 function effect(x,y,role)
  switch role
   case 'gain'
    line(c,x+[-1.51 1.51],[y y],'LineWidth',1.5,'Color',teal);
   case 'offset'
    for inc=[-1 1]
     line(c,x+inc*[.32 1.48],[y y],'LineWidth',1.03,'Color',slate);
    end
   case 'opposite'
    mark(x,y,'d',4.65,violet,'w',1.02);
   case 'loss'
    mark(x,y,'v',5.05,orange,orange,.74);
   otherwise
    error('Unrecognized exchange.')
  end
 end
end




