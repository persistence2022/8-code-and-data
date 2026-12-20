function build_figure25_interaction
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
stem='F25_axis_interaction';
folder=fullfile(root,'figures',stem,'data');
G=readtable(fullfile(folder,'common_factors.csv'),'TextType','string');
T=readtable(fullfile(folder,'axis_interaction.csv'),'TextType','string');
assert(height(G)==2800 && height(T)==200);
G=G(~startsWith(G.CaseID,"C005") & G.Segments==8,:);
T=T(~startsWith(T.CaseID,"C005") & T.Segments==8,:);
assert(height(G)==1344 && height(T)==96);
sm=(T.EquilibriumUpper+T.EquilibriumLower)/2;
u=500*(T.UpdateLLUpper+T.UpdateLLLower);
v=500*(T.UpdateHHUpper+T.UpdateHHLower);
A=zeros(height(T),4);
for ii=1:height(T)
 r=G(G.CaseID==T.CaseID(ii) & G.Angle_deg==T.Angle_deg(ii),:);
 assert(height(r)==14);
 k=1+(r.K2_kNm==25000)+2*(r.K3_kNm==25000);
 p=1+(r.ForceK2_kNm==25000)+2*(r.ForceK3_kNm==25000);
 for ref=[0 1 4]
  if ref==0, mask=(k==p);else, mask=(p==ref);end
  assert(isequal(sort(k(mask))',(1:4)));
  a=zeros(1,4);a(k(mask))=(r.AlphaUpper(mask)+r.AlphaLower(mask))/2;
  c0=log(a(1)*a(4)/(a(2)*a(3)));
  switch ref
   case 0
    assert(abs(sm(ii)-c0)<1e-12);A(ii,:)=a;
   case 1
    assert(abs(sm(ii)-u(ii)*.001-c0)<1e-12);
   case 4
    assert(abs(sm(ii)-v(ii)*.001-c0)<1e-12);
  end
 end
end
total=log(A(:,4)./A(:,1));
alone=100*(A(:,2).*A(:,3)./A(:,1).^2-1);
actual=100*(A(:,4)./A(:,1)-1);
S=readtable(fullfile(folder,'separate_steps.csv'),'TextType','string');
S=S(S.Segments==8 & S.ForceField=="Equilibrium" & ~startsWith(S.CaseID,"C005"),:);
assert(height(S)==96 && all(S.CaseID==T.CaseID) && all(S.Angle_deg==T.Angle_deg));
assert(max(abs(alone-S.SeparateChange_pct))<1e-9 && max(abs(actual-S.CombinedChange_pct))<1e-9);
assert(max(abs(total-log(1+alone/100)-sm))<1e-12);
example=A(T.CaseID=="V03_N04_T1" & T.Angle_deg==30,:);
assert(numel(example)==4 && example(2)<example(1) && example(3)>example(1));
x3=endsWith(T.CaseID,'T1');
group=1+2*(~x3)+(T.Angle_deg==60);
W=180;H=147;
[f,c]=figure_start(stem,W,H);
set(f,'DefaultAxesFontSize',9,'DefaultTextFontSize',9);
set(c,'Tag','AxisInteraction','Clipping','off','FontSize',9);
ink=[23 36 46]/255;teal=[0 127 102]/255;violet=[119 85 142]/255;
slate=[104 116 125]/255;orange=[213 94 0]/255;blue=[0 114 178]/255;
rule=[206 215 221]/255;lt=[238 245 248]/255;
cols=[blue;blue;orange;orange];syms={'o','o','^','^'};
xx=[14.4 106.6 14.4 106.6]; yy=[86.5 86.5 13.8 13.8];
sx=70.2;sy=49.6;
ptag={'(a)','(b)','(c)','(d)'};
for i=1:4
 lab(1.1+91.8*mod(i-1,2),yy(i)+55.8,ptag{i},11.4,ink,'left',true);
end
x=xx(1)+[6 sx/2 sx-6]; y=@(z) yy(1)+sy*(z-8.5)/(14-8.5);
labs={'LL','HL or LH','HH'};
for j=9:14
 line(c,xx(1)+[0 sx],y([j j]),'Color',rule,'LineWidth',.44);
 lab(xx(1)-1.8,y(j),num2str(j),9.1,ink,'right',false);
end
frame(1);
for j=1:3,lab(x(j),yy(1)-3.5,labs{j},9.4,ink,'center',false);end
lab(mean(x),yy(1)-9.45,'Spring setting',9.4,ink,'center',false);
tx(xx(1)-10,yy(1)+sy/2,'{\itα}',10,ink,'center',90);
lab(xx(1),yy(1)+55.8,['V03     X3     30' char(176)],9.4,blue,'left',true);
tx(xx(1)+26.5,yy(1)+55.8,'{\itN} = 4',9.4,ink,'left',0);
paths=[1 2 4;1 3 4];pc=[violet;teal];sty={'--','-'};
for j=1:2
 a=example(paths(j,:));
 line(c,x,y(a),'Color',pc(j,:),'LineStyle',sty{j},'LineWidth',1.3);
 mark(x(2),y(a(2)),'o',5.2,pc(j,:),pc(j,:),.7);
 line(c,xx(1)+[4 13],yy(1)+(48-6*j)+[0 0],'Color',pc(j,:),'LineStyle',sty{j},'LineWidth',1.25);
 tx(xx(1)+15,yy(1)+48-6*j,sprintf('{\\itk}_{%d} first',j+1),9.4,ink,'left',0);
end
mark(x([1 3]),y(example([1 4])),'o',5.2,ink,ink,.8);
lab(x(1)-1.6,y(example(1))+4.5,sprintf('%.4f',example(1)),9.1,ink,'left',false);
lab(x(3)-3,y(example(4)),sprintf('%.4f',example(4)),9.1,ink,'right',false);
lab(x(2)+4,y(example(2))-.5,sprintf('%.4f',example(2)),9.1,violet,'left',true);
lab(x(2)-2.2,y(example(3))+4.3,sprintf('%.4f',example(3)),9.1,teal,'right',true);
assert(min(sm)>0 && max(sm)<.65 && all(actual>0) && sum(alone<0)==26);
pan(2,alone,actual,[-.3 160],[0 165],[-.2 -.02 0 .02 .2 2 20 100],0:40:160,'Separate effects (%)','Joint change (%)');
subx=[-1.2 3];suby=[-.52 .32];
mx=4*ceil((max(u)+.8)/4);my=4*ceil((max(v)+.8)/4);
pan(3,u,v,[-4.8 mx],[-2 my],-4:4:mx,0:4:my,'10^3 {\itD}_{LL}','10^3 {\itD}_{HH}');
pan(4,u,v,subx,suby,-1:1:3,-.4:.2:.2,'10^3 {\itD}_{LL}','10^3 {\itD}_{HH}');
setappdata(f,'PanelDesignComplete',true);
set(f,'FileName','');
study_export_figure(f,root,stem,stem,[W H],'Equilibrium and two fixed axial fields at four stiffness settings, LC3, n = 8.');
 function pan(idx,xdat,ydat,xrange,yrange,xtr,ytr,xt,yt)
  x0=xx(idx);y0=yy(idx);
  if idx==2
   tr=@(z)asinh(z/.005);
   xc=@(z)x0+sx*(tr(z)-tr(xrange(1)))/diff(tr(xrange));
  else
   xc=@(z)x0+sx*(z-xrange(1))/diff(xrange);
  end
  yc=@(z)y0+sy*(z-yrange(1))/diff(yrange);
  active=xdat>=xrange(1)&xdat<=xrange(2)&ydat>=yrange(1)&ydat<=yrange(2);
  if idx<4,assert(all(active));end
  if idx==2
   patch(c,[x0 xc(0) xc(0) x0],y0+[0 0 sy sy],[.992 .944 .895],'EdgeColor','none');
  elseif idx>=3
   patch(c,[x0 xc(0) xc(0) x0],yc([0 0 yrange(2) yrange(2)]),lt,'EdgeColor','none');
   patch(c,xc([0 xrange(2) xrange(2) 0]),[y0 y0 yc(0) yc(0)],lt,'EdgeColor','none');
  end
  for tick=xtr
   bw=.43;lc=rule;if abs(tick)<1e-8,bw=.77;lc=slate;end
   line(c,xc([tick tick]),y0+[0 sy],'Color',lc,'LineWidth',bw);
   lab(xc(tick),y0-3.3,val(tick),8.9,ink,'center',false);
  end
  for tick=ytr
   bw=.43;lc=rule;if abs(tick)<1e-8,bw=.77;lc=slate;end
   line(c,x0+[0 sx],yc([tick tick]),'Color',lc,'LineWidth',bw);
   lab(x0-1.8,yc(tick),val(tick),8.9,ink,'right',false);
  end
  frame(idx);
  tx(x0+sx/2,y0-9.2,xt,9.55,ink,'center',0);
  tx(x0-11.6,y0+sy/2,yt,9.55,ink,'center',90);
  if idx==2
   lab((x0+xc(0))/2,yc(139),sprintf('%d of %d',sum(xdat<0),numel(xdat)),9.35,orange,'center',true);
  elseif idx==3
   line(c,xc(subx([1 2 2 1 1])),yc(suby([1 1 2 2 1])),'Color',violet,'LineStyle','--','LineWidth',1.05);

  end
  for m=[1 3 2 4]
   cl=cols(m,:);src=cl;if mod(m,2)==0,src='none';end
   subset=group==m & active;
   sz=[4.25 4.25 4.8 4.8];if idx==3,sz=[3.25 3.25 3.7 3.7];end
   mark(xc(xdat(subset)),yc(ydat(subset)),syms{m},sz(m),cl,src,.83);
   labx=x0+.9+(m-1)*17.65;
   mark(labx,y0+55.8,syms{m},sz(m),cl,src,.85);
   labn='X3';if m>2,labn=char(923);end
   lab(labx+2.1,y0+55.8,[labn ' ' num2str(30+30*(mod(m,2)==0)) char(176)],9.1,ink,'left',false);
  end
 end
 function s=val(num)
  if abs(num)<1e-9,num=0;end
  s=strrep(sprintf('%g',num),'-',char(8722));
 end
 function frame(i1)
  line(c,xx(i1)+[0 sx sx 0 0],yy(i1)+[0 0 sy sy 0],'LineWidth',.75,'Color',ink);
 end
 function lab(x1,y1,str,fs,col,hor,bold)
  wt='normal';if bold,wt='bold';end
  text(c,x1,y1,str,'Color',col,'FontName','Times New Roman','FontWeight',wt,'FontSize',fs,...
   'Interpreter','none','HorizontalAlignment',hor,'VerticalAlignment','middle','Clipping','off');
 end
 function tx(x1,y1,str,fs,col,hor,rot)
  text(c,x1,y1,str,'Color',col,'FontName','Times New Roman','FontSize',fs,'Interpreter','tex',...
   'HorizontalAlignment',hor,'Rotation',rot,'VerticalAlignment','middle','Clipping','off');
 end
 function mark(x1,y1,style,sz,color,fill,lw)
  line(c,x1,y1,'LineStyle','none','Marker',style,'MarkerEdgeColor',color,'MarkerFaceColor',fill,'MarkerSize',sz,'LineWidth',lw);
 end
end
