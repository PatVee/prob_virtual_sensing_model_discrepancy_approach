function gb_fig16(d,R,out,peakScale)
% GB_FIG16  Compare updated FE modes with shaker and ambient observations.
% Normalise both FE and shaker vectors at four shaker stations per mode.
% Compare to Lorenzen (2023), Fig. 7.14, doi:10.26083/tuprints-00026426,
% CC BY-SA 4.0, https://creativecommons.org/licenses/by-sa/4.0/.
% Digitised FE and ambient ordinates retain their nine-station comparison.
% A fourth argument optionally reproduces the earlier peak-normalised view.
if nargin<4,peakScale=false;end
fe=d.fe;c=fe.c;ids=d.idx(:);
x=R.sensorPositions(:);G=R.ourShapes;
ssi=R.ambientShapes;publishedFE=R.thesisShapes;
Sq=R.shakerShapes;Fq=R.shakerFE;girder=string(R.shakerGirder(:));
assert(isequal(ids,R.frequencyAndShape.Mode(:)) && isequal(size(Fq),[4 2]));
assert(max(abs(reshape(fe.freq(ids),[],1)-R.frequencyAndShape.FE_Hz))<1e-8);
assert(isequal(size(G),[9 2]) && isequal(size(Sq),[4 2]));
M=@(a,b)abs(sum(conj(a).*b,1)).^2./(sum(abs(a).^2,1).*sum(abs(b).^2,1));
xFull=c.length_m-fe.x(:);
for j=1:2
    P=fe.P(6*(fe.top(j,:)-1)+3,ids);
    hq=girder==char(64+j);assert(nnz(hq)==2);
    ig=1:4;if j==2,ig=5:9;end
    assert(max(abs(interp1(xFull,P,R.shakerX(hq))-Fq(hq,:)),[],'all')<1e-10);
    assert(max(abs(interp1(xFull,P,x(ig))-G(ig,:)),[],'all')<1e-10);
end
% Apply a single factor across BA and BB for each mode, with the current
% polarity. Four FE ordinates together have norm 1, as do the shaker data.
inside=xFull>=1-1e-9 & xFull<=17.4+1e-9;
assert(abs(min(xFull(inside))-1)<1e-8 && abs(max(xFull(inside))-17.4)<1e-8);
W=640;H=277;cols=[.015 .34 .61;.82 .30 .025];ink=[.08 .11 .15];
h=figure('Visible','off','Color','w','Units','points','Position',[10 10 W H],...
    'PaperUnits','points','PaperSize',[W H],'PaperPosition',[0 0 W H],...
    'DefaultAxesFontName','Arial','DefaultTextFontName','Arial');
cleanup=onCleanup(@()close(h));
b=axes('Parent',h,'Units','normalized','Position',[0 0 1 1],'XLim',[0 W],'YLim',[0 H],...
    'Visible','off','NextPlot','add','DefaultTextFontSize',11.5,'DefaultTextHorizontalAlignment','center','DefaultTextColor',ink,'DefaultTextInterpreter','none');
titles={'(a)  First bending','(b)  First torsion'};
for k=1:2
    x0=50+(k-1)*300;ww=269;
    ax=axes('Parent',h,'Units','points','Position',[x0 69 ww 180],...
       'Box','on','FontSize',10.5,'XColor',ink,'YColor',ink,'XLim',[1 17.4],...
       'XTick',[1 5.1 9.2 13.3 17.4],'TickDir','out','NextPlot','add',...
       'LineWidth',.65,'GridColor',[.63 .68 .74],'GridAlpha',.48);
    if peakScale
        if k==1,ylim(ax,[-.065 1.15]);yticks(ax,0:.25:1);
        else,ylim(ax,[-1.15 1.15]);yticks(ax,-1:.5:1);end
    elseif k==1, ylim(ax,[-.04 .695]);yticks(ax,0:.2:.6);
    else,ylim(ax,[-.715 .715]);yticks(ax,-.6:.3:.6);end
    title(ax,titles{k},'FontSize',12.5,'FontWeight','bold','Color',ink);
    grid(ax,'on'); yline(ax,0,'Color',[.56 .6 .65],'LineWidth',.65);
    if peakScale
        ord=fe.P(6*(fe.top(1:2,:)-1)+3,ids(k));
        scale=sign(G(1,k))/max(abs(ord(:)));
    else
        scale=sign(G(1,k))/norm(Fq(:,k),2);
    end
    Y=G(:,k)*scale;Ys=Fq(:,k)*scale;
    ya=ssi(:,k)*(ssi(:,k)'*Y)/(ssi(:,k)'*ssi(:,k));
    yp=publishedFE(:,k)*(publishedFE(:,k)'*Y)/(publishedFE(:,k)'*publishedFE(:,k));
    if peakScale
        yq=Sq(:,k)*(Sq(:,k)'*Ys)/(Sq(:,k)'*Sq(:,k));
    else
        yq=Sq(:,k)*sign(Sq(:,k)'*Ys)/norm(Sq(:,k),2);
        assert(abs(norm(Ys)-1)<1e-12 && abs(norm(yq)-1)<1e-12);
    end
    assert(abs(M(Ys,yq)-d.mac(k))<1e-7);
    assert(abs(M(Y,ya)-R.frequencyAndShape.OurFE_SSI(k))<1e-9);
    assert(abs(M(Y,yp)-R.frequencyAndShape.OurFE_ThesisFE(k))<1e-9);
    assert(min([ya;yp;yq])>ax.YLim(1) && max([ya;yp;yq])<ax.YLim(2));
    fprintf('FE mode %d, %.5f Hz. FE/shaker norms %.9f, %.9f. MAC: shaker %.6f, SSI %.6f, published FE %.6f.\n',...
        ids(k),fe.freq(ids(k)),norm(Ys),norm(yq),M(Ys,yq),M(Y,ya),M(Y,yp));
    ls={'-','--'};
    for j=1:2
        yv=fe.P(6*(fe.top(j,:)-1)+3,ids(k))*scale;
        assert(max(yv(inside))<ax.YLim(2) && min(yv(inside))>ax.YLim(1));
        fprintf('Girder %d, peak absolute ordinate %.6f.\n',j,max(abs(yv(inside))));
        plot(ax,xFull(inside),yv(inside),ls{j},'Color',cols(j,:),'LineWidth',1.7);
    end
    for j=1:2
        ix=1:4;if j==2,ix=5:9;end
        plot(ax,x(ix),yp(ix),'d','MarkerFaceColor','w','Color',cols(j,:),'MarkerSize',7.3,'LineWidth',1.25);
        plot(ax,x(ix),ya(ix),'o','MarkerFaceColor',cols(j,:),'Color','w','MarkerSize',5.9,'LineWidth',.65);
    end
    for j=1:2
        hit=girder==char(64+j);
        plot(ax,R.shakerX(hit),yq(hit),'^','MarkerFaceColor',cols(j,:),'Color','w','MarkerSize',8,'LineWidth',.79);
    end
end
text(b,11,159,'Normalised vertical mode shape','Rotation',90,'FontSize',11.4);
text(b,335,37,'Longitudinal position from the bridge end (m)','FontSize',11.3);
y=13;
line(b,[10 35],[y y],'Color',cols(1,:),'LineWidth',1.8);line(b,[138 163],[y y],'Color',cols(2,:),'LineWidth',1.8,'LineStyle','--');
text(b,40,y,'Updated FE, BA','HorizontalAlignment','left');text(b,168,y,'Updated FE, BB','HorizontalAlignment','left');
for j=1:2
    line(b,270+10*(j-1),y,'Marker','d','MarkerSize',7.3,'LineWidth',1.25,'Color',cols(j,:),'MarkerFaceColor','w');
    line(b,384+10*(j-1),y,'Marker','o','MarkerSize',5.9,'Color','w','MarkerFaceColor',cols(j,:));
end
text(b,289,y,'Lorenzen FE','HorizontalAlignment','left');text(b,402,y,'Ambient SSI','HorizontalAlignment','left');
for j=1:2,line(b,503+(j-1)*11,y,'Marker','^','MarkerSize',8,'Color','w','MarkerFaceColor',cols(j,:));end
text(b,524,y,'Shaker tests','HorizontalAlignment','left');
drawnow;
stem='GB_Fig16_ShakerModes';
if peakScale,stem='GB_Fig16_PeakScale';end
print(h,fullfile(out,[stem '.pdf']),'-dpdf','-vector');

end
