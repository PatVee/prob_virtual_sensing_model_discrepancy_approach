function gb_fig17(cfg)
% GB_FIG17  Mode-count sensitivity and paired bootstrap intervals.
out=cfg.figures;
T=readtable(fullfile(cfg.results,'GB23_Modes.csv'),'TextType','string');
assert(all(ismember({'Bearings','Modes','Target','With','Without','Gain','Lower95','Upper95'},...
    T.Properties.VariableNames)),'Unexpected GB23_Modes format.');
counts=[6 12 25 50 79 100];
groups=["Strain" "Deflection" "Bogie"];
data=cell(2,3);
for k=1:3
    for j=1:2
        s=sortrows(T(T.Bearings==j+1 & T.Target==groups(k) & ismember(T.Modes,counts),:),'Modes');
        assert(isequal(s.Modes(:)',counts),'Missing or duplicate mode counts.');
        v=[s.With s.Without s.Gain s.Lower95 s.Upper95];
        assert(all(isfinite(v),'all') && all(v(:,1:2)>=0,'all') && all(s.Lower95<=s.Upper95));
        assert(max(abs(s.Gain-(s.Without-s.With)))<1e-5,'Gain must be without minus with.');
        data{j,k}=s;
    end
end
render(out,'GB_Fig17_Comparison',data,counts,[1 2]);
end

function render(out,stem,data,counts,models)
x=1:numel(counts);iMain=find(counts==79);paired=numel(models)==2;
titles={'(a)  Strain (\mu\epsilon)','(b)  Deflection (mm)','(c)  Bogie load (kN)'};
c.ink=[.04 .055 .07];c.blue=[0 98 161]/255;c.orange=[198 74 10]/255;
c.green=[0 113 90]/255;c.grid=[.86 .89 .91];c.zero=[.32 .37 .41];
c.band=[.90 .93 .96];c.purple=[120 66 155]/255;
W=446;H=263+109*paired;
f=figure('Visible','off','Units','points','Position',[15 15 W H],...
    'Color','w','MenuBar','none','ToolBar','none','InvertHardcopy','off',...
    'PaperUnits','points','PaperSize',[W H],'PaperPosition',[0 0 W H],...
    'PaperPositionMode','manual','Renderer','painters',...
    'DefaultAxesFontName','Arial','DefaultTextFontName','Arial',...
    'DefaultAxesFontSize',8.25,'DefaultTextFontSize',9.2);
guard=onCleanup(@()close(f)); %#ok<NASGU>
b=axes('Parent',f,'Units','normalized','Position',[0 0 1 1],...
    'Visible','off','Color','none','XLim',[0 W],'YLim',[0 H],...
    'NextPlot','add','Clipping','off','DefaultTextColor',c.ink,...
    'DefaultTextInterpreter','none','DefaultTextVerticalAlignment','middle');
% Legend uses the same colours, line styles and marker sizes as the data.
y=H-11;
line(b,[9 29],[y y],'Color',c.blue,'LineWidth',1.08);
line(b,19,y,'Color',c.blue,'Marker','o','MarkerSize',4,'MarkerFaceColor',c.blue);
text(b,34,y,'With correction');
line(b,[109 129],[y y],'Color',c.orange,'LineWidth',1.04,'LineStyle','--');
line(b,119,y,'Color',c.orange,'Marker','d','MarkerSize',5.6,...
    'MarkerFaceColor','w','LineWidth',.96);
text(b,134,y,'Without correction');
if paired
    intervals(b,226,y,y-5.1,y+5.1,c.green,'s');
    text(b,234,y,'2 bearings');
    intervals(b,291,y,y-5.1,y+5.1,c.purple,'^');
    text(b,299,y,'3 bearings');
    keyX=358;key='79 modes';gainLabel='Reduction (95% CI)';
else
    intervals(b,226,y,y-5.1,y+5.1,c.green,'s');
    text(b,234,y,'Reduction (95% CI)');
    keyX=330;key='79-mode model';gainLabel='RMSE reduction';
end
patch(b,keyX+[0 13 13 0],y+[-5 -5 5 5],c.band,'EdgeColor','none');
text(b,keyX+18,y,key);
rowY=135+109*(numel(models)-1:-1:0);
for r=1:numel(models)
    label=sprintf('Mean RMSE (%d bearings)',models(r)+1);
    text(b,7,rowY(r)+42,label,'Rotation',90,'HorizontalAlignment','center');
end
text(b,7,71,gainLabel,'Rotation',90,'HorizontalAlignment','center');
text(b,240,6,'Number of retained FE modes','HorizontalAlignment','center');
left=[43 184 325];width=113;
for k=1:3
    text(b,left(k)+width/2,H-31,titles{k},'Interpreter','tex',...
        'FontWeight','bold','HorizontalAlignment','center','FontSize',9.55);
    both=vertcat(data{:,k});
    for r=1:numel(models)
        s=data{models(r),k};
        a=makePanel(f,[left(k) rowY(r) width 84],[both.With both.Without],false,counts,iMain,c);
        plot(a,x,s.Without,'--d','Color',c.orange,'LineWidth',1.04,...
            'MarkerSize',5.6,'MarkerFaceColor','w');
        plot(a,x,s.With,'-o','Color',c.blue,'LineWidth',1.08,...
            'MarkerSize',3.95,'MarkerFaceColor',c.blue);
    end
    a=makePanel(f,[left(k) 32 width 78],[both.Gain both.Lower95 both.Upper95],true,counts,iMain,c);
    % Offset the two estimates at each discrete count for legible intervals.
    s=data{models(1),k};
    intervals(a,x-.18*paired,s.Gain,s.Lower95,s.Upper95,c.green,'s');
    if paired
        s=data{2,k};
        intervals(a,x+.18,s.Gain,s.Lower95,s.Upper95,c.purple,'^');
    end
end
drawnow;
pdf=fullfile(out,[stem '.pdf']);print(f,pdf,'-dpdf','-painters');
info=dir(pdf);assert(isscalar(info) && info.bytes>1000);
fprintf('%s %d bytes\n',[stem '.pdf'],info.bytes);
end

function a=makePanel(f,pos,V,delta,counts,idx,c)
L=min(V(:));U=max(V(:));
if delta,L=min(0,L);U=max(0,U);end
span=U-L;if span<=100*eps(max(1,U)),span=max(.1,.2*abs(U));end
lo=L-.095*span;hi=U+.095*span;
if ~delta && lo<0 && L>.045*span,lo=0;end
% Round tick intervals without rounding away a nonzero change near zero.
ideal=(hi-lo)/4; decade=10^floor(log10(ideal));
steps=decade*[1 1.5 2 2.5 3 4 5 6 8 10 12];
step=steps(find(steps>=ideal*.86,1));
tick=step*(ceil(lo/step):floor(hi/step));
tick(abs(tick)<step*1e-7)=0;
a=axes('Parent',f,'Units','points','Position',pos,'Color','none',...
    'TickDir','out','TickLength',[.016 .016],'Box','off','Layer','top',...
    'XColor',c.ink,'YColor',c.ink,'LineWidth',.58,...
    'XLim',[.47 numel(counts)+.53],'YLim',[lo hi],'XTick',1:numel(counts),...
    'XTickLabel',cellstr(string(counts)),'XTickLabelRotation',0,...
    'YTick',tick,'NextPlot','add','YGrid','off','XGrid','off');
a.YAxis.Exponent=0;
patch(a,idx+[-.37 .37 .37 -.37],[lo lo hi hi],c.band,'EdgeColor','none');
for val=tick
    if delta && val==0
        line(a,a.XLim,[0 0],'Color',c.zero,'LineWidth',.76,'LineStyle','--');
    else
        line(a,a.XLim,[val val],'Color',c.grid,'LineWidth',.55);
    end
end
end

function intervals(a,x,m,l,u,color,marker)
% Draw percentile endpoints directly. No symmetry about the mean is assumed.
dx=.12;if numel(x)==1,dx=2.2;end
for j=1:numel(x)
    line(a,[x(j) x(j)],[l(j) u(j)],'Color',color,'LineWidth',.95);
    line(a,x(j)+[-dx dx],[l(j) l(j)],'Color',color,'LineWidth',.95);
    line(a,x(j)+[-dx dx],[u(j) u(j)],'Color',color,'LineWidth',.95);
end
line(a,x(:),m(:),'LineStyle','none','Marker',marker,'MarkerSize',3.9+strcmp(marker,'^')*.7,...
    'Color',color,'MarkerFaceColor',color);
end
