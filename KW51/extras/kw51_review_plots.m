function out = kw51_review_plots(runDir,out,keepFig)
% Plot the boundary comparison and strain and displacement histories.
if ~isfolder(out),mkdir(out);end
read=@(file)readtable(fullfile(runDir,file+".csv"),'TextType','string','VariableNamingRule','preserve');
S=read("scores"); T=read("curves"); Q=read("loads"); E=read("matched");
models=["Blueprint","Two","Four"]; sensors=["sgBD1718C","sgBD2324C","dABLA","dABLC"];
ids=["traindata_20191224_170117","traindata_20200111_171313","traindata_20200112_081124","traindata_20200112_171159"];
assert(nnz(startsWith(E.role,"D"))==16);
for j=1:4,assert(isequal(E.event(E.role=="E"+j),ids(j)),'Wrong evaluation cohort');end
assert(isequal(E.track(E.role=="E1"),"B") && isequal(E.track(E.role=="E2"),"A"));
% All line widths, font sizes and positions are in physical PDF points.
scale=1; blue=[0 99 159]/255;rust=[187 70 12]/255;grey=[.45 .45 .45];
black=[0 0 0];ink=.07+[0 0 0];shade=.84+.16*blue;
stamps={'Track B  |  24 Dec 2019, 17:01:17','Track A  |  11 Jan 2020, 17:13:13'};
names=["Fig05_boundary_comparison","","","Fig07_history_E1","Fig08_history_E2"];
heights=[188,309,309,393,393];
% Per-target median NRMSE and mean coverage. Exclude the early-only case.
stat=zeros(4,3,2); audit=table();
for j=1:4
    for k=1:3
        a=S(S.model==models(k) & S.target==sensors(j),:);
        assert(isequal(sort(a.event),["E1";"E2";"E3";"E4"]));
        stat(j,k,1)=100*median(a.NRMSE);stat(j,k,2)=100*mean(a.coverage);
        audit=[audit; table(sensors(j),models(k),stat(j,k,1),stat(j,k,2), ...
            'VariableNames',{'target','model','median_NRMSE_pct','mean_coverage_pct'})]; %#ok<AGROW>
    end
end
writetable(audit,fullfile(out,'figure05_values.csv'));
for n=[1 4 5]
    h=heights(n);w=450;
    f=figure('Visible','off','Color','w','Units','points',...
        'Position',[30 30 scale*w scale*h],'MenuBar','none','ToolBar','none',...
        'Name',char(names(n)),'NumberTitle','off','InvertHardcopy','off');
    clean=onCleanup(@()close(f));
    set(f,'PaperUnits','points','PaperSize',[w h],'PaperPosition',[0 0 w h],'PaperPositionMode','manual');
    ax=axes('Parent',f,'Units','normalized','Position',[0 0 1 1],'Visible','off',...
        'XLim',[0 w],'YLim',[0 h],'NextPlot','add','SortMethod','childorder','Clipping','off');
    if n==1, bars();
    else,historyPlot(n-3);
    end
    drawnow;
    dest=fullfile(out,char(names(n)));
    print(f,[dest '.pdf'],'-dpdf','-vector');
    if keepFig,savefig(f,[dest '.fig'],'compact');end
    fprintf('Created %s.pdf\n',names(n));
    clear clean
end

    function a=trace(e,model,target)
        a=T(T.event==e & T.model==model & T.target==target,:);
        a=sortrows(a,'time_s');sc=S(S.event==e & S.model==model & S.target==target,:);
        assert(height(sc)==1 && height(a)==sc.n && all(diff(a.time_s)>0));
        assert(all(isfinite([a.measured a.full a.load]),'all'));
        err=sqrt(mean((a.full-a.measured).^2))/(max(a.measured)-min(a.measured));
        assert(abs(err-sc.NRMSE)<1e-6,'History and score differ');
    end
    function bars()
        cols=[.4 .4 .4;.85 .425 0;0 0 .52];lx=[81 186 302];labs={'Blueprint','Two bearings','Four bearings'};
        for ii=1:3
            boxfill(lx(ii),177,14,5,cols(ii,:));label(lx(ii)+20,179.3,labs{ii},'left',10);
        end
        left=[67 268];maxima=[220 100];titles={'Median NRMSE (%)','Mean coverage (%)'};
        targets={['C 17' char(8211) '18'],['C 23' char(8211) '24'],'Leuven A','Leuven C'};
        for side=1:2
            x=left(side);label(x+84,158,titles{side},'center',10,true);
            for jj=0:4
                xx=x+42*jj;stroke([xx xx],[18 146],.82*ones(1,3),.45);
                label(xx,8,num2str(maxima(side)*jj/4),'center',10);
            end
            if side==2,stroke([427.6 427.6],[18 146],.35*ones(1,3),.4,[3 3]);end
            for jj=1:4
                y=130-32*(jj-1);
                if side==1,label(59,y,targets{jj},'right',10);end
                for kk=1:3
                    boxfill(x,y+5-(kk-1)*7,stat(jj,kk,side)*168/maxima(side),5,cols(kk,:));
                end
            end
        end
    end
    function historyPlot(ev)
        e="E"+ev;q=sortrows(Q(Q.event==e & Q.model=="Four",:),'bogie');
        nb=height(q);assert(nb==E.bogies(E.role==e) && isequal(q.bogie,(1:nb)'));
        hh=label(38,386,['\bf' char(e) '\rm  |  ' stamps{ev}],'left',10);
        hh.Interpreter='tex';
        label(446,386,sprintf('%d axles, %d bogies',nb*2,nb),'right',10);
        stroke([23 41],[370 370],grey,.98);label(45,370,'Measured','left',9.8);
        stroke([105 123],[370 370],ink,1.29);label(127,370,'Full prediction','left',9.8);
        boxfill(202,366.5,18,7,shade);label(224,370,'95% interval','left',9.8);
        stroke([287 305],[370 370],rust,.95,[3.4 2.15]);
        label(309,370,'Refit without modal correction','left',9.8);
        ticksY={0:10:30,0:5:25,-.5:.5:1.5,-1:2,200:40:360; ...
                0:10:30,0:10:30,-.2:.1:.1,0:.5:2,150:50:300};
        z=trace(e,"Four",sensors(1));dx=181/(z.time_s(end)-z.time_s(1));
        for ch=1:4
            a=trace(e,"Four",sensors(ch));s=S(S.model=="Four" & S.event==e & S.target==sensors(ch),:);
            x0=38+227*mod(ch-1,2);y0=271-117*floor((ch-1)/2);
            v=[a.measured a.full a.control a.low a.high];
            assert(all(isfinite(v),'all') && all(a.high>=a.low));
            assert(abs(sqrt(mean((a.control-a.measured).^2))/(max(a.measured)-min(a.measured))-s.control_nrmse)<1e-6);
            [dy,cy]=yrange(v,y0,76);cx=x0-dx*z.time_s(1);x=cx+dx*a.time_s;
            patch(ax,[x;flipud(x)],cy+dy*[a.low;flipud(a.high)],shade,'EdgeColor','none','Tag','95% prediction interval');
            fmt='%.0f';if ch==3 || (ev==2 && ch==4),fmt='%.1f';end
            ticks(x0,y0,181,76,0:2:(14-4*ev),cx,dx,ticksY{ev,ch},cy,dy,fmt,true);
            axisLabel(x0-33,y0+38,ch<=2);
            stroke(x,cy+dy*a.measured,grey,.98);
            stroke(x,cy+dy*a.full,ink,1.29);
            stroke(x,cy+dy*a.control,rust,.95,[3.4 2.15]);
            label(x0,y0+84.5,sprintf('(%c)  %s',96+ch,sensors(ch)),'left',9.65,true);
            label(x0+119,y0+84.5,sprintf('Full %.2f%%',100*s.NRMSE),'right',9.15);
            ht=label(x0+181,y0+84.5,sprintf('Refit %.2f%%',100*s.control_nrmse),'right',9.15);
            ht.Color=rust;
            label(x0+90.5,y0-19.7,'Time from entry (s)','center',9.9);
        end
        label(38,115,'(e)  Bogie loads','left',10,true);
        nominal(188,115);label(196,115,'Nominal','left',9.8);
        whisker(262,115,109.9,120.1);label(270,115,'Full fit and 95% interval','left',9.8);
        [dy,cy]=yrange([q.nominal q.estimated q.lo q.hi],28,74);
        ticks(38,28,408,74,[],0,1,ticksY{ev,5},cy,dy,'%.0f',true);
        ht=label(5.45,65,'Bogie load (kN)','center',9.9);ht.Rotation=90;
        for kk=1:nb
            x=38+(kk-.5)*408/nb;
            stroke([x x],[28 25.6],black,.45);label(x,20,num2str(kk),'center',10);
            nominal(x-3.8,cy+dy*q.nominal(kk));
            whisker(x+3.8,cy+dy*q.estimated(kk),cy+dy*q.lo(kk),cy+dy*q.hi(kk));
        end
        label(242,8,'Bogie number','center',10);
    end
    function [dy,base]=yrange(v,origin,len)
        lo=min(v(:));hi=max(v(:));assert(hi>lo);
        dy=len/(1.12*(hi-lo));base=origin+dy*(.06*(hi-lo)-lo);
    end
    function ticks(left,bottom,ww,hh,xt,ox,sx,yt,oy,sy,fmt,isHist)
        if isHist,gridcol=.83;ticklen=2.4;else,gridcol=.84;ticklen=2.3;end
        for val=xt
            x=ox+sx*val;
            stroke([x x],[bottom bottom+hh],gridcol*ones(1,3),.35);
            stroke([x x],[bottom bottom-ticklen],black,.45);
            label(x,bottom-7.6,num2str(val),'center',9.85);
        end
        for tickValue=yt
            val=tickValue;if abs(val)<1e-9,val=0;end
            y=oy+sy*val;
            if val==0,col=.65;lw=.44;else,col=gridcol;lw=.36;end
            stroke([left left+ww],[y y],col*ones(1,3),lw);
            stroke([left-2.3 left],[y y],black,.45);
            ht=label(left-4.4,y,sprintf(fmt,val),'right',10);ht.FontName='Times New Roman';
        end
        stroke([left left left+ww],[bottom+hh bottom bottom],black,.45);
    end
    function axisLabel(x,y,isStrain)
        if isStrain,txt='Strain (\mu\epsilon)';else,txt='Bearing motion (mm)';end
        ht=label(x+.35,y,txt,'center',9.8);ht.Rotation=90;
        if isStrain,ht.Interpreter='tex';end
    end
    function ht=label(x,y,txt,align,fs,bold)
        ht=text(ax,x,y,txt,'Interpreter','none','Color',black,'HorizontalAlignment',align,...
            'VerticalAlignment','middle','FontName','Arial','FontSize',fs*scale,'Clipping','off');
        if nargin==6 && bold,ht.FontWeight='bold';end
    end
    function boxfill(x,y,ww,hh,col)
        patch(ax,x+[0 ww ww 0],y+[0 0 hh hh],col,'EdgeColor','none');
    end
    function nominal(x,y)
        patch(ax,x+[-1 1 1 -1]*2.25,y+[-1 -1 1 1]*2.25,[1 1 1],'EdgeColor',rust,'LineWidth',.96*scale);
    end
    function whisker(x,y,lo,hi)
        stroke([x x NaN x-2.7 x+2.7 NaN x-2.7 x+2.7],[lo hi NaN lo lo NaN hi hi],blue,.99);
        line(ax,x,y,'LineStyle','none','Marker','o','MarkerSize',5.5*scale,'LineWidth',.45*scale,...
            'MarkerEdgeColor',[1 1 1],'MarkerFaceColor',blue);
    end
    function stroke(x,y,col,lw,pat)
        % Split in physical points for the original dash and dash-dot lengths.
        if nargin>4
            x=x(:);y=y(:);s=[0;cumsum(hypot(diff(x),diff(y)))];[s,ix]=unique(s);x=x(ix);y=y(ix);
            period=sum(pat);r=0:period:s(end);edges=[0 cumsum(pat)];
            lower=reshape(edges(1:2:end-1)'+r,[],1);upper=reshape(edges(2:2:end)'+r,[],1);
            ends=sort([s;lower(lower<s(end));upper(upper<s(end))]);ends=unique(ends);
            which=discretize(mod((ends(1:end-1)+ends(2:end))/2,period),edges);
            on=mod(which,2)==1;u=find(on);
            if isempty(u),return;end
            cut=[true;diff(u)>1];tail=[diff(u)>1;true];
            pairs=[u u+1 nan(size(u))]';pairs(1,~cut)=-1;pairs(3,~tail)=-1;
            pairs=pairs(pairs~=-1);v=nan(size(pairs));ok=isfinite(pairs);v(ok)=ends(pairs(ok));
            x=interp1(s,x,v);y=interp1(s,y,v);
        end
        line(ax,x,y,'LineWidth',lw*scale,'Color',col,'LineStyle','-','Clipping','off');
    end
end
