function kw_run(mode)
%KW_RUN Main reproducible KW51 analysis, with input checks and plot replay.
%   kw_run('all')      Recompute inference, sensitivities and plots.
%   kw_run('check')    Check only the supplied files and numerical kernels.
%   kw_run('core')     Build the FE, fit the cases and write Tables 2 and 3.
%   kw_run('plot')     Redraw completed results.
root=fileparts(mfilename('fullpath'));
fullCase=isfile(fullfile(root,'kw_extras.m'));
if nargin==0
    if fullCase, mode='all'; else, mode='core'; end
end
mode=validatestring(mode,{'check','core','all','plot','extras'});
assert(fullCase || any(strcmp(mode,{'core','check'})),'KW51:CorePackage',...
    'Use kw_run(''core'') in this package. The other studies need the full repository.');
data=fullfile(root,'data'); out=fullfile(root,'results');
previousPath=path; previousDir=pwd; previousRng=rng;
cleanup=onCleanup(@()restore_session(previousPath,previousDir,previousRng)); %#ok<NASGU>
cd(root); addpath(root,fullfile(root,'src'),'-begin');
cfg=jsondecode(fileread(fullfile(root,'src','numeric_settings.json')));
if ~strcmp(mode,'plot')
    fprintf('KW51 | Checking measurements and model inputs.\n');
    samples=kw_preflight(data,cfg);
    if strcmp(mode,'check'), return; end
else
    if isfolder(fullfile(data,'model','dependencies','official_fe'))
        kwmo_setup(fullfile(data,'model'));
    end
end
if ismember(string(mode),["all","core"])
    % Keep earlier output separate from a fresh run, including all caches.
    if isfolder(out)
        items=dir(out);
        if any(~ismember({items.name},{'.','..'}))
            target=fullfile(root,['results_previous_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
            assert(~isfolder(target),'Cannot archive prior results.');
            [ok,msg]=movefile(out,target);
            assert(ok,'KW51:Archive','Cannot preserve prior results. %s',msg);
            fprintf('Earlier results preserved in %s\n',target);
        end
    end
    if ~isfolder(out), mkdir(out); end
    rng(cfg.seed,'twister');
    fprintf('KW51 | Screening, FE assembly and development.\n');
    g20_prepare(root,cfg,samples);
    fprintf('KW51 | Prediction on E1 to E4.\n');
    g20_predict(out,1:4);
    fprintf('KW51 | Opening withheld measurements for scoring.\n');
    g20_score(out);
end
if ~strcmp(mode,'core')
    assert(isfile(fullfile(out,'scores.csv')) && isfile(fullfile(out,'curves.csv')), ...
        'KW51:MissingResults','Run main_KW51 first to create results.');
    if strcmp(mode,'extras'), mode='all'; end
    if strcmp(mode,'all')
        fprintf('KW51 | Spatial compressed sensing and Table 4.\n');
        kw_benchmark;
    elseif isfile(fullfile(out,'CS','KW51_final_comparison.mat'))
        addpath(fullfile(root,'CS'),'-begin');
        plot_final_cs(fullfile(out,'CS'));
    end
    kw_extras(root,mode);
end
fprintf('KW51 | Outputs in %s\n',out);
end

function restore_session(previousPath,previousDir,previousRng)
cd(previousDir);
path(previousPath);
rng(previousRng);
end
