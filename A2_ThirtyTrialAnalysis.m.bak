%% =====================================================================
%% LEARNING STAGE ANALYSIS
%% First30 vs Last30
%% Raw Split and Filtered Split
%% Pair3 Pair4 Pair5
%% =====================================================================

% Prompt for participant folder or MyDatas root
mf = mfilename('fullpath');
if isempty(mf)
    baseDir = fileparts(which(mfilename));
else
    baseDir = fileparts(mf);
end

defaultMyDatas = fullfile(baseDir, 'MyDatas');
selectedDir = uigetdir(defaultMyDatas, 'Select a participant folder or the MyDatas root');
if selectedDir == 0
    error('No directory selected. Aborting.');
end

% Determine participant directories to process
csvsHere = dir(fullfile(selectedDir, '*.csv'));
participantDirs = {};
if ~isempty(csvsHere)
    % User picked a participant folder directly
    participantDirs = {selectedDir};
else
    % Look for subfolders that contain CSVs matching _pairN_setM.csv
    subs = dir(selectedDir);
    subs = subs([subs.isdir]);
    subs = subs(~ismember({subs.name}, {'.','..'}));
    candidates = {};
    for s = subs'
        fl = dir(fullfile(selectedDir, s.name, '*.csv'));
        ok = false;
        for f = fl'
            if ~isempty(regexp(f.name, '_pair(\d+)_set(\d+)\.csv$', 'once'))
                ok = true; break;
            end
        end
        if ok
            candidates{end+1} = fullfile(selectedDir, s.name); %#ok<SAGROW>
        end
    end
    if isempty(candidates)
        error('No participant subfolders with matching CSVs found in %s', selectedDir);
    end
    names = cellfun(@(p) p(max(strfind(p, filesep))+1:end), candidates, 'UniformOutput', false);
    [sel, ok] = listdlg('PromptString', 'Select participant(s) to process', 'ListString', names, 'SelectionMode', 'multiple', 'ListSize', [300 300]);
    if ok == 0
        error('No participants selected. Aborting.');
    end
    participantDirs = candidates(sel);
end

% Process each selected participant folder
for pdx = 1:length(participantDirs)
    dataDir = participantDirs{pdx};
    fprintf('\n===== Processing participant folder: %s =====\n', dataDir);

    pair_list = [2 3 5];

    for current_pair = pair_list

    fprintf('\n====================================\n');
    fprintf('Processing Pair %d\n', current_pair);
    fprintf('====================================\n');

    %% -------------------------------------------------------------
    %% LOAD DATA FOR THIS PAIR
    %% -------------------------------------------------------------

    cues_all_p = [];

    max_sets_p = allsets(current_pair);

    for setn = 1:max_sets_p

        % Find any CSV in the folder matching the pair/set pattern
        pattern = fullfile(dataDir, ['*' '_pair' num2str(current_pair) '_set' num2str(setn) '.csv']);
        fl = dir(pattern);
        if isempty(fl)
            warning('Missing file for pair %d set %d in %s. Skipping.', current_pair, setn, dataDir);
            continue;
        end
        filename = fullfile(dataDir, fl(1).name);
        cues = readmatrix(filename);

        if size(cues,1) < size(cues,2)
            cues = cues';
        end

        rt_data = cues(:,2);
        valid_rt = rt_data(~isnan(rt_data) & rt_data > 0);

        if ~isempty(valid_rt) && max(valid_rt) < 5
            cues(:,2) = cues(:,2) * 1000;
        end

        all_color_indices = cues(:,3);
        unique_identifiers = unique(all_color_indices(~isnan(all_color_indices)));

        if length(unique_identifiers) > current_pair
            unique_identifiers = unique_identifiers(1:current_pair);
        end

        appeared_map = containers.Map('KeyType','double','ValueType','logical');

        for id = unique_identifiers'
            appeared_map(id) = false;
        end

        completeidx = 0;

        for i = 1:length(cues)

            current_color_index = cues(i,3);

            if isKey(appeared_map,current_color_index)
                appeared_map(current_color_index) = true;
            end

            if all(cell2mat(appeared_map.values))
                completeidx = i;
                break;
            end

        end

        if completeidx == 0
            continue;
        end

        cues = cues(completeidx:end,:);

        cues_all_p = [cues_all_p ; cues];

    end

    cues_all_p = rmmissing(cues_all_p);

    if isempty(cues_all_p)
        warning('Pair %d contains no usable data.', current_pair);
        continue;
    end

    %% -------------------------------------------------------------
    %% SAME / DIFF LABELS
    %% -------------------------------------------------------------

    is_same_full = logical([0 ; ...
        cues_all_p(2:end,3) == cues_all_p(1:end-1,3)]);

    is_diff_full = ~is_same_full;

    valid_rt_full = ...
        cues_all_p(:,2) > 0 & ...
        cues_all_p(:,2) < 2500;

    %% =============================================================
    %% VERSION 1 : RAW SPLIT
    %% =============================================================

    N = size(cues_all_p,1);

    if N < 30
        warning('Pair %d Raw: only %d trials.',current_pair,N);
    end

    first_idx = 1:min(30,N);
    last_idx = max(1,N-29):N;

    mask_first = false(N,1);
    mask_first(first_idx) = true;

    mask_last = false(N,1);
    mask_last(last_idx) = true;

    create_learning_figure( ...
        cues_all_p,...
        is_same_full,...
        is_diff_full,...
        valid_rt_full,...
        mask_first,...
        sprintf('Pair%d First30 Raw',current_pair),...
        darktones,...
        dkt_recent,...
        dkt_nonrecent,...
        niteration,...
        lwin,...
        timewidth,...
        fsize);
     
    create_learning_figure( ...
        cues_all_p,...
        is_same_full,...
        is_diff_full,...
        valid_rt_full,...
        mask_last,...
        sprintf('Pair%d Last30 Raw',current_pair),...
        darktones,...
        dkt_recent,...
        dkt_nonrecent,...
        niteration,...
        lwin,...
        timewidth,...
        fsize);

    %{
    create_learning_figure_pair( ...
        cues_all,...
        is_same,...
        is_diff,...
        valid_rt,...
        mask_first,...
        mask_last,...
        figtitle,...
        darktones,...
        dkt_recent,...
        dkt_nonrecent,...
        niteration,...
        lwin,...
        timewidth,...
        fsize,...
        pos3,pos4,pos8,pos16,pos32)
    %}

        %% ==========================================================
        %% HELPER
        %% ==========================================================

        VarNames = { ...
        'zTFM','wtnow','iter_mean','iter_std','f',...
        'relThetaalpha','iter_relThetaalpha',...
        'relThetaalpha_peak','iter_relThetaalpha_peak',...
        'psdnow','iter_meanpsd','iter_stdpsd',...
        'psdz','wavenow','Fitresults',...
        'z_thetaalpha','peak_z','peakf_z','coi'};

        % Combined figure title for this RAW analysis block
        figtitle = sprintf('Pair%d Raw Combined', current_pair);

        % Calculate plotting positions corresponding to frequencies (copied from RT_TFM_v2)
        syms x
        eqn = 4 == 1.771*exp(0.06931*x); S = solve(eqn); pos4 = double(S);
        eqn = 8 == 1.771*exp(0.06931*x); S = solve(eqn); pos8 = double(S);
        eqn = 16 == 1.771*exp(0.06931*x); S = solve(eqn); pos16 = double(S);
        eqn = 32 == 1.771*exp(0.06931*x); S = solve(eqn); pos32 = double(S);
        eqn = 13 == 1.771*exp(0.06931*x); S = solve(eqn); pos13 = double(S);
        eqn = 3 == 1.771*exp(0.06931*x); S = solve(eqn); pos3 = double(S);

        %% ==========================================================
        %% FIRST30
        %% ==========================================================

        rtsame_first = cues_all_p( ...
            is_same_full & mask_first & valid_rt_full & cues_all_p(:,1)==1,...
            2);

        rtdiff_first = cues_all_p( ...
            is_diff_full & mask_first & valid_rt_full & cues_all_p(:,1)==1,...
            2);

        fprintf('\n====================================\n');
        fprintf('%s\n',figtitle);
        fprintf('FIRST30\n');
        fprintf('Same N = %d\n',length(rtsame_first));
        fprintf('Diff N = %d\n',length(rtdiff_first));

        [zTFM,wtnow,iter_mean,iter_std,f,...
        relThetaalpha,iter_relThetaalpha,...
        relThetaalpha_peak,iter_relThetaalpha_peak,...
        psdnow,iter_meanpsd,iter_stdpsd,...
        psdz,wavenow,Fitresults,...
        z_thetaalpha,peak_z,peakf_z,coi] ...
        = RT_TFM_v2(rtsame_first,niteration,lwin,timewidth,0);

        VarRecent_First = { ...
        zTFM,wtnow,iter_mean,iter_std,f,...
        relThetaalpha,iter_relThetaalpha,...
        relThetaalpha_peak,iter_relThetaalpha_peak,...
        psdnow,iter_meanpsd,iter_stdpsd,...
        psdz,wavenow,Fitresults,...
        z_thetaalpha,peak_z,peakf_z,coi};

        fprintf('Same z_thetaalpha = %.3f\n',z_thetaalpha);
        fprintf('Same peak_z       = %.3f\n',peak_z);
        fprintf('Same peak_freq    = %.3f Hz\n',peakf_z);

        [zTFM,wtnow,iter_mean,iter_std,f,...
        relThetaalpha,iter_relThetaalpha,...
        relThetaalpha_peak,iter_relThetaalpha_peak,...
        psdnow,iter_meanpsd,iter_stdpsd,...
        psdz,wavenow,Fitresults,...
        z_thetaalpha,peak_z,peakf_z,coi] ...
        = RT_TFM_v2(rtdiff_first,niteration,lwin,timewidth,0);

        VarNonrecent_First = { ...
        zTFM,wtnow,iter_mean,iter_std,f,...
        relThetaalpha,iter_relThetaalpha,...
        relThetaalpha_peak,iter_relThetaalpha_peak,...
        psdnow,iter_meanpsd,iter_stdpsd,...
        psdz,wavenow,Fitresults,...
        z_thetaalpha,peak_z,peakf_z,coi};

        fprintf('Diff z_thetaalpha = %.3f\n',z_thetaalpha);
        fprintf('Diff peak_z       = %.3f\n',peak_z);
        fprintf('Diff peak_freq    = %.3f Hz\n',peakf_z);

        %% ==========================================================
        %% LAST30
        %% ==========================================================

        rtsame_last = cues_all_p( ...
            is_same_full & mask_last & valid_rt_full & cues_all_p(:,1)==1,...
            2);

        rtdiff_last = cues_all_p( ...
            is_diff_full & mask_last & valid_rt_full & cues_all_p(:,1)==1,...
            2);

        fprintf('\nLAST30\n');
        fprintf('Same N = %d\n',length(rtsame_last));
        fprintf('Diff N = %d\n',length(rtdiff_last));

        [zTFM,wtnow,iter_mean,iter_std,f,...
        relThetaalpha,iter_relThetaalpha,...
        relThetaalpha_peak,iter_relThetaalpha_peak,...
        psdnow,iter_meanpsd,iter_stdpsd,...
        psdz,wavenow,Fitresults,...
        z_thetaalpha,peak_z,peakf_z,coi] ...
        = RT_TFM_v2(rtsame_last,niteration,lwin,timewidth,0);

        VarRecent_Last = { ...
        zTFM,wtnow,iter_mean,iter_std,f,...
        relThetaalpha,iter_relThetaalpha,...
        relThetaalpha_peak,iter_relThetaalpha_peak,...
        psdnow,iter_meanpsd,iter_stdpsd,...
        psdz,wavenow,Fitresults,...
        z_thetaalpha,peak_z,peakf_z,coi};

        fprintf('Same z_thetaalpha = %.3f\n',z_thetaalpha);
        fprintf('Same peak_z       = %.3f\n',peak_z);
        fprintf('Same peak_freq    = %.3f Hz\n',peakf_z);

        [zTFM,wtnow,iter_mean,iter_std,f,...
        relThetaalpha,iter_relThetaalpha,...
        relThetaalpha_peak,iter_relThetaalpha_peak,...
        psdnow,iter_meanpsd,iter_stdpsd,...
        psdz,wavenow,Fitresults,...
        z_thetaalpha,peak_z,peakf_z,coi] ...
        = RT_TFM_v2(rtdiff_last,niteration,lwin,timewidth,0);

        VarNonrecent_Last = { ...
        zTFM,wtnow,iter_mean,iter_std,f,...
        relThetaalpha,iter_relThetaalpha,...
        relThetaalpha_peak,iter_relThetaalpha_peak,...
        psdnow,iter_meanpsd,iter_stdpsd,...
        psdz,wavenow,Fitresults,...
        z_thetaalpha,peak_z,peakf_z,coi};

        fprintf('Diff z_thetaalpha = %.3f\n',z_thetaalpha);
        fprintf('Diff peak_z       = %.3f\n',peak_z);
        fprintf('Diff peak_freq    = %.3f Hz\n',peakf_z);

        %% ==========================================================
        %% SHARED PSD LIMITS
        %% ==========================================================

        allpsd = [ ...
            VarRecent_First{10}(:); ...
            VarNonrecent_First{10}(:); ...
            VarRecent_Last{10}(:); ...
            VarNonrecent_Last{10}(:)];

        psdmin = min(allpsd);
        psdmax = max(allpsd);

        %% ==========================================================
        %% FIGURE
        %% ==========================================================

        figure('Name',figtitle);
        set(gcf,'Position',[50 50 2200 800]);

        %% ==========================================================
        %% FIRST30 SAME
        %% ==========================================================

        subplot(2,8,1);
        % ---- paste RT distribution code here ----
        title('First30 Same');

        subplot(2,8,2);
        imagesc(VarRecent_First{find(strcmp(VarNames,'zTFM'))});
        hold on;
        area(VarRecent_First{find(strcmp(VarNames,'coi'))},...
            'FaceColor','w','FaceAlpha',0.5,...
            'LineWidth',2,'EdgeColor','none');
        axis xy;
        yticks([pos4,pos8,pos16,pos32]);
        yticklabels([4,8,16,32]);
        ylim([pos3 35]);
        caxis([0 3]);
        colorbar;

        subplot(2,8,3);
        plot(VarRecent_First{find(strcmp(VarNames,'psdz'))},...
            'LineWidth',3);
        yline(0);
        xticks([pos4,pos8,pos16,pos32]);
        xticklabels([4,8,16,32]);
        xlim([pos3 35]);
        ylim([-2.5 4]);

        subplot(2,8,4);
        hold on;
        plot(VarRecent_First{11},':','LineWidth',3);
        plot(VarRecent_First{10},'LineWidth',3);
        xticks([pos4,pos8,pos16,pos32]);
        xticklabels([4,8,16,32]);
        xlim([pos3 35]);
        ylim([psdmin psdmax]);

        %% ==========================================================
        %% FIRST30 DIFF
        %% ==========================================================

        subplot(2,8,5);
        % ---- RT distribution code ----
        title('First30 Diff');

        subplot(2,8,6);
        imagesc(VarNonrecent_First{1});
        hold on;
        area(VarNonrecent_First{19},...
            'FaceColor','w','FaceAlpha',0.5,...
            'LineWidth',2,'EdgeColor','none');
        axis xy;
        yticks([pos4,pos8,pos16,pos32]);
        yticklabels([4,8,16,32]);
        ylim([pos3 35]);
        caxis([0 3]);
        colorbar;

        subplot(2,8,7);
        plot(VarNonrecent_First{13},'LineWidth',3);
        yline(0);
        xticks([pos4,pos8,pos16,pos32]);
        xticklabels([4,8,16,32]);
        xlim([pos3 35]);
        ylim([-2.5 4]);

        subplot(2,8,8);
        hold on;
        plot(VarNonrecent_First{11},':','LineWidth',3);
        plot(VarNonrecent_First{10},'LineWidth',3);
        xticks([pos4,pos8,pos16,pos32]);
        xticklabels([4,8,16,32]);
        xlim([pos3 35]);
        ylim([psdmin psdmax]);

        %% ==========================================================
        %% LAST30 SAME
        %% ==========================================================

        subplot(2,8,9);
        % ---- RT distribution code ----
        title('Last30 Same');

        subplot(2,8,10);
        imagesc(VarRecent_Last{1});
        hold on;
        area(VarRecent_Last{19},...
            'FaceColor','w','FaceAlpha',0.5,...
            'LineWidth',2,'EdgeColor','none');
        axis xy;
        yticks([pos4,pos8,pos16,pos32]);
        yticklabels([4,8,16,32]);
        ylim([pos3 35]);
        caxis([0 3]);
        colorbar;

        subplot(2,8,11);
        plot(VarRecent_Last{13},'LineWidth',3);
        yline(0);
        xticks([pos4,pos8,pos16,pos32]);
        xticklabels([4,8,16,32]);
        xlim([pos3 35]);
        ylim([-2.5 4]);

        subplot(2,8,12);
        hold on;
        plot(VarRecent_Last{11},':','LineWidth',3);
        plot(VarRecent_Last{10},'LineWidth',3);
        xticks([pos4,pos8,pos16,pos32]);
        xticklabels([4,8,16,32]);
        xlim([pos3 35]);
        ylim([psdmin psdmax]);

        %% ==========================================================
        %% LAST30 DIFF
        %% ==========================================================

        subplot(2,8,13);
        % ---- RT distribution code ----
        title('Last30 Diff');

        subplot(2,8,14);
        imagesc(VarNonrecent_Last{1});
        hold on;
        area(VarNonrecent_Last{19},...
            'FaceColor','w','FaceAlpha',0.5,...
            'LineWidth',2,'EdgeColor','none');
        axis xy;
        yticks([pos4,pos8,pos16,pos32]);
        yticklabels([4,8,16,32]);
        ylim([pos3 35]);
        caxis([0 3]);
        colorbar;

        subplot(2,8,15);
        plot(VarNonrecent_Last{13},'LineWidth',3);
        yline(0);
        xticks([pos4,pos8,pos16,pos32]);
        xticklabels([4,8,16,32]);
        xlim([pos3 35]);
        ylim([-2.5 4]);

        subplot(2,8,16);
        hold on;
        plot(VarNonrecent_Last{11},':','LineWidth',3);
        plot(VarNonrecent_Last{10},'LineWidth',3);
        xticks([pos4,pos8,pos16,pos32]);
        xticklabels([4,8,16,32]);
        xlim([pos3 35]);
        ylim([psdmin psdmax]);

        sgtitle(figtitle);

    

    %% =============================================================
    %% VERSION 2 : FILTERED SPLIT
    %% =============================================================

    valid_idx = find(valid_rt_full);

    Nv = length(valid_idx);

    if Nv < 30
        warning('Pair %d Filtered: only %d valid trials.', ...
            current_pair,Nv);
    end

    first_valid = valid_idx( ...
        1:min(30,Nv));

    last_valid = valid_idx( ...
        max(1,Nv-29):Nv);

    mask_first_valid = false(N,1);
    mask_first_valid(first_valid) = true;

    mask_last_valid = false(N,1);
    mask_last_valid(last_valid) = true;

    create_learning_figure( ...
        cues_all_p,...
        is_same_full,...
        is_diff_full,...
        valid_rt_full,...
        mask_first_valid,...
        sprintf('Pair%d First30 Filtered',current_pair),...
        darktones,...
        dkt_recent,...
        dkt_nonrecent,...
        niteration,...
        lwin,...
        timewidth,...
        fsize);

    create_learning_figure( ...
        cues_all_p,...
        is_same_full,...
        is_diff_full,...
        valid_rt_full,...
        mask_last_valid,...
        sprintf('Pair%d Last30 Filtered',current_pair),...
        darktones,...
        dkt_recent,...
        dkt_nonrecent,...
        niteration,...
        lwin,...
        timewidth,...
        fsize);

end
% Close participantDirs loop
end

function create_learning_figure( ...
    cues_all,...
    is_same,...
    is_diff,...
    valid_rt,...
    subset_mask,...
    figtitle,...
    darktones,...
    dkt_recent,...
    dkt_nonrecent,...
    niteration,...
    lwin,...
    timewidth,...
    fsize)

rtsame = cues_all( ...
    is_same & subset_mask & valid_rt & cues_all(:,1)==1,...
    2);

rtdiff = cues_all( ...
    is_diff & subset_mask & valid_rt & cues_all(:,1)==1,...
    2);

if length(rtsame) < 5
    warning('%s : Same RT count = %d', ...
        figtitle,length(rtsame));
end

if length(rtdiff) < 5
    warning('%s : Diff RT count = %d', ...
        figtitle,length(rtdiff));
end

[~,~,~,~,~,~,~,~,~,~,~,~,~,wave_same] = ...
    RT_TFM_v2(rtsame,niteration,lwin,timewidth,0);

[~,~,~,~,~,~,~,~,~,~,~,~,~,wave_diff] = ...
    RT_TFM_v2(rtdiff,niteration,lwin,timewidth,0);

figure('Name',figtitle);
set(gcf,'Position',[100 100 700 500]);

hold on;

max_density = max([ ...
    max(wave_same), ...
    max(wave_diff)]);

if max_density <= 0
    max_density = 1;
end

strip_scale = max_density * 0.25;

X_same = cues_all( ...
    is_same & subset_mask & valid_rt,...
    2);

X_diff = cues_all( ...
    is_diff & subset_mask & valid_rt,...
    2);

scatter( ...
    X_same,...
    -strip_scale*0.5 + ...
    (rand(size(X_same))-0.5)*strip_scale*0.3,...
    15,...
    'MarkerFaceColor', darktones{dkt_recent}, 'MarkerEdgeColor', darktones{dkt_recent}, 'MarkerFaceAlpha', 0.6);

scatter( ...
    X_diff,...
    -strip_scale*1.5 + ...
    (rand(size(X_diff))-0.5)*strip_scale*0.3,...
    15,...
    'MarkerFaceColor', darktones{dkt_nonrecent}, 'MarkerEdgeColor', darktones{dkt_nonrecent}, 'MarkerFaceAlpha', 0.6);

area(wave_diff,...
    'FaceColor',darktones{dkt_nonrecent},...
    'FaceAlpha',0.4);

area(wave_same,...
    'FaceColor',darktones{dkt_recent},...
    'FaceAlpha',0.1,...
    'LineStyle',':');

xlim([0 1500]);
ylim([-strip_scale*2.5 max_density*1.1]);

xlabel('RT [ms]');
ylabel('Density');

title(sprintf('%s | Same=%d Diff=%d',...
    figtitle,...
    length(rtsame),...
    length(rtdiff)));

ax = gca;
ax.LineWidth = 2;
ax.TickDir = 'out';
ax.FontName = 'arial';
ax.FontSize = fsize * 1.5;

end