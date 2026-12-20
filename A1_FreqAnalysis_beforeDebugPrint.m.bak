% ####################################################################
% ###################### 1. SETUP AND INITIALIZATION ###################
% ####################################################################
close all;
clear all;


wmload = 3;
minRowsColorCheck = 150;  % CSV の行数がこれ以上のときだけ「全色が出たか」をチェック（未満なら全色既出とみなし1試行目から解析）
allsets = [nan, 8, 5, 4, 3, 3, 2, 2];
trialseach = [nan, 40, 60, 80 100 120 140 160];
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/exgfit.m'));
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/exgauss'));
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/functions'));
load('darktones.mat');
load('freqpositions.mat');
lw = 3;
subjid = "79_Hajime";
% cues will be initialized per-selected WM load below
cues_all = [];
cues_same = [];
cues_diff = [];
rt1diff = [];
rt2diff = [];
max_sets = allsets(wmload);
max_trials_per_set = trialseach(wmload);

% Determine data directory relative to this script so relative paths work
mf = mfilename('fullpath');
if isempty(mf)
    baseDir = fileparts(which(mfilename));
else
    baseDir = fileparts(mf);
    end

    % ----------------------------------------------------------------
    % Choose analysis mode: "Individual" (one participant folder) or
    % "Group" (a folder that contains several participant folders).
    % ----------------------------------------------------------------
    modeChoice = questdlg('Select analysis mode', 'Analysis mode', ...
        'Individual', 'Group', 'Individual');
    if isempty(modeChoice)
        error('No analysis mode selected. Aborting.');
    end
    isGroup = strcmp(modeChoice, 'Group');

    defaultMyDatas = fullfile(baseDir, 'Datas4');
    if ~exist(defaultMyDatas, 'dir')
        error('MyDatas folder not found under %s', baseDir);
    end

    if isGroup
        % Select the group folder; every subfolder holding *_pairN_setM.csv
        % files is treated as one participant.
        groupDir = uigetdir(defaultMyDatas, 'Select group folder containing participant folders');
        if isequal(groupDir, 0)
            error('No directory selected. Aborting.');
        end
        subEntries = dir(groupDir);
        subEntries = subEntries([subEntries.isdir] & ~startsWith({subEntries.name}, '.'));
        participantDirs = {};
        for k = 1:numel(subEntries)
            cand = fullfile(groupDir, subEntries(k).name);
            if ~isempty(dir(fullfile(cand, '*_pair*_set*.csv')))
                participantDirs{end + 1} = cand; %#ok<AGROW>
            end
        end
        if isempty(participantDirs)
            error('No participant folders with "_pairN_setM.csv" files found in %s', groupDir);
        end
        fprintf('Group mode: %d participant folder(s) found in %s\n', numel(participantDirs), groupDir);
    else
        % Prompt the user to select a single participant folder.
        selectedDir = uigetdir(defaultMyDatas, 'Select participant folder containing CSV files');
        if selectedDir == 0
            error('No directory selected. Aborting.');
        end
        participantDirs = {selectedDir};
    end

    % Discover available CSV files and extract pair numbers for each participant
    participantPairs = cell(size(participantDirs));
    for pIdx = 1:numel(participantDirs)
        fileList = dir(fullfile(participantDirs{pIdx}, '*.csv'));
        pairNums = nan(length(fileList),1);
        for k = 1:length(fileList)
            t = regexp(fileList(k).name, '_pair(\d+)_set(\d+)\.csv$', 'tokens', 'once');
            if ~isempty(t)
                pairNums(k) = str2double(t{1});
            end
        end
        participantPairs{pIdx} = unique(pairNums(~isnan(pairNums)))';
    end
    availablePairs = unique([participantPairs{:}]);
    if isempty(availablePairs)
        error('No matching CSV files with pattern "_pairN_setM.csv" found in %s', participantDirs{1});
    end

    % Let user pick which pair(s) (WM loads) to process
    pairOptions = arrayfun(@(p) sprintf('pair%d', p), availablePairs, 'UniformOutput', false);
    if isGroup
        pairPrompt = 'Select WM load(s) (pairs) to process for all participants';
    else
        pairPrompt = 'Select WM load(s) (pairs) to process';
    end
    [sel, ok] = listdlg('PromptString', pairPrompt, 'SelectionMode', 'multiple', 'ListString', pairOptions, 'ListSize', [240 200]);
    if ok == 0
        error('No pairs selected. Aborting.');
    end
    chosenPairs = availablePairs(sel);

    % In Group mode, choose the output folder up front so figures can be
    % saved (and closed) after each participant instead of piling up.
    if isGroup
        outputDir = uigetdir(groupDir, 'Select directory to save generated graphs');
        if isequal(outputDir, 0)
            error('No output directory selected. Aborting.');
        end
        failedRuns = {};
    end

% Keep figure handles so all generated figures can be saved after plotting.
freqFigures = {};
distFigures = {};
freqFileNames = {};
distFileNames = {};

% ####################################################################
% ################ PARTICIPANT LOOP (1 in Individual mode) ###########
% ####################################################################
for pIdx = 1:numel(participantDirs)
dataDir = participantDirs{pIdx};
pairsToRun = intersect(chosenPairs, participantPairs{pIdx});
if isGroup
    [~, currentParticipant] = fileparts(dataDir);
    fprintf('\n===== Participant %d/%d: %s =====\n', pIdx, numel(participantDirs), currentParticipant);
    if isempty(pairsToRun)
        warning('No selected pairs available for %s. Skipping.', currentParticipant);
        continue;
    end
end

% Loop over each selected WM load (pair) and run the full analysis, producing separate figures
for chosen = pairsToRun
nFreqBefore = numel(freqFigures);
nDistBefore = numel(distFigures);
try
    wmload = chosen;
    max_sets = allsets(wmload);
    max_trials_per_set = trialseach(wmload);

    % Initialize per-wmload accumulators
    cues_all = [];
    cues_same = [];
    cues_diff = [];
    %{
    % ====================================================================
    % ===== Z-SCORE SUMMARY & THRESHOLD COUNTS (LIMITED TO 4-13 Hz) ======
    % ====================================================================
    thresholds = [0, 0.5, 1.0, 1.5, 1.96, 5.0, 10.0];
    target_freq_range = [4, 13];

    conditions = {
        'Recent (Same)',       VarRecent{strcmp(VarNames, 'zTFM')}, VarRecent{strcmp(VarNames, 'f')};
        'Non-recent (Diff)',   VarNonrecent{strcmp(VarNames, 'zTFM')}, VarNonrecent{strcmp(VarNames, 'f')}
        };

    fprintf('\n======================================================\n');
    fprintf('  Z-SCORE SUMMARY (4 - 13 Hz | WM Load: %d)\n', wmload);
    fprintf('======================================================\n');

    for c = 1:size(conditions, 1)
        cond_name = conditions{c, 1};
        z_map_full = conditions{c, 2}; % [frequencies x timepoints]
        freq_vec   = conditions{c, 3}; % frequency vector in Hz

        % Find row indices corresponding to 4 - 13 Hz
        freq_mask = (freq_vec >= target_freq_range(1)) & (freq_vec <= target_freq_range(2));

        % Subselect frequency rows
        z_map = z_map_full(freq_mask, :);
        sub_freqs = freq_vec(freq_mask);

        % 1. Peak Z-score inside 4-13 Hz
        [max_z, max_linear_idx] = max(z_map(:));
        [f_sub_idx, t_idx] = ind2sub(size(z_map), max_linear_idx);

        peak_time_ms = timewidth(t_idx);
        peak_freq_hz = sub_freqs(f_sub_idx);

        fprintf('\nCondition: %s\n', cond_name);
        fprintf('  Band evaluated: %.2f - %.2f Hz\n', min(sub_freqs), max(sub_freqs));
        fprintf('  Peak Z-score  : %.4f\n', max_z);
        fprintf('  Time          : %d ms\n', peak_time_ms);
        fprintf('  Frequency     : %.2f Hz\n', peak_freq_hz);

        % 2. Threshold counts within 4-13 Hz band
        total_pts = numel(z_map);
        fprintf('  Threshold Counts (Total Matrix Points = %d):\n', total_pts);
        for th = thresholds
            n_above = sum(z_map(:) > th);
            pct_above = (n_above / total_pts) * 100;
            fprintf('    Z > %-4.2f : %8d points (%6.2f%%)\n', th, n_above, pct_above);
        end
    end
    fprintf('======================================================\n\n');
    %}

% ####################################################################
% ######################## DATA LOADING & CLEANING #####################
% ####################################################################
for setn = 1:max_sets
    % Look for any CSV file matching the expected pair/set pattern in the selected folder
    pattern = fullfile(dataDir, ['*' '_pair' num2str(wmload) '_set' num2str(setn) '.csv']);
    fl = dir(pattern);
    if isempty(fl)
        warning('Set %d file for pair %d not found in %s. Skipping.', setn, wmload, dataDir);
        continue;
    end
    filename = fullfile(dataDir, fl(1).name);
    cues = readmatrix(filename);
    
    if size(cues,1) < size(cues,2)
        cues = cues';
    end
    
    % --- AUTOMATIC RT UNIT CONVERSION ---
    rt_data = cues(:, 2);
    valid_rt = rt_data(~isnan(rt_data) & rt_data > 0);
    
    if ~isempty(valid_rt) && max(valid_rt) < 5 
        cues(:, 2) = cues(:, 2) * 1000;
        disp(['Set ' num2str(setn) ': RT data converted from seconds to milliseconds.']);
    end
    % --- END AUTOMATIC RT UNIT CONVERSION ---
    
    if size(cues,1) >= minRowsColorCheck
        % 1. Find the WMload unique color identifiers used in the entire set.
        all_color_indices = cues(:, 3);
        unique_identifiers = unique(all_color_indices(~isnan(all_color_indices)));
    
        if length(unique_identifiers) > wmload
            unique_identifiers = unique_identifiers(1:wmload);
        elseif length(unique_identifiers) < wmload
            warning('Set %d contains fewer than %d unique color identifiers.', setn, wmload);
        end
    
        appeared_map = containers.Map('KeyType', 'double', 'ValueType', 'logical');
        for id = unique_identifiers'
            appeared_map(id) = false;
        end
    
        completeidx = 0;
    
        for i = 1:length(cues)
            current_color_index = cues(i, 3);
        
            if isKey(appeared_map, current_color_index)
                appeared_map(current_color_index) = true;
            end
        
            if all(cell2mat(appeared_map.values))
                completeidx = i;
                break;
            end
        end
    else
        % 行数 < minRowsColorCheck: 全色が既に出た前提で1試行目から解析
        completeidx = 1;
    end
    
    if completeidx == 0
        warning('Complete index not found in set %d. Skipping set.', setn);
        continue;
    end
    
    cues = cues(completeidx:end,:);
    
    same_inp = cues(logical([0;cues(2:end,3)==cues(1:end-1,3)]),:);
    diff_inp = cues(logical([1;cues(2:end,3)~=cues(1:end-1,3)]),:);
    
    % Append data to accumulators
    cues_all = [cues_all; cues];
    cues_same = [cues_same; same_inp];
    cues_diff = [cues_diff; diff_inp];
    
    rtnow = cues(cues(:,1)==1 & cues(:,2)<2500,2);
    rtdiffnow = diff_inp(diff_inp(:,1)==1 & diff_inp(:,2)<2500 ,2);
    lenrtdiff = length(rtdiffnow);

end
cues_all = rmmissing(cues_all);
cues_same = rmmissing(cues_same);
cues_diff = rmmissing(cues_diff);

% --- NEW: CALCULATE SAME/DIFF FILTERS FOR THE FULL TIMELINE (Needed for strip plot) ---
cues_all_is_same = logical([0; cues_all(2:end, 3) == cues_all(1:end-1, 3)]);
cues_all_is_diff = ~cues_all_is_same;

% ####################################################################
% ################### BEHAVIORAL STATS CALCULATION ###################
% ####################################################################
aveHRsame = mean(cues_same(:,1));
aveHRdiff = mean(cues_diff(:,1));
rtsame_cor = cues_same(cues_same(:,1)==1 & cues_same(:,2)<2500,2);
rtdiff_cor = cues_diff(cues_diff(:,1)==1 & cues_diff(:,2)<2500,2);
rtdiff_wro = cues_diff(cues_diff(:,1)==0 & cues_diff(:,2)<2500,2);
rtsame_cor = rtsame_cor(:);
rtdiff_cor = rtdiff_cor(:);
rtdiff_wro = rtdiff_wro(:);
aveRTsame = mean(rtsame_cor);
aveRTdiff = mean(rtdiff_cor);
medianRTsame = median(rtsame_cor);
medianRTdiff = median(rtdiff_cor);

% ####################################################################
% ####################### 4. RT-TFM ANALYSIS SETUP ######################
% ####################################################################
niteration = 500;
lwin = 50;
timewidth = 1:2500;
plotyn = 0;
disp('--- DEBUG: rtsame_cor ---')
disp(size(rtsame_cor))
disp(sum(isnan(rtsame_cor)))
disp(sum(isinf(rtsame_cor)))
disp(isempty(rtsame_cor))
disp('--- DEBUG: cues_same ---')
size(cues_same)
disp(cues_same(1:10,:))
sum(cues_same(:,1)==1)
sum(cues_same(:,2)<2500)
sum(cues_same(:,1)==1 & cues_same(:,2)<2500)
[zTFM,wtnow,iter_mean,iter_std,f,relThetaalpha,iter_relThetaalpha,relThetaalpha_peak,iter_relThetaalpha_peak,psdnow,iter_meanpsd,iter_stdpsd,psdz,wavenow,Fitresults,z_thetaalpha,peak_z,peakf_z,coi] = RT_TFM_v2(rtsame_cor, niteration, lwin, timewidth, plotyn);
VarRecent = {zTFM,wtnow,iter_mean,iter_std,f,relThetaalpha,iter_relThetaalpha,relThetaalpha_peak,iter_relThetaalpha_peak,psdnow,iter_meanpsd,iter_stdpsd,psdz,wavenow,Fitresults,z_thetaalpha,peak_z,peakf_z,coi};
VarNames = {'zTFM', 'wtnow', 'iter_mean', 'iter_std', 'f', 'relThetaalpha', 'iter_relThetaalpha', 'relThetaalpha_peak', 'iter_relThetaalpha_peak', 'psdnow', 'iter_meanpsd', 'iter_stdpsd', 'psdz', 'wavenow', 'fitresults','z_thetaalpha','peak_z','peakf_z','coi'};
[zTFM,wtnow,iter_mean,iter_std,f,relThetaalpha,iter_relThetaalpha,relThetaalpha_peak,iter_relThetaalpha_peak,psdnow,iter_meanpsd,iter_stdpsd,psdz,wavenow,Fitresults,z_thetaalpha,peak_z,peakf_z,coi] = RT_TFM_v2(rtdiff_cor, niteration, lwin, timewidth, plotyn);
VarNonrecent = {zTFM,wtnow,iter_mean,iter_std,f,relThetaalpha,iter_relThetaalpha,relThetaalpha_peak,iter_relThetaalpha_peak,psdnow,iter_meanpsd,iter_stdpsd,psdz,wavenow,Fitresults,z_thetaalpha,peak_z,peakf_z,coi};
waveidx = find(strcmp(VarNames, 'wavenow'));

% ####################################################################
% ########################## 5. FIGURE PLOTTING ######################
% ####################################################################

fsize = 10;
% Derive age from the selected data directory name (e.g. '18_Tanaka')
[~, dataDirName] = fileparts(dataDir);
nameParts = regexp(dataDirName, '^([^_]+)_(.+)$', 'tokens', 'once');
if ~isempty(nameParts)
    ageNum = regexp(nameParts{1}, '^\d+', 'match', 'once');
    participantName = nameParts{2};
    if isempty(ageNum)
        ageNum = 'XX';
    end
else
    ageNum = 'XX';
    participantName = dataDirName;
end

fig1name = sprintf('%sy_%s_%dpair_freq', ageNum, participantName, wmload);
freqFigures{end + 1} = figure('Name', fig1name); % Main figure (RT-TFM analysis)
freqFileNames{end + 1} = fig1name;
set(gcf,'Position',[50,100,1600,350]);

% Define colors for plotting
dkt_nonrecent = 7; 
dkt_recent = 1;
rt_cutoff_filter = cues_all(:, 2) < 2500 & cues_all(:, 2) > 0;

% --- (5a) RT Distribution (Original Plot - Row 1, Col 1) ---
% 【【【【【You may comment out this whole section】】】】】
% 
% subplot(2,6,1);
% yyaxis right
% dkt = dkt_nonrecent;
% area(VarNonrecent{waveidx}, ...
%     'FaceColor', darktones{dkt}, ...
%     'FaceAlpha', 0.4, ...
%     'LineWidth', 2, ...
%     'EdgeColor', darktones{dkt});
% ylim([0 max(VarNonrecent{waveidx})*1.1]);
% yyaxis left
% dkt1 = dkt_recent;
% area(VarRecent{waveidx}, ...
%     'LineStyle', ':', ...
%     'FaceColor', darktones{dkt1}, ...
%     'FaceAlpha', 0.1, ...
%     'LineWidth', 2, ...
%     'EdgeColor', darktones{dkt1}, ...
%     'EdgeAlpha', 0.5);
% ylim([0 max(VarRecent{waveidx})*1.1]);
% ax = gca;
% ax.LineWidth = 2;
% ax.TickDir = 'out';
% ax.FontName = 'arial';
% ax.FontSize = fsize;
% xlabel('RT [ms]');
% ylabel('Density');
% ax.YAxis(1).Color = darktones{dkt1};
% ax.YAxis(2).Color = darktones{dkt};


% --- (5b) RAW RT STRIP PLOT (NEW, SEPARATE FIGURE) ---
fig2name = sprintf('%sy_%s_%dpair_dist', ageNum, participantName, wmload);
distFigures{end + 1} = figure('Name', fig2name);
distFileNames{end + 1} = fig2name;
set(gcf,'Position',[100, 100, 700, 500]); 

% Prepare RGB colors
dkt_nonrecent_rgb = darktones{dkt_nonrecent};
dkt_recent_rgb = darktones{dkt_recent};
alpha_val_fill = 0.3; 
alpha_val_edge = 0.5; % <<< Increased alpha for the edge
jitter_range = 0.025; 

hold on;

% 1. DETERMINE SCALING FACTOR for the Strip Plot
max_overall_density = max(max(VarRecent{waveidx}), max(VarNonrecent{waveidx}));
strip_plot_scaling = max_overall_density * 0.25;

% 2. PLOT STRIP DATA (Scatter Plots, Below the X-Axis)

% --- Recent (Same) Strip Plot ---
is_same_valid = cues_all_is_same & rt_cutoff_filter;
X_recent = cues_all(is_same_valid, 2);
Y_recent_base = -strip_plot_scaling * 0.5;
Y_recent = Y_recent_base + (rand(size(X_recent)) - 0.5) * (strip_plot_scaling * 0.3); % Add jitter

hRecentStrip = scatter(X_recent, Y_recent, 15, ...
    'MarkerFaceColor', dkt_recent_rgb, ...
    'MarkerEdgeColor', dkt_recent_rgb, ...
    'MarkerFaceAlpha', alpha_val_fill, 'MarkerEdgeAlpha', alpha_val_edge); % <<< Edge transparency set higher

% --- Non-Recent (Diff) Strip Plot ---
is_diff_valid = cues_all_is_diff & rt_cutoff_filter;
X_nonrecent = cues_all(is_diff_valid, 2);
Y_nonrecent_base = -strip_plot_scaling * 1.5;
Y_nonrecent = Y_nonrecent_base + (rand(size(X_nonrecent)) - 0.5) * (strip_plot_scaling * 0.3); % Add jitter

hNonrecentStrip = scatter(X_nonrecent, Y_nonrecent, 15, ...
    'MarkerFaceColor', dkt_nonrecent_rgb, ...
    'MarkerEdgeColor', dkt_nonrecent_rgb, ...
    'MarkerFaceAlpha', alpha_val_fill, 'MarkerEdgeAlpha', alpha_val_edge); % <<< Edge transparency set higher


% 3. PLOT DENSITY (Area Plots, using the positive range)

% Plot Non-Recent Density 
area(VarNonrecent{waveidx}, ...
    'FaceColor', darktones{dkt_nonrecent}, ...
    'FaceAlpha', 0.4, ...
    'LineWidth', 2, ...
    'EdgeColor', darktones{dkt_nonrecent});

% Plot Recent Density 
area(VarRecent{waveidx}, ...
    'LineStyle', ':', ...
    'FaceColor', darktones{dkt_recent}, ...
    'FaceAlpha', 0.1, ...
    'LineWidth', 2, ...
    'EdgeColor', darktones{dkt_recent}, ...
    'EdgeAlpha', 0.5);


% 4. FINAL AXIS ADJUSTMENTS
ax = gca;
ax.LineWidth = 2;
ax.TickDir = 'out';
ax.FontName = 'arial';
ax.FontSize = fsize * 1.5;

% Adjust Y-limits to span density (top) and strip plot (bottom)
ylim([strip_plot_scaling * -2.5, max_overall_density * 1.1]); 
xlim([0 2500]); 

xlabel('RT [ms]'); 
%title('Combined RT Distribution & Strip Plot');

% --- ADD LABELS FOR STRIP PLOT ---
% Use text annotations, placed near the Y-axis (X=0)
%text(0, Y_recent_base, ' Same', 'VerticalAlignment', 'middle', 'FontSize', fsize, 'Color', dkt_recent_rgb);
%text(0, Y_nonrecent_base, ' Diff', 'VerticalAlignment', 'middle', 'FontSize', fsize, 'Color', dkt_nonrecent_rgb);

% --- Adjust Y-axis to show density scale and suppress arbitrary strip labels ---
% Find a suitable maximum positive tick mark for density display
% Pick a "nice" step (1/2/2.5/5 x 10^n) so that at least 2 ticks above 0
% always fall inside the visible y-range, however small the density is.
y_top = max_overall_density * 1.1;   % same as the upper ylim above
if ~(isfinite(y_top) && y_top > 0)
    y_top = 1;
end
raw_step = y_top / 2;
mag = 10^floor(log10(raw_step));
nice_steps = [1 2 2.5 5 10] * mag;
nice_steps = nice_steps(floor(y_top ./ nice_steps + 1e-9) >= 2);
tick_step = max(nice_steps);
y_ticks_pos = 0:tick_step:(y_top + tick_step*1e-9);
% Enough decimals to show the step exactly (e.g. 0.0025 -> 4 decimals)
n_dec = max(0, -floor(log10(tick_step) + 1e-9));
if abs(round(tick_step*10^n_dec) - tick_step*10^n_dec) > 1e-6
    n_dec = n_dec + 1;
end
y_labels_pos = arrayfun(@(x) sprintf(['%.' num2str(n_dec) 'f'], x), y_ticks_pos, 'UniformOutput', false);

% Combine zero and positive ticks for the final display
set(ax, 'YTick', y_ticks_pos, 'YTickLabel', y_labels_pos); 
ylabel('Density'); 
set(ax, 'box', 'off');

% Add legend indicating color meaning (red = successive, blue = not successive)
try
    legend([hRecentStrip, hNonrecentStrip], {'successive', 'non-successive'}, 'Location', 'southeast');
catch
    % If handles are missing for any reason, fall back to a simple legend
    legend({'suc. (successive)', 'not successive'}, 'Location', 'southeast');
end


% --- RETURN TO THE CURRENT MAIN FIGURE ---
figure(freqFigures{end});

% ####################################################################
% ########################## FIGURE PLOTTING: Z-TFM ####################
% ####################################################################
zTFMidx = find(strcmp(VarNames, 'zTFM'));
coiidx = find(strcmp(VarNames, 'coi'));
coi = VarRecent{coiidx};
subplot(2,6,2);
imagesc(VarRecent{zTFMidx});
    hold on;
    area(coi,'FaceColor','w','FaceAlpha',0.5,'LineWidth',2,'EdgeColor','none');
    axis xy
    yticks([pos4,pos8,pos16,pos32]);
    yticklabels([4,8,16,32]);
    ylim([pos3 35]);
    set(gca,'FontSize',fsize);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    set(ax,'box','off');
    xlabel('Time [ms]');
    ylabel('Frequency [Hz]');
    set(gca,'FontSize',fsize);
    cb = colorbar;
    cb.Label.String = 'Z value';
    cb.Color = 'white';
    cb.Location = 'east';
    set(gca,'FontSize',fsize);
    caxis([0 3]);
    
    
subplot(2,6,8);
imagesc(VarNonrecent{zTFMidx});
    hold on;
    area(coi,'FaceColor','w','FaceAlpha',0.5,'LineWidth',2,'EdgeColor','none');
    axis xy
    yticks([pos4,pos8,pos16,pos32]);
    yticklabels([4,8,16,32]);
    ylim([pos3 35]);
    set(gca,'FontSize',fsize);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    set(ax,'box','off');
    xlabel('Time [ms]');
    ylabel('Frequency [Hz]');
    set(gca,'FontSize',fsize);
    cb = colorbar;
    cb.Label.String = 'Z value';
    cb.Color = 'white';
    cb.Location = 'east';
    set(gca,'FontSize',fsize);
    caxis([0 3]);
    
% ####################################################################
% ########################### FIGURE PLOTTING: PSD #####################
% ####################################################################
subplot(2,6,4);
psdnow = VarRecent{find(strcmp(VarNames,'psdnow'))};
iter_meanpsd = VarRecent{find(strcmp(VarNames,'iter_meanpsd'))};
iter_stdpsd = VarRecent{find(strcmp(VarNames,'iter_stdpsd'))};
dkt = dkt_recent;
hold on;
    plot(iter_meanpsd,':','LineWidth',5,'Color',darktones{dkt});
    ar = area([iter_meanpsd - iter_stdpsd, 2.*iter_stdpsd], 'LineWidth',1,'LineStyle',':','FaceColor','k','FaceAlpha',0.1,'EdgeColor','k');
    set(ar(1),'FaceColor','none');
    plot(psdnow,'LineWidth',5,'Color',darktones{dkt});
    xticks([pos4,pos8,pos16,pos32]);
    xticklabels([4,8,16,32]);
    xlim([pos3 35]);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    set(ax,'box','off');
    xlabel('Frequency [Hz]');
    ylabel('Amp. [a.u.]');
    set(gca,'FontSize',fsize);
ylim padded;
subplot(2,6,10);
psdnow = VarNonrecent{find(strcmp(VarNames,'psdnow'))};
iter_meanpsd = VarNonrecent{find(strcmp(VarNames,'iter_meanpsd'))};
iter_stdpsd = VarNonrecent{find(strcmp(VarNames,'iter_stdpsd'))};
dkt = dkt_nonrecent;
hold on;
    plot(iter_meanpsd,':','LineWidth',5,'Color',darktones{dkt});
    ar = area([iter_meanpsd - iter_stdpsd, 2.*iter_stdpsd], 'LineWidth',1,'LineStyle',':','FaceColor','k','FaceAlpha',0.1,'EdgeColor','k');
    set(ar(1),'FaceColor','none');
    plot(psdnow,'LineWidth',5,'Color',darktones{dkt});
    xticks([pos4,pos8,pos16,pos32]);
    xticklabels([4,8,16,32]);
    xlim([pos3 35]);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    set(ax,'box','off');
    xlabel('Frequency [Hz]');
    ylabel('Amp. [a.u.]');
    set(gca,'FontSize',fsize);
ylim padded;
subplot(2,6,3);
psdz = VarRecent{find(strcmp(VarNames,'psdz'))};
dkt = dkt_recent;
hold on;
    plot(psdz,'LineWidth',5,'Color',darktones{dkt});
    yline(0);
    xticks([pos4,pos8,pos16,pos32]);
    xticklabels([4,8,16,32]);
    ylim([-2.5 4]);
    xlim([pos3 35]);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    set(ax,'box','off');
    xlabel('Frequency [Hz]');
    ylabel('Z-Amp. [a.u.]');
    set(gca,'FontSize',fsize);

subplot(2,6,9);
psdz = VarNonrecent{find(strcmp(VarNames,'psdz'))};
dkt = dkt_nonrecent;
hold on;
    plot(psdz,'LineWidth',5,'Color',darktones{dkt});
    yline(0);
    xticks([pos4,pos8,pos16,pos32]);
    xticklabels([4,8,16,32]);
    ylim([-2.5 4]);
    xlim([pos3 35]);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    set(ax,'box','off');
    xlabel('Frequency [Hz]');
    ylabel('Z-Amp. [a.u.]');
    set(gca,'FontSize',fsize);

catch ME
    if ~isGroup
        rethrow(ME);
    end
    % Group mode: report the failure, discard this pair's partial figures, keep going
    warning('Analysis failed for %s, pair %d: %s', currentParticipant, chosen, ME.message);
    failedRuns{end + 1} = sprintf('%s (pair %d): %s', currentParticipant, chosen, ME.message); %#ok<AGROW>
    for k = nFreqBefore + 1:numel(freqFigures)
        if isgraphics(freqFigures{k}), close(freqFigures{k}); end
    end
    for k = nDistBefore + 1:numel(distFigures)
        if isgraphics(distFigures{k}), close(distFigures{k}); end
    end
    freqFigures = freqFigures(1:nFreqBefore);
    freqFileNames = freqFileNames(1:nFreqBefore);
    distFigures = distFigures(1:nDistBefore);
    distFileNames = distFileNames(1:nDistBefore);
end
end % pair loop

% Group mode: save this participant's figures, then close them
if isGroup
    for k = 1:numel(freqFigures)
        saveas(freqFigures{k}, fullfile(outputDir, [freqFileNames{k} '.png']));
        close(freqFigures{k});
    end
    for k = 1:numel(distFigures)
        saveas(distFigures{k}, fullfile(outputDir, [distFileNames{k} '.png']));
        close(distFigures{k});
    end
    freqFigures = {};
    distFigures = {};
    freqFileNames = {};
    distFileNames = {};
end
end % participant loop

if isGroup
    fprintf('\n===== Group analysis finished: %d participant(s), graphs saved to %s =====\n', numel(participantDirs), outputDir);
    if ~isempty(failedRuns)
        fprintf('The following runs failed and were skipped:\n');
        fprintf('  - %s\n', failedRuns{:});
    end
else
    % Select the output folder once all figures have been generated, then save them.
    outputDir = uigetdir(baseDir, 'Select directory to save generated graphs');
    if isequal(outputDir, 0)
        error('No output directory selected. Graphs were not saved.');
    end

    for k = 1:numel(freqFigures)
        saveas(freqFigures{k}, fullfile(outputDir, [freqFileNames{k} '.png']));
    end
    for k = 1:numel(distFigures)
        saveas(distFigures{k}, fullfile(outputDir, [distFileNames{k} '.png']));
    end
end