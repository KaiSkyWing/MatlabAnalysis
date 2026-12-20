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

% ---- Fig 2C / 2D (論文 Fig. 2c, 2d と同じ図) の設定: Group mode のときだけ描画 ----
fig2_oldAgeThreshold   = 65;     % フォルダ名の先頭の年齢がこれ以上なら Old, 未満なら Young
fig2_requireAllPairs   = true;   % true: 選んだ pair をすべて持つ参加者だけを使う
                                 %       (pair3,4,5 を選べば Exp1 の参加者だけになり、pair5 のみの Exp2 参加者は除かれる)
fig2_sigLine           = 1.96;   % 個人の peak z の有意ライン (表示と人数集計のみ)
fig2_freqLim           = [3 20]; % Fig 2C の横軸 [Hz]
fig2_conds             = {'non'};% Fig 2C に描く条件: {'non'} / {'suc','non'}
fig2Res = struct('name', {}, 'age', {}, 'group', {}, 'pair', {}, 'cond', {}, ...
    'f', {}, 'psdz', {}, 'zTA', {}, 'peakZ', {}, 'peakF', {}, 'nRT', {}, 'HR', {}, 'medRT', {});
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
        % 複数のグループフォルダ (例: 若年のフォルダと高齢のフォルダ) を続けて選べる。
        % Young / Old はフォルダ名の先頭の年齢で決める (fig2_oldAgeThreshold)。
        groupDirs = {};
        startDir = defaultMyDatas;
        while true
            if isempty(groupDirs)
                dlgTitle = 'Select group folder containing participant folders';
            else
                dlgTitle = 'Select another group folder (e.g. the Old group)';
            end
            gd = uigetdir(startDir, dlgTitle);
            if isequal(gd, 0)
                if isempty(groupDirs)
                    error('No directory selected. Aborting.');
                end
                break;
            end
            if ~any(strcmp(groupDirs, gd))
                groupDirs{end + 1} = gd; %#ok<AGROW>
            end
            startDir = fileparts(gd);
            addMore = questdlg(sprintf('%d folder(s) selected. Add another group folder?', numel(groupDirs)), ...
                'Group folders', 'Add another', 'Done', 'Done');
            if ~strcmp(addMore, 'Add another'), break; end
        end
        groupDir = groupDirs{1};
        participantDirs = {};
        for gIdx = 1:numel(groupDirs)
            subEntries = dir(groupDirs{gIdx});
            subEntries = subEntries([subEntries.isdir] & ~startsWith({subEntries.name}, '.'));
            for k = 1:numel(subEntries)
                cand = fullfile(groupDirs{gIdx}, subEntries(k).name);
                if ~isempty(dir(fullfile(cand, '*_pair*_set*.csv')))
                    participantDirs{end + 1} = cand; %#ok<AGROW>
                end
            end
        end
        if isempty(participantDirs)
            error('No participant folders with "_pairN_setM.csv" files found in the selected folder(s).');
        end
        fprintf('Group mode: %d participant folder(s) found in:\n', numel(participantDirs));
        fprintf('   %s\n', groupDirs{:});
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
    if fig2_requireAllPairs && numel(pairsToRun) < numel(chosenPairs)
        fprintf('  [skip] %s has only %s (needs all of %s; fig2_requireAllPairs = true)\n', currentParticipant, ...
            mat2str(pairsToRun), mat2str(chosenPairs));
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
% ---- DEBUG PRINT (compare with A8_LearningCurve_Acurracy_IndividualAll) ----
[~, dbgName] = fileparts(dataDir);
fprintf('\n===== [A1 DEBUG] %s pair%d (non-successive, correct) =====\n', dbgName, wmload);
fprintf('  length(rtdiff_cor)        : %d\n', numel(rtdiff_cor));
fprintf('  n after rmoutliers        : %d\n', numel(rmoutliers(rtdiff_cor)));
fprintf('  mean / median / sum RT    : %.3f / %.3f / %.3f ms\n', ...
    mean(rtdiff_cor), median(rtdiff_cor), sum(rtdiff_cor));
fprintf('  first 5 RT                : %s\n', mat2str(rtdiff_cor(1:min(5,end))', 6));
fprintf('  peak_z = %.3f at %.2f Hz\n', peak_z, peakf_z);
fprintf('  %8s  %8s\n', 'f [Hz]', 'psdz');
band_dbg = find(f >= 4 & f <= 13);
for k_dbg = band_dbg(:)'
    fprintf('  %8.2f  %8.3f\n', f(k_dbg), psdz(k_dbg));
end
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
% ---- FREQUENCY AXIS FIX: tick positions from the actual cwt frequency vector ----
% (freqpositions.mat assumed f(1) = 1.9 Hz; with timewidth = 1:2500, f(1) = 1.09 Hz -> 8-bin shift)
f_ax = VarRecent{find(strcmp(VarNames, 'f'))};
posFromHz = @(hz) interp1(log(f_ax(:)), (1:numel(f_ax))', log(hz));
pos3 = posFromHz(3); pos4 = posFromHz(4); pos8 = posFromHz(8);
pos13 = posFromHz(13); pos16 = posFromHz(16); pos32 = posFromHz(32);
posTop = posFromHz(20);   % upper display limit (old fixed index 35 = 20 Hz under the old assumption)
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
    ylim([pos3 posTop]);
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
    ylim([pos3 posTop]);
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
    xlim([pos3 posTop]);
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
    xlim([pos3 posTop]);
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
    xlim([pos3 posTop]);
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
    xlim([pos3 posTop]);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    set(ax,'box','off');
    xlabel('Frequency [Hz]');
    ylabel('Z-Amp. [a.u.]');
    set(gca,'FontSize',fsize);

% ---- Fig 2C / 2D 用に、この参加者・この pair の結果をためる ----
if isGroup
    ageVal = str2double(ageNum);
    if isnan(ageVal)
        grpName = 'Unknown';
    elseif ageVal >= fig2_oldAgeThreshold
        grpName = 'Old';
    else
        grpName = 'Young';
    end
    condVars  = {VarRecent, VarNonrecent};
    condNames = {'suc', 'non'};
    condHR    = [aveHRsame, aveHRdiff];
    condMed   = [medianRTsame, medianRTdiff];
    condN     = [numel(rtsame_cor), numel(rtdiff_cor)];
    for cc = 1:2
        V = condVars{cc};
        fig2Res(end + 1) = struct('name', dataDirName, 'age', ageVal, 'group', grpName, ...
            'pair', wmload, 'cond', condNames{cc}, ...
            'f', V{strcmp(VarNames, 'f')}(:), 'psdz', V{strcmp(VarNames, 'psdz')}(:), ...
            'zTA', V{strcmp(VarNames, 'z_thetaalpha')}, 'peakZ', V{strcmp(VarNames, 'peak_z')}, ...
            'peakF', V{strcmp(VarNames, 'peakf_z')}, 'nRT', condN(cc), ...
            'HR', condHR(cc), 'medRT', condMed(cc)); %#ok<SAGROW>
    end
end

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
% ####################################################################
% ############ GROUP FIGURES: Fig 2C and Fig 2D (論文 Fig. 2c, 2d) ######
% ####################################################################
% Group mode のときだけ描く。
%   Fig 2C: 各参加者の RT 分布の周波数パワー (psdz = サロゲートに対する z) を周波数ごとに描く。
%           細線 = 個人, 太線 = 群平均。行 = Young / Old, 列 = pair。
%   Fig 2D: 行動 theta-alpha value (z_thetaalpha: 4-13 Hz のパワー和をサロゲートで z 化) を
%           pair x successive/non-successive x 群 で棒 (平均) + 点 (個人) で描く。
%           * は 0 より大きいかの片側 Wilcoxon 符号順位検定 (論文と同じ)。
%           群間 (Young vs Old) は両側 Wilcoxon 順位和検定。人数が少ないので参考値。
if isGroup && ~isempty(fig2Res)
    T2 = struct2table(rmfield(fig2Res, {'f', 'psdz'}));
    grpOrder = {'Young', 'Old', 'Unknown'};
    grpsPresent = grpOrder(ismember(grpOrder, unique(T2.group)));
    pairsPresent = unique(T2.pair)';
    nG = numel(grpsPresent); nP = numel(pairsPresent);
    condLabel = struct('suc', 'Successive', 'non', 'Non-successive');
    condCol   = struct('suc', darktones{1}, 'non', darktones{7});
    okLen = arrayfun(@(r) numel(r.psdz) > 1, fig2Res);   % RT_TFM_v2 が NaN を返した (データ空) ものを除く
    fAx = fig2Res(find(okLen, 1)).f;

    % ---------------- Fig 2C ----------------
    figC = figure('Name', 'Fig2C_FrequencyPower', 'Color', 'w', ...
        'Position', [60 80 330 * nP + 80, 280 * nG + 60]);
    for gi = 1:nG
        for pi_ = 1:nP
            ax = subplot(nG, nP, (gi - 1) * nP + pi_); hold(ax, 'on');
            patch(ax, [4 13 13 4], [-10 -10 10 10], [0.92 0.92 0.92], 'EdgeColor', 'none', ...
                'HandleVisibility', 'off');
            yline(ax, 0, 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
            hMean = gobjects(0); lgd = {};
            for ci = 1:numel(fig2_conds)
                cnd = fig2_conds{ci};
                sel = find(strcmp({fig2Res.group}, grpsPresent{gi}) & [fig2Res.pair] == pairsPresent(pi_) ...
                    & strcmp({fig2Res.cond}, cnd) & okLen);
                if isempty(sel), continue; end
                Z = [fig2Res(sel).psdz];                     % freq x participants
                for s = 1:size(Z, 2)
                    plot(ax, fAx, Z(:, s), '-', 'Color', [condCol.(cnd) 0.35], 'LineWidth', 0.8, ...
                        'HandleVisibility', 'off');
                end
                hMean(end + 1) = plot(ax, fAx, mean(Z, 2, 'omitnan'), '-', 'Color', condCol.(cnd), ...
                    'LineWidth', 3); %#ok<AGROW>
                lgd{end + 1} = sprintf('%s (n = %d)', condLabel.(cnd), size(Z, 2)); %#ok<AGROW>
            end
            set(ax, 'XScale', 'log');
            xlim(ax, fig2_freqLim); ylim(ax, [-3 5]);
            xticks(ax, [4 8 16]);
            xlabel(ax, 'Frequency [Hz]'); ylabel(ax, 'Z amp. [a.u.]');
            title(ax, sprintf('%s, %d-pair', grpsPresent{gi}, pairsPresent(pi_)), 'FontWeight', 'normal');
            if ~isempty(hMean), legend(ax, hMean, lgd, 'Box', 'off', 'Location', 'northeast', 'FontSize', 8); end
            ax.LineWidth = 1.5; ax.TickDir = 'out'; ax.FontName = 'arial'; ax.FontSize = 10; box(ax, 'off');
        end
    end
    sgtitle(figC, 'Frequency power of RT distributions (thin: individuals, thick: mean; gray: 4-13 Hz)');
    saveas(figC, fullfile(outputDir, 'Fig2C_FrequencyPower.png'));

    % ---------------- Fig 2D ----------------
    figD = figure('Name', 'Fig2D_ThetaAlphaValue', 'Color', 'w', 'Position', [100 100 220 * nP + 260, 420]);
    ax = axes(figD); hold(ax, 'on');
    conds = {'suc', 'non'};
    nSlot = nG * 2;
    slotW = 0.8 / nSlot;
    offs  = ((1:nSlot) - (nSlot + 1) / 2) * slotW;
    mk = {'o', '^', 's'};
    hLeg = gobjects(0); legTxt = {};
    allVals = T2.zTA(isfinite(T2.zTA));
    yTop = max([allVals; 1]) + 0.6;
    yBot = min([allVals; -1]) - 0.4;
    statRows = {};
    for pi_ = 1:nP
        for gi = 1:nG
            for ci = 1:2
                slot = (gi - 1) * 2 + ci;
                x0 = pi_ + offs(slot);
                v = T2.zTA(strcmp(T2.group, grpsPresent{gi}) & T2.pair == pairsPresent(pi_) & strcmp(T2.cond, conds{ci}));
                v = v(isfinite(v));
                if isempty(v), continue; end
                col = condCol.(conds{ci});
                if gi == 1, fc = col; fa = 0.35; else, fc = 'w'; fa = 1; end   % Young: 塗り, Old: 白抜き
                hb = bar(ax, x0, mean(v), slotW * 0.85, 'FaceColor', fc, 'FaceAlpha', fa, 'EdgeColor', col, 'LineWidth', 1.5);
                if numel(v) > 1
                    errorbar(ax, x0, mean(v), std(v) / sqrt(numel(v)), 'k', 'LineWidth', 1.2, 'CapSize', 4, ...
                        'HandleVisibility', 'off');
                end
                jit = (rand(size(v)) - 0.5) * slotW * 0.6;
                scatter(ax, x0 + jit, v, 18, 'Marker', mk{gi}, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
                p1 = signrank(v, 0, 'tail', 'right');      % 片側: theta-alpha value > 0
                st = pStars(p1);
                if ~isempty(st)
                    text(ax, x0, yTop - 0.3, st, 'HorizontalAlignment', 'center', 'FontSize', 12, 'Color', col);
                end
                if pi_ == 1
                    hLeg(end + 1) = hb; %#ok<AGROW>
                    legTxt{end + 1} = sprintf('%s, %s', grpsPresent{gi}, condLabel.(conds{ci})); %#ok<AGROW>
                end
                statRows(end + 1, :) = {grpsPresent{gi}, pairsPresent(pi_), conds{ci}, numel(v), mean(v), std(v), ...
                    p1, sum(T2.peakZ(strcmp(T2.group, grpsPresent{gi}) & T2.pair == pairsPresent(pi_) ...
                    & strcmp(T2.cond, conds{ci})) > fig2_sigLine)}; %#ok<AGROW>
            end
        end
        % Young vs Old (両側 Wilcoxon 順位和検定)
        if all(ismember({'Young', 'Old'}, grpsPresent))
            for ci = 1:2
                vy = T2.zTA(strcmp(T2.group, 'Young') & T2.pair == pairsPresent(pi_) & strcmp(T2.cond, conds{ci}));
                vo = T2.zTA(strcmp(T2.group, 'Old')   & T2.pair == pairsPresent(pi_) & strcmp(T2.cond, conds{ci}));
                vy = vy(isfinite(vy)); vo = vo(isfinite(vo));
                if numel(vy) >= 2 && numel(vo) >= 2
                    pG = ranksum(vy, vo);
                    if pG < 0.05
                        sY = find(strcmp(grpsPresent, 'Young')); sO = find(strcmp(grpsPresent, 'Old'));
                        xa = pi_ + offs((sY - 1) * 2 + ci); xb = pi_ + offs((sO - 1) * 2 + ci);
                        yb = yTop + 0.1 + 0.35 * (ci - 1);
                        plot(ax, [xa xa xb xb], [yb - 0.1 yb yb yb - 0.1], 'k-', 'LineWidth', 1, 'HandleVisibility', 'off');
                        text(ax, mean([xa xb]), yb + 0.05, pStars(pG), 'HorizontalAlignment', 'center', ...
                            'VerticalAlignment', 'bottom', 'FontSize', 11);
                    end
                end
            end
        end
    end
    yline(ax, 0, 'k-', 'HandleVisibility', 'off');
    xlim(ax, [0.4, nP + 0.6]); ylim(ax, [yBot, yTop + 0.9]);
    xticks(ax, 1:nP); xticklabels(ax, arrayfun(@num2str, pairsPresent, 'UniformOutput', false));
    xlabel(ax, '#pair'); ylabel(ax, 'Behav. theta-alpha value');
    legend(ax, hLeg, legTxt, 'Box', 'off', 'Location', 'northwest', 'FontSize', 9);
    ax.LineWidth = 1.5; ax.TickDir = 'out'; ax.FontName = 'arial'; ax.FontSize = 12; box(ax, 'off');
    title(ax, sprintf(['color: one-tailed signrank > 0;  black bracket: Young vs Old ranksum\n' ...
        '* p<.05  ** p<.01  *** p<.001']), 'FontWeight', 'normal', 'FontSize', 9);
    saveas(figD, fullfile(outputDir, 'Fig2D_ThetaAlphaValue.png'));

    % ---------------- 統計を Command Window に ----------------
    fprintf('\n==================== Fig 2D statistics (behavioral theta-alpha value) ====================\n');
    fprintf('%-6s %5s %-5s %4s %8s %8s %12s %12s\n', 'Group', 'pair', 'cond', 'n', 'mean', 'SD', 'p(>0, 1-t)', sprintf('#peakZ>%.2f', fig2_sigLine));
    for r = 1:size(statRows, 1)
        fprintf('%-6s %5d %-5s %4d %8.2f %8.2f %12.4f %9d/%d\n', statRows{r, 1}, statRows{r, 2}, statRows{r, 3}, ...
            statRows{r, 4}, statRows{r, 5}, statRows{r, 6}, statRows{r, 7}, statRows{r, 8}, statRows{r, 4});
    end
    if all(ismember({'Young', 'Old'}, grpsPresent))
        fprintf('\nYoung vs Old (two-sided Wilcoxon rank-sum; g = Hedges'' g, Old - Young)\n');
        for pi_ = 1:nP
            for ci = 1:2
                vy = T2.zTA(strcmp(T2.group, 'Young') & T2.pair == pairsPresent(pi_) & strcmp(T2.cond, conds{ci}));
                vo = T2.zTA(strcmp(T2.group, 'Old')   & T2.pair == pairsPresent(pi_) & strcmp(T2.cond, conds{ci}));
                vy = vy(isfinite(vy)); vo = vo(isfinite(vo));
                if numel(vy) >= 2 && numel(vo) >= 2
                    fprintf('  %d-pair %-4s: Young %.2f (n=%d) vs Old %.2f (n=%d), p = %.4f, g = %.2f\n', ...
                        pairsPresent(pi_), conds{ci}, mean(vy), numel(vy), mean(vo), numel(vo), ranksum(vy, vo), hedgesG(vy, vo));
                else
                    fprintf('  %d-pair %-4s: not enough participants (Young n=%d, Old n=%d)\n', ...
                        pairsPresent(pi_), conds{ci}, numel(vy), numel(vo));
                end
            end
        end
    end
    writetable(T2, fullfile(outputDir, 'Fig2CD_summary.csv'));
    save(fullfile(outputDir, 'Fig2CD_results.mat'), 'fig2Res', 'T2', 'statRows');
    fprintf('Fig 2C / 2D and summary saved to %s\n', outputDir);
end

% ####################################################################
% ######################### LOCAL FUNCTIONS ##########################
% ####################################################################
function s = pStars(p)
if isnan(p) || p >= 0.05, s = '';
elseif p < 0.001, s = '***';
elseif p < 0.01,  s = '**';
else,             s = '*';
end
end

function g = hedgesG(x, y)
% (mean(y) - mean(x)) / pooled SD, small-sample corrected
nx = numel(x); ny = numel(y); N = nx + ny;
if nx < 2 || ny < 2, g = NaN; return; end
sp = sqrt(((nx - 1) * var(x) + (ny - 1) * var(y)) / (N - 2));
g = (mean(y) - mean(x)) / sp * (1 - 3 / (4 * N - 9));
end
