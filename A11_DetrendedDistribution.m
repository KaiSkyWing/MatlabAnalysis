% A11_DetrendedDistribution.m
% --------------------------------------------------------------------
% ter Wal et al. (2021, Nat Commun) Fig. 2A を再現するスクリプト
%   左パネル : RT strip plot + 正答試行の反応密度 + Trend
%              （A1_FreqAnalysis の "_dist" 図に Trend を追加したもの）
%   右パネル : Detrended correct trials
%              （反応密度 - Trend, x軸 RT, y軸 Detrended resp. dens.）
%
% Trend について:
%   論文では Gamma 分布をフィットしているが、本プロジェクトでは RT_TFM_v2 が
%   帰無分布の生成に ex-Gaussian を使っているため、それと同じフィット
%   (Fitresults{4} = eppdf) を Trend として使う。wavenow と eppdf は
%   同じデータ(rmoutliers 後)・同じ単位(密度 / ms)なので、そのまま引き算できる。
%
% Sine fit (任意):
%   論文 Fig. 2A 右の水色の線に相当。RT_TFM_v2 の peakf_z
%   (4-13 Hz の psdz ピーク周波数) で正弦波を最小二乗フィットして重ねる。
%   不要なら doDrawSine = false にする。
% --------------------------------------------------------------------

% ####################################################################
% ###################### 1. SETUP AND INITIALIZATION ###################
% ####################################################################
close all;
clear all;

allsets = [nan, 8, 5, 4, 3, 3, 2, 2];
trialseach = [nan, 40, 60, 80 100 120 140 160];
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/exgfit.m'));
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/exgauss'));
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/functions'));
load('darktones.mat');

% ---- 解析パラメータ（A1_FreqAnalysis と同じ） ----
niteration = 500;     % RT_TFM_v2 の iteration 回数（Sine fit の周波数推定に必要）
lwin = 50;            % カーネル密度の窓幅 [ms]
timewidth = 1:2500;   % RT 軸 [ms]
plotyn = 0;
rtCutoff = 2500;      % これ未満の RT のみ使用 [ms]
minRowsColorCheck = 150;  % CSV の行数がこれ以上のときだけ「全色が出たか」をチェック（未満なら全色既出とみなし1試行目から解析）

% ---- 描画オプション ----
doDrawSine = true;   % true: 右パネルに peakf_z での正弦波フィット (Sine fit) を描く / false: 描かない
doDrawTrend = true;  % true: 左パネルに Trend (ex-Gaussian fit) を描く / false: 描かない
doSucc = false;       % true: successive (Same) 条件も表示 / false: non-successive のみ表示
fsize = 10;
dkt_nonrecent = 7;    % non-successive (Diff) の色番号
dkt_recent = 1;       % successive (Same) の色番号

% Determine data directory relative to this script so relative paths work
mf = mfilename('fullpath');
if isempty(mf)
    baseDir = fileparts(which(mfilename));
else
    baseDir = fileparts(mf);
end

% ----------------------------------------------------------------
% Choose analysis mode: "Individual" or "Group"
% ----------------------------------------------------------------
modeChoice = questdlg('Select analysis mode', 'Analysis mode', ...
    'Individual', 'Group', 'Individual');
if isempty(modeChoice)
    error('No analysis mode selected. Aborting.');
end
isGroup = strcmp(modeChoice, 'Group');

defaultMyDatas = fullfile(baseDir, 'Datas4');
if ~exist(defaultMyDatas, 'dir')
    defaultMyDatas = baseDir;
end

if isGroup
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
    selectedDir = uigetdir(defaultMyDatas, 'Select participant folder containing CSV files');
    if isequal(selectedDir, 0)
        error('No directory selected. Aborting.');
    end
    participantDirs = {selectedDir};
end

% Discover available pairs for each participant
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
    error('No matching CSV files with pattern "_pairN_setM.csv" found.');
end

pairOptions = arrayfun(@(p) sprintf('pair%d', p), availablePairs, 'UniformOutput', false);
[sel, ok] = listdlg('PromptString', 'Select WM load(s) (pairs) to process', ...
    'SelectionMode', 'multiple', 'ListString', pairOptions, 'ListSize', [240 200]);
if ok == 0
    error('No pairs selected. Aborting.');
end
chosenPairs = availablePairs(sel);

if isGroup
    outputDir = uigetdir(groupDir, 'Select directory to save generated graphs');
    if isequal(outputDir, 0)
        error('No output directory selected. Aborting.');
    end
end
failedRuns = {};

detFigures = {};
detFileNames = {};
Results = struct('participant', {}, 'age', {}, 'wmload', {}, ...
    'rt', {}, 'dens_same', {}, 'trend_same', {}, 'detr_same', {}, 'peakf_same', {}, ...
    'dens_diff', {}, 'trend_diff', {}, 'detr_diff', {}, 'peakf_diff', {});

% ####################################################################
% ################ PARTICIPANT LOOP (1 in Individual mode) ###########
% ####################################################################
for pIdx = 1:numel(participantDirs)
dataDir = participantDirs{pIdx};
pairsToRun = intersect(chosenPairs, participantPairs{pIdx});
[~, dataDirName] = fileparts(dataDir);
currentParticipant = dataDirName;
fprintf('\n===== Participant %d/%d: %s =====\n', pIdx, numel(participantDirs), currentParticipant);
if isempty(pairsToRun)
    warning('No selected pairs available for %s. Skipping.', currentParticipant);
    continue;
end

% Derive age / name from folder name (e.g. '18_Tanaka')
nameParts = regexp(dataDirName, '^([^_]+)_(.+)$', 'tokens', 'once');
if ~isempty(nameParts)
    ageNum = regexp(nameParts{1}, '^\d+', 'match', 'once');
    participantName = nameParts{2};
    if isempty(ageNum), ageNum = 'XX'; end
else
    ageNum = 'XX';
    participantName = dataDirName;
end

for chosen = pairsToRun
nDetBefore = numel(detFigures);
try
    wmload = chosen;
    max_sets = allsets(wmload);

    cues_all = [];
    cues_same = [];
    cues_diff = [];

    % ################################################################
    % ##################### DATA LOADING & CLEANING ##################
    % ################################################################
    for setn = 1:max_sets
        pattern = fullfile(dataDir, ['*' '_pair' num2str(wmload) '_set' num2str(setn) '.csv']);
        fl = dir(pattern);
        if isempty(fl)
            warning('Set %d file for pair %d not found in %s. Skipping.', setn, wmload, dataDir);
            continue;
        end
        cues = readmatrix(fullfile(dataDir, fl(1).name));
        if size(cues,1) < size(cues,2)
            cues = cues';
        end

        % --- AUTOMATIC RT UNIT CONVERSION (s -> ms) ---
        rt_data = cues(:, 2);
        valid_rt = rt_data(~isnan(rt_data) & rt_data > 0);
        if ~isempty(valid_rt) && max(valid_rt) < 5
            cues(:, 2) = cues(:, 2) * 1000;
        end

        if size(cues,1) >= minRowsColorCheck
            % 全ての色が一度出現するまでの試行を除外（A1 と同じ）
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

        cues_all = [cues_all; cues]; %#ok<AGROW>
        cues_same = [cues_same; same_inp]; %#ok<AGROW>
        cues_diff = [cues_diff; diff_inp]; %#ok<AGROW>
    end
    cues_all = rmmissing(cues_all);
    cues_same = rmmissing(cues_same);
    cues_diff = rmmissing(cues_diff);

    cues_all_is_same = logical([0; cues_all(2:end, 3) == cues_all(1:end-1, 3)]);
    cues_all_is_diff = ~cues_all_is_same;

    rtsame_cor = cues_same(cues_same(:,1)==1 & cues_same(:,2)<rtCutoff, 2);
    rtdiff_cor = cues_diff(cues_diff(:,1)==1 & cues_diff(:,2)<rtCutoff, 2);
    rtsame_cor = rtsame_cor(:);
    rtdiff_cor = rtdiff_cor(:);

    % ################################################################
    % ######## RT_TFM_v2: 反応密度 (wavenow) と Trend (eppdf) ##########
    % ################################################################
    [~,~,~,~,~,~,~,~,~,~,~,~,~,wave_same,fit_same,~,~,peakf_same,~] = ...
        RT_TFM_v2(rtsame_cor, niteration, lwin, timewidth, plotyn);
    [~,~,~,~,~,~,~,~,~,~,~,~,~,wave_diff,fit_diff,~,~,peakf_diff,~] = ...
        RT_TFM_v2(rtdiff_cor, niteration, lwin, timewidth, plotyn);

    trend_same = fit_same{4};
    trend_diff = fit_diff{4};
    wave_same  = wave_same(:)';
    wave_diff  = wave_diff(:)';
    trend_same = trend_same(:)';
    trend_diff = trend_diff(:)';
    detr_same  = wave_same - trend_same;   % Detrended response density
    detr_diff  = wave_diff - trend_diff;

    % Sine fit の範囲は RT_TFM_v2 内部と同じく rmoutliers 後のデータ範囲
    rng_same = [min(rmoutliers(rtsame_cor)), max(rmoutliers(rtsame_cor))];
    rng_diff = [min(rmoutliers(rtdiff_cor)), max(rmoutliers(rtdiff_cor))];

    % ################################################################
    % ############################ FIGURE ############################
    % ################################################################
    figname = sprintf('%s_%sy_%dpair_detrend', participantName, ageNum, wmload);
    detFigures{end + 1} = figure('Name', figname); %#ok<AGROW>
    detFileNames{end + 1} = figname; %#ok<AGROW>
    set(gcf, 'Position', [100, 100, 1400, 500]);

    col_same = darktones{dkt_recent};
    col_diff = darktones{dkt_nonrecent};

    % ---------- (A-left) Strip plot + Response density + Trend ----------
    subplot(1,2,1);
    hold on;
    rt_cutoff_filter = cues_all(:, 2) < rtCutoff & cues_all(:, 2) > 0;
    if doSucc
        max_overall_density = max([wave_same, wave_diff, trend_same, trend_diff]);
        nStripRows = 2;   % successive / non-successive の2段
    else
        max_overall_density = max([wave_diff, trend_diff]);
        nStripRows = 1;   % non-successive のみ
    end
    strip_plot_scaling = max_overall_density * 0.25;

    if doSucc
        X_recent = cues_all(cues_all_is_same & rt_cutoff_filter, 2);
        Y_recent = -strip_plot_scaling*0.5 + (rand(size(X_recent)) - 0.5) * (strip_plot_scaling*0.3);
        hRecentStrip = scatter(X_recent, Y_recent, 15, ...
            'MarkerFaceColor', col_same, 'MarkerEdgeColor', col_same, ...
            'MarkerFaceAlpha', 0.3, 'MarkerEdgeAlpha', 0.5);
    end

    X_nonrecent = cues_all(cues_all_is_diff & rt_cutoff_filter, 2);
    Y_nonrecent = -strip_plot_scaling*(nStripRows - 0.5) + (rand(size(X_nonrecent)) - 0.5) * (strip_plot_scaling*0.3);
    hNonrecentStrip = scatter(X_nonrecent, Y_nonrecent, 15, ...
        'MarkerFaceColor', col_diff, 'MarkerEdgeColor', col_diff, ...
        'MarkerFaceAlpha', 0.3, 'MarkerEdgeAlpha', 0.5);

    area(timewidth, wave_diff, 'FaceColor', col_diff, 'FaceAlpha', 0.4, ...
        'LineWidth', 2, 'EdgeColor', col_diff);
    if doSucc
        area(timewidth, wave_same, 'LineStyle', ':', 'FaceColor', col_same, 'FaceAlpha', 0.1, ...
            'LineWidth', 2, 'EdgeColor', col_same, 'EdgeAlpha', 0.5);
    end

    % Trend (ex-Gaussian fit)
    if doDrawTrend
        hTrendDiff = plot(timewidth, trend_diff, '-',  'LineWidth', 2, 'Color', [0.5 0.5 0.5]);
        if doSucc
            hTrendSame = plot(timewidth, trend_same, '--', 'LineWidth', 2, 'Color', [0.3 0.3 0.3]);
        end
    end

    ax = gca;
    ax.LineWidth = 2; ax.TickDir = 'out'; ax.FontName = 'arial'; ax.FontSize = fsize*1.5;
    ylim([strip_plot_scaling * -(nStripRows + 0.5), max_overall_density * 1.1]);
    xlim([0 max(timewidth)]);
    density_tick_max = ceil(max_overall_density * 100) / 100;
    y_ticks_pos = linspace(0, density_tick_max, 3);
    set(ax, 'YTick', y_ticks_pos, 'YTickLabel', arrayfun(@(x) sprintf('%.2f', x), y_ticks_pos, 'UniformOutput', false));
    set(ax, 'box', 'off');
    xlabel('RT [ms]');
    ylabel('Response density');
    if doDrawTrend
        title('Correct trials + Trend', 'FontWeight', 'normal');
    else
        title('Correct trials', 'FontWeight', 'normal');
    end
    legH1 = hNonrecentStrip;
    legS1 = {'non-successive'};
    if doSucc
        legH1 = [hRecentStrip, legH1];
        legS1 = [{'successive'}, legS1];
    end
    if doDrawTrend
        if doSucc
            legH1 = [legH1, hTrendSame];
            legS1 = [legS1, {'Trend (successive)'}];
        end
        legH1 = [legH1, hTrendDiff];
        legS1 = [legS1, {'Trend (non-successive)'}];
    end
    legend(legH1, legS1, 'Location', 'northeast', 'Box', 'off');

    % ---------- (A-right) Detrended correct trials ----------
    subplot(1,2,2);
    hold on;
    yline(0, 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
    hDetDiff = plot(timewidth, detr_diff, '-',  'LineWidth', 2, 'Color', col_diff);
    legH = hDetDiff;
    legS = {'non-successive'};
    if doSucc
        hDetSame = plot(timewidth, detr_same, '--', 'LineWidth', 2, 'Color', col_same);
        legH = [hDetSame, legH];
        legS = [{'successive'}, legS];
    end

    if doDrawSine
        sinSame = [];
        if doSucc
            [sinSame, tSame] = fitSineFixedFreq(timewidth, detr_same, peakf_same, rng_same);
        end
        [sinDiff, tDiff] = fitSineFixedFreq(timewidth, detr_diff, peakf_diff, rng_diff);
        if ~isempty(sinSame)
            hSinSame = plot(tSame, sinSame, ':', 'LineWidth', 1.5, 'Color', [0.35 0.7 0.9]);
            legH(end+1) = hSinSame; legS{end+1} = sprintf('Sine fit succ. (%.1f Hz)', peakf_same);
        end
        if ~isempty(sinDiff)
            hSinDiff = plot(tDiff, sinDiff, '-', 'LineWidth', 1.5, 'Color', [1 0 0]);
            legH(end+1) = hSinDiff; legS{end+1} = sprintf('Sine fit non-succ. (%.1f Hz)', peakf_diff);
        end
    end

    ax = gca;
    ax.LineWidth = 2; ax.TickDir = 'out'; ax.FontName = 'arial'; ax.FontSize = fsize*1.5;
    set(ax, 'box', 'off');
    xlim([0 max(timewidth)]);
    ylim padded;
    xlabel('RT [ms]');
    ylabel('Detrended resp. dens.');
    title('Detrended correct trials', 'FontWeight', 'normal');
    legend(legH, legS, 'Location', 'northeast', 'Box', 'off');

    sgtitle(sprintf('%s (%s y), WM load %d', participantName, ageNum, wmload), 'Interpreter', 'none');

    % ---- 結果を保存用に格納 ----
    Results(end+1) = struct('participant', participantName, 'age', ageNum, 'wmload', wmload, ...
        'rt', timewidth, 'dens_same', wave_same, 'trend_same', trend_same, 'detr_same', detr_same, 'peakf_same', peakf_same, ...
        'dens_diff', wave_diff, 'trend_diff', trend_diff, 'detr_diff', detr_diff, 'peakf_diff', peakf_diff); %#ok<AGROW>

catch ME
    if ~isGroup
        rethrow(ME);
    end
    warning('Analysis failed for %s, pair %d: %s', currentParticipant, chosen, ME.message);
    failedRuns{end + 1} = sprintf('%s (pair %d): %s', currentParticipant, chosen, ME.message); %#ok<AGROW>
    for k = nDetBefore + 1:numel(detFigures)
        if isgraphics(detFigures{k}), close(detFigures{k}); end
    end
    detFigures = detFigures(1:nDetBefore);
    detFileNames = detFileNames(1:nDetBefore);
end
end % pair loop

% Group mode: save this participant's figures, then close them
if isGroup
    for k = 1:numel(detFigures)
        saveas(detFigures{k}, fullfile(outputDir, [detFileNames{k} '.png']));
        close(detFigures{k});
    end
    detFigures = {};
    detFileNames = {};
end
end % participant loop

% ####################################################################
% ############################## SAVE ################################
% ####################################################################
if isGroup
    save(fullfile(outputDir, 'A11_DetrendedDistribution_results.mat'), 'Results');
    fprintf('\n===== Group analysis finished: %d participant(s), saved to %s =====\n', numel(participantDirs), outputDir);
    if ~isempty(failedRuns)
        fprintf('The following runs failed and were skipped:\n');
        fprintf('  - %s\n', failedRuns{:});
    end
else
    outputDir = uigetdir(baseDir, 'Select directory to save generated graphs');
    if isequal(outputDir, 0)
        error('No output directory selected. Graphs were not saved.');
    end
    for k = 1:numel(detFigures)
        saveas(detFigures{k}, fullfile(outputDir, [detFileNames{k} '.png']));
    end
    save(fullfile(outputDir, sprintf('%s_%sy_detrend_results.mat', participantName, ageNum)), 'Results');
end


% ####################################################################
% ########################## LOCAL FUNCTION ##########################
% ####################################################################
function [yfit, tfit] = fitSineFixedFreq(t_ms, y, freqHz, rngMs)
% 周波数 freqHz を固定した正弦波 a*sin + b*cos + c を最小二乗でフィット
% （論文 Fig. 2A の "Sine fit" に相当）。フィット範囲は rngMs = [min max] (ms)。
yfit = []; tfit = [];
if isempty(freqHz) || any(isnan(freqHz)) || isempty(rngMs) || any(isnan(rngMs))
    return;
end
t_ms = t_ms(:); y = y(:);
mask = t_ms >= rngMs(1) & t_ms <= rngMs(2) & ~isnan(y);
if sum(mask) < 10
    return;
end
ts = t_ms(mask) / 1000;  % ms -> s
X = [sin(2*pi*freqHz*ts), cos(2*pi*freqHz*ts), ones(size(ts))];
beta = X \ y(mask);
tfit = t_ms(mask)';
yfit = (X * beta)';
end
