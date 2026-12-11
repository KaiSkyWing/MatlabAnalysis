% A12_RTPhase.m
% --------------------------------------------------------------------
% ter Wal et al. (2021, Nat Commun) Fig. 4 (Retrieval) を再現するスクリプト
%   左パネル : 正答試行 (緑) / 誤答試行 (紫) の位相分布の一様分布からの偏差
%              - 誤答  : 全正答試行から作った参照振動に対する位相
%              - 正答  : 自分以外の正答試行から作った参照振動に対する位相 (leave-one-out)
%              - V-test (位相 0 = 振動のピーク の周りの非一様性)
%              - 正答/誤答ラベルのシャッフルによる permutation test (V_correct - V_incorrect)
%   右パネル : 誤答が minIncorrect 試行以上ある参加者について、正答をダウンサンプリング
%              (誤答と同数, nSubsample 回) して求めた V 統計量の対応比較 (paired t-test)
%
% 論文 Methods "RT analysis: phase of response" の手順:
%   1. 正答 RT を Gaussian カーネルで畳み込んで連続トレースを作る
%   2. ピーク周波数を中心とした 1 Hz 幅の 2次 Butterworth バンドパス
%   3. Hilbert 変換で瞬時位相 (0 rad = 振動のピーク)
%   4. 各ボタン押しの時刻の位相を読む
%
% このプロジェクトでの置き換え:
%   - ピーク周波数 : 論文の O-score ピーク周波数の代わりに RT_TFM_v2 の peakf_z
%                    (4-13 Hz の psdz ピーク)
%   - 参加者の選択 : 論文は O-score が有意な参加者のみ → ここでは peak_z > zThresh
%   - カーネル幅   : 論文の σ_freq = f_peak/8 は「1周期の 1/8」と解釈し、
%                    σ = 1000/(8*f_peak) ms とした
% --------------------------------------------------------------------

% ####################################################################
% ###################### 1. SETUP AND INITIALIZATION ###################
% ####################################################################
close all;
clear all;

allsets = [nan, 8, 5, 4, 3, 3, 2, 2];
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/exgfit.m'));
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/exgauss'));
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/functions'));
load('darktones.mat');

% ---- 解析パラメータ ----
condition = 'diff';   % 'diff' = non-successive / 'same' = successive / 'all' = 全試行
niteration = 500;     % RT_TFM_v2 の iteration 回数 (peak_z, peakf_z の算出)
lwin = 50;            % RT_TFM_v2 のカーネル窓幅 [ms]
timewidth = 1:2500;   % RT 軸 [ms] (fs = 1000 Hz)
fs = 1000;
rtCutoff = 2500;      % これ未満の RT のみ使用 [ms]
zThresh = -Inf;      % peak_z がこれを超える参加者のみ解析 (片側 α = 0.05)。全員なら -Inf
minCorrect = 10;      % 正答試行の最低数
nPerm = 500;          % 正答/誤答ラベルシャッフルの回数
minIncorrect = 10;    % 右パネル(ダウンサンプリング)に含める誤答の最低数
nSubsample = 100;     % ダウンサンプリングの繰り返し回数
nBins = 18;           % 位相ヒストグラムのビン数 (20°刻み)

% ---- 描画 ----
fsize = 10;
col_cor = [0.20 0.63 0.35];   % 正答 = 緑
col_inc = [0.55 0.30 0.65];   % 誤答 = 紫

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
    'Individual', 'Group', 'Group');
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
    [~, groupName] = fileparts(groupDir);
    fprintf('Group mode: %d participant folder(s) found in %s\n', numel(participantDirs), groupDir);
else
    selectedDir = uigetdir(defaultMyDatas, 'Select participant folder containing CSV files');
    if isequal(selectedDir, 0)
        error('No directory selected. Aborting.');
    end
    participantDirs = {selectedDir};
    [~, groupName] = fileparts(selectedDir);
end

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

outputDir = uigetdir(baseDir, 'Select directory to save generated graphs');
if isequal(outputDir, 0)
    error('No output directory selected. Aborting.');
end

% 参加者ごとのデータ: Subj{pairIdx}(k) に格納
Subj = cell(1, numel(chosenPairs));
failedRuns = {};

% ####################################################################
% ################ PARTICIPANT LOOP: データ読込と peak 周波数 ###########
% ####################################################################
for pIdx = 1:numel(participantDirs)
dataDir = participantDirs{pIdx};
[~, dataDirName] = fileparts(dataDir);
fprintf('\n===== Participant %d/%d: %s =====\n', pIdx, numel(participantDirs), dataDirName);

for chosen = intersect(chosenPairs, participantPairs{pIdx})
pairIdx = find(chosenPairs == chosen);
try
    wmload = chosen;
    [cues_same, cues_diff, cues_all] = loadCues(dataDir, wmload, allsets(wmload));

    switch condition
        case 'diff', cuesNow = cues_diff;
        case 'same', cuesNow = cues_same;
        case 'all',  cuesNow = cues_all;
        otherwise,   error('condition must be ''diff'', ''same'' or ''all''.');
    end
    valid = cuesNow(:,2) > 0 & cuesNow(:,2) < rtCutoff;
    rtCor = cuesNow(valid & cuesNow(:,1)==1, 2);
    rtInc = cuesNow(valid & cuesNow(:,1)==0, 2);

    if numel(rtCor) < minCorrect
        fprintf('  pair %d: correct trials = %d (< %d). Skipped.\n', wmload, numel(rtCor), minCorrect);
        continue;
    end

    % ピーク周波数 (A1 と同じ RT_TFM_v2)
    [~,~,~,~,~,~,~,~,~,~,~,~,~,~,~,~,peak_z,peakf_z,~] = ...
        RT_TFM_v2(rtCor, niteration, lwin, timewidth, 0);

    fprintf('  pair %d: nCorrect = %d, nIncorrect = %d, peak_z = %.2f, peakf = %.2f Hz', ...
        wmload, numel(rtCor), numel(rtInc), peak_z, peakf_z);
    if ~(peak_z > zThresh)
        fprintf(' -> peak_z <= %.3f, excluded.\n', zThresh);
        continue;
    end
    fprintf(' -> included.\n');

    s = struct('name', dataDirName, 'wmload', wmload, 'rtCor', rtCor(:), 'rtInc', rtInc(:), ...
        'peak_z', peak_z, 'fpeak', peakf_z, 'phCor', [], 'phInc', [], 'Vsub', [nan nan]);
    if isempty(Subj{pairIdx})
        Subj{pairIdx} = s;
    else
        Subj{pairIdx}(end+1) = s;
    end
catch ME
    if ~isGroup, rethrow(ME); end
    warning('Failed for %s, pair %d: %s', dataDirName, chosen, ME.message);
    failedRuns{end+1} = sprintf('%s (pair %d): %s', dataDirName, chosen, ME.message); %#ok<AGROW>
end
end % pair
end % participant

% ####################################################################
% ###################### 位相解析と図 (WM load ごと) ####################
% ####################################################################
for pairIdx = 1:numel(chosenPairs)
    S = Subj{pairIdx};
    wmload = chosenPairs(pairIdx);
    if isempty(S)
        warning('pair %d: no participant passed the inclusion criteria. No figure.', wmload);
        continue;
    end
    nS = numel(S);
    fprintf('\n===== pair %d: phase analysis for %d participant(s) =====\n', wmload, nS);

    % ---- (1) 観測データ: 正答 (LOO) / 誤答 の位相 ----
    for k = 1:nS
        [S(k).phCor, S(k).phInc] = phasesCorInc(S(k).rtCor, S(k).rtInc, S(k).fpeak, timewidth, fs);
    end
    phCorAll = vertcat(S.phCor);
    phIncAll = vertcat(S.phInc);
    [pCor, Vcor] = vtest0(phCorAll);
    [pInc, Vinc] = vtest0(phIncAll);
    VdiffObs = Vcor - Vinc;

    % ---- (2) Permutation test: 正答/誤答ラベルを参加者内でシャッフル ----
    pPerm = nan;
    if ~isempty(phIncAll)
        VdiffShuf = zeros(nPerm, 1);
        for it = 1:nPerm
            pc = cell(nS,1); pi_ = cell(nS,1);
            for k = 1:nS
                rtAll = [S(k).rtCor; S(k).rtInc];
                nC = numel(S(k).rtCor);
                idx = randperm(numel(rtAll));
                [pc{k}, pi_{k}] = phasesCorInc(rtAll(idx(1:nC)), rtAll(idx(nC+1:end)), S(k).fpeak, timewidth, fs);
            end
            [~, vc] = vtest0(vertcat(pc{:}));
            [~, vi] = vtest0(vertcat(pi_{:}));
            VdiffShuf(it) = vc - vi;
        end
        pPerm = (sum(VdiffShuf >= VdiffObs) + 1) / (nPerm + 1);
    end

    % ---- (3) ダウンサンプリング (誤答 >= minIncorrect の参加者) ----
    for k = 1:nS
        nI = numel(S(k).rtInc);
        nC = numel(S(k).rtCor);
        if nI < minIncorrect || nC - nI < minCorrect
            continue;
        end
        vv = zeros(nSubsample, 2);
        for r = 1:nSubsample
            idx = randperm(nC);
            subCor = S(k).rtCor(idx(1:nI));
            refCor = S(k).rtCor(idx(nI+1:end));
            phSub = phaseAt(refCor, subCor, S(k).fpeak, timewidth, fs);
            phI   = phaseAt(refCor, S(k).rtInc, S(k).fpeak, timewidth, fs);
            [~, vv(r,1)] = vtest0(phSub);
            [~, vv(r,2)] = vtest0(phI);
        end
        S(k).Vsub = mean(vv, 1);
    end
    Vsub = vertcat(S.Vsub);
    Vsub = Vsub(~any(isnan(Vsub), 2), :);
    nSub = size(Vsub, 1);
    pPaired = nan; tPaired = nan;
    if nSub >= 2
        [tPaired, pPaired] = pairedT(Vsub(:,1), Vsub(:,2));
    end

    % ---- 結果の表示 ----
    fprintf('  Correct  : V(%d) = %.2f, p = %.4g\n', numel(phCorAll), Vcor, pCor);
    fprintf('  Incorrect: V(%d) = %.2f, p = %.4g\n', numel(phIncAll), Vinc, pInc);
    fprintf('  Permutation (V_cor - V_inc): p = %.4g (%d perms)\n', pPerm, nPerm);
    fprintf('  Down-sampled paired t-test: t(%d) = %.2f, p = %.4g (n = %d)\n', nSub-1, tPaired, pPaired, nSub);

    % ################################################################
    % ############################ FIGURE ############################
    % ################################################################
    figname = sprintf('%s_%dpair_%s_phase', groupName, wmload, condition);
    fig = figure('Name', figname);
    set(fig, 'Position', [100, 100, 1000, 450]);

    % ---------- 左: 位相分布の一様分布からの偏差 ----------
    subplot(1, 3, [1 2]);
    hold on;
    edges = linspace(-pi, pi, nBins + 1);
    ctrs = (edges(1:end-1) + edges(2:end)) / 2;
    devCor = histcounts(phCorAll, edges) - numel(phCorAll) / nBins;
    devInc = histcounts(phIncAll, edges) - numel(phIncAll) / nBins;
    yline(0, 'Color', [0.6 0.6 0.6], 'LineWidth', 1, 'HandleVisibility', 'off');
    % 各被験者の偏差 (薄く表示, 凡例なし)
    for k = 1:nS
        dC = histcounts(S(k).phCor, edges) - numel(S(k).phCor) / nBins;
        plot(ctrs, dC, '-', 'LineWidth', 1, 'Color', [col_cor 0.3], 'HandleVisibility', 'off');
        if ~isempty(S(k).phInc)
            dI = histcounts(S(k).phInc, edges) - numel(S(k).phInc) / nBins;
            plot(ctrs, dI, '-', 'LineWidth', 1, 'Color', [col_inc 0.3], 'HandleVisibility', 'off');
        end
    end
    hC = plot(ctrs, devCor, '-o', 'LineWidth', 2, 'Color', col_cor, 'MarkerFaceColor', col_cor, 'MarkerSize', 4);
    hI = plot(ctrs, devInc, '-o', 'LineWidth', 2, 'Color', col_inc, 'MarkerFaceColor', col_inc, 'MarkerSize', 4);
    ax = gca;
    ax.LineWidth = 2; ax.TickDir = 'out'; ax.FontName = 'arial'; ax.FontSize = fsize*1.4;
    set(ax, 'box', 'off');
    xlim([-pi pi]);
    xticks([-pi -pi/2 0 pi/2 pi]);
    xticklabels({'-\pi', '-\pi/2', '0', '\pi/2', '\pi'});
    xlabel('Phase of response (rad)');
    ylabel('Deviation from uniform (count)');
    legend([hC, hI], {sprintf('Correct (n = %d): %s', numel(phCorAll), starStr(pCor)), ...
                      sprintf('Incorrect (n = %d): %s', numel(phIncAll), starStr(pInc))}, ...
        'Location', 'northeast', 'Box', 'off');
    title(sprintf('Retrieval (%s), %d participant(s)', condition, nS), 'FontWeight', 'normal');

    % ---------- 右: ダウンサンプリング後の V 統計量 ----------
    subplot(1, 3, 3);
    hold on;
    if nSub > 0
        for k = 1:nSub
            plot([1 2], Vsub(k,:), '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 1);
        end
        drawBox(1, Vsub(:,1), col_cor);
        drawBox(2, Vsub(:,2), col_inc);
        scatter(ones(nSub,1), Vsub(:,1), 25, col_cor, 'filled');
        scatter(2*ones(nSub,1), Vsub(:,2), 25, col_inc, 'filled');
        title(sprintf('Down-sampled (n = %d): %s', nSub, starStr(pPaired)), 'FontWeight', 'normal');
    else
        text(1.5, 0, sprintf('No participant with\n>= %d incorrect trials', minIncorrect), ...
            'HorizontalAlignment', 'center');
        title('Down-sampled', 'FontWeight', 'normal');
    end
    ax = gca;
    ax.LineWidth = 2; ax.TickDir = 'out'; ax.FontName = 'arial'; ax.FontSize = fsize*1.4;
    set(ax, 'box', 'off');
    xlim([0.5 2.5]);
    xticks([1 2]);
    xticklabels({'Correct', 'Incorrect'});
    ylabel('V-statistic');

    saveas(fig, fullfile(outputDir, [figname '.png']));

    % ---- 保存 ----
    PhaseResults = struct('wmload', wmload, 'condition', condition, 'subjects', {S}, ...
        'Vcor', Vcor, 'pCor', pCor, 'Vinc', Vinc, 'pInc', pInc, 'pPerm', pPerm, ...
        'Vsub', Vsub, 'tPaired', tPaired, 'pPaired', pPaired, 'zThresh', zThresh);
    save(fullfile(outputDir, [figname '_results.mat']), 'PhaseResults');
end

if ~isempty(failedRuns)
    fprintf('\nThe following runs failed and were skipped:\n');
    fprintf('  - %s\n', failedRuns{:});
end


% ####################################################################
% ########################## LOCAL FUNCTIONS #########################
% ####################################################################
function [cues_same, cues_diff, cues_all] = loadCues(dataDir, wmload, max_sets)
% A1_FreqAnalysis と同じ読み込み・前処理
minRowsColorCheck = 150;  % CSV の行数がこれ以上のときだけ「全色が出たか」をチェック（未満なら全色既出とみなし1試行目から解析）
cues_all = []; cues_same = []; cues_diff = [];
for setn = 1:max_sets
    fl = dir(fullfile(dataDir, ['*_pair' num2str(wmload) '_set' num2str(setn) '.csv']));
    if isempty(fl)
        warning('Set %d file for pair %d not found in %s. Skipping.', setn, wmload, dataDir);
        continue;
    end
    cues = readmatrix(fullfile(dataDir, fl(1).name));
    if size(cues,1) < size(cues,2)
        cues = cues';
    end
    rt_data = cues(:, 2);
    valid_rt = rt_data(~isnan(rt_data) & rt_data > 0);
    if ~isempty(valid_rt) && max(valid_rt) < 5
        cues(:, 2) = cues(:, 2) * 1000;
    end
    if size(cues,1) >= minRowsColorCheck
        ids = unique(cues(~isnan(cues(:,3)), 3));
        if length(ids) > wmload
            ids = ids(1:wmload);
        end
        appeared = false(size(ids));
        completeidx = 0;
        for i = 1:size(cues, 1)
            appeared(ids == cues(i,3)) = true;
            if all(appeared)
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
    cues = cues(completeidx:end, :);
    same_inp = cues(logical([0; cues(2:end,3)==cues(1:end-1,3)]), :);
    diff_inp = cues(logical([1; cues(2:end,3)~=cues(1:end-1,3)]), :);
    cues_all = [cues_all; cues]; %#ok<AGROW>
    cues_same = [cues_same; same_inp]; %#ok<AGROW>
    cues_diff = [cues_diff; diff_inp]; %#ok<AGROW>
end
cues_all = rmmissing(cues_all);
cues_same = rmmissing(cues_same);
cues_diff = rmmissing(cues_diff);
end

function [b, a, K] = refKernels(refRT, fpeak, tAxis, fs)
% 各正答 RT を Gaussian カーネル (σ = 1周期の 1/8) にした行列 K [time x trial]
% と、ピーク周波数 ±0.5 Hz の 2次 Butterworth バンドパス係数
sigma = 1000 / (8 * fpeak);                        % ms
K = exp(-((tAxis(:) - refRT(:)').^2) / (2 * sigma^2));
[b, a] = butter(2, [fpeak - 0.5, fpeak + 0.5] / (fs/2), 'bandpass');
end

function ph = phaseAt(refRT, targetRT, fpeak, tAxis, fs)
% refRT から作った参照振動に対する targetRT の位相 (0 = ピーク)
if isempty(targetRT)
    ph = zeros(0,1);
    return;
end
[b, a, K] = refKernels(refRT, fpeak, tAxis, fs);
trace = filtfilt(b, a, sum(K, 2));
phs = angle(hilbert(trace));
ph = phs(rtIndex(targetRT, tAxis));
ph = ph(:);
end

function [phCor, phInc] = phasesCorInc(rtCor, rtInc, fpeak, tAxis, fs)
% 誤答: 全正答から作った参照振動に対する位相
% 正答: 自分以外の正答から作った参照振動に対する位相 (leave-one-out)
% フィルタは線形なので、全体のフィルタ結果から各試行分を引けば LOO になる
[b, a, K] = refKernels(rtCor, fpeak, tAxis, fs);
Kf = filtfilt(b, a, K);                            % 各列 (試行) をフィルタ
fullTr = sum(Kf, 2);
phFull = angle(hilbert(fullTr));
phInc = phFull(rtIndex(rtInc, tAxis));
phInc = phInc(:);
phLOO = angle(hilbert(fullTr - Kf));                 % 列 i = 試行 i を除いたトレース
idx = rtIndex(rtCor, tAxis);
phCor = phLOO(sub2ind(size(phLOO), idx(:), (1:numel(idx))'));
end

function idx = rtIndex(rt, tAxis)
idx = round(rt(:)) - tAxis(1) + 1;
idx = min(max(idx, 1), numel(tAxis));
end

function [p, V] = vtest0(th)
% V-test (CircStat circ_vtest と同じ): 位相 0 の周りの非一様性
n = numel(th);
if n == 0
    p = nan; V = nan;
    return;
end
V = sum(cos(th));
u = V * sqrt(2 / n);
p = 0.5 * erfc(u / sqrt(2));                       % 1 - normcdf(u)
end

function [t, p] = pairedT(x, y)
% 両側 paired t-test (Statistics Toolbox 不要)
d = x(:) - y(:);
n = numel(d);
t = mean(d) / (std(d) / sqrt(n));
df = n - 1;
p = betainc(df / (df + t^2), df / 2, 0.5);
end

function drawBox(x, v, col)
% 箱 = 25-75%, 線 = 中央値, ひげ = 5-95% (論文 Fig. 4 と同じ)
q = myPrctile(v, [5 25 50 75 95]);
w = 0.18;
plot([x x], [q(1) q(2)], '-', 'Color', col, 'LineWidth', 1.5);
plot([x x], [q(4) q(5)], '-', 'Color', col, 'LineWidth', 1.5);
rectangle('Position', [x - w, q(2), 2*w, max(q(4) - q(2), eps)], 'EdgeColor', col, 'LineWidth', 1.5);
plot([x - w, x + w], [q(3) q(3)], '-', 'Color', col, 'LineWidth', 2);
end

function q = myPrctile(v, pc)
% prctile と同じ線形補間 (Statistics Toolbox 不要)
v = sort(v(:));
n = numel(v);
if n == 1
    q = repmat(v, size(pc));
    return;
end
pos = (pc / 100) * n + 0.5;
pos = min(max(pos, 1), n);
q = interp1(1:n, v, pos);
end

function s = starStr(p)
if isnan(p)
    s = 'n/a';
elseif p <= 0.001
    s = '***';
elseif p <= 0.01
    s = '**';
elseif p <= 0.05
    s = '*';
else
    s = 'n.s.';
end
end
