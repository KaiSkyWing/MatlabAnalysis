%% A14_Discussion.m  (v2: Exp1 / Exp2 に分けて若年群と高齢群を比較)
% ------------------------------------------------------------------------
% 考察 (Discussion) 用に、若年群 (Young) と高齢群 (Old) を 2 つの実験ごとに比較する。
%
%   Exp1: memory load (覚える数 = 3, 4, 5 pair) による違い   … A1_FreqAnalysis と同じ処理
%         - 全被験者を検定する (リズムの有無で選ばない)
%         - pair3, pair4, pair5 のファイルをすべて持つ参加者 = Exp1
%   Exp2: 5 pair で試行数を増やした実験での学習過程の違い  … A8_LearningCurve_Acurracy_IndividualAll と同じ処理
%         - 5-pair の non-successive 正答 RT のリズムが有意 (peak z > sigThreshold) な被験者のみ
%         - pair5 だけを持ち、1 セットの行数が exp2MinRowsPerSet 以上の参加者 = Exp2
%
% 図は A14_Discussion/Exp1, A14_Discussion/Exp2 に保存し、表と要約を Command Window に出す。
%
% ---- Exp1 の内容 ----
%   [1-1] 成績: median RT, 正答率 (HR)   (論文 Fig. 1b, c)            x successive / non-successive
%   [1-2] RT 分布の周波数パワー (psdz)    (論文 Fig. 2c)
%   [1-3] 行動 theta-alpha value (z)      (論文 Fig. 2d; 0 より大きいかを片側 signrank)
%   [1-4] リズムの特徴: peak 周波数, peak z, 有意な人の割合
%   [1-5] ex-Gaussian (mu, sigma, tau; non-successive 正答 RT < rtCutoffExg)
%   統計: 各 load での Young vs Old (Wilcoxon 順位和 + Hedges' g)、群内の load 効果 (Friedman)、
%         load 3 -> 5 の変化量の群間比較 (交互作用の代わり)
%
% ---- Exp2 の内容 (有意な被験者のみ) ----
%   [2-1] 有意な人数の群間比較 (Fisher)、成績と ex-Gaussian の群間比較
%   [2-2] 学習曲線: RT, 正答率, V-value の試行進行に伴う変化   (論文 Fig. 3b, c)
%   [2-3] 早期 30 試行 vs 後期 30 試行 (各セットの最初 / 最後の 10 試行): RT と V-value (論文 Fig. 3d, e, f)
%         位相の基準波の作り方を 3 通り:
%           self  : 全正答試行で基準波 (論文の主解析; 循環性あり)
%           excl60: 早期・後期の 60 試行を除いて基準波を作り直す (論文の追加解析; 循環性なし)
%                   基準波を作り直したあとも有意な人だけを使う (論文: 17 -> 14 人)
%           LOO   : その 1 試行だけを除いた基準波 (循環性なし; 試行数の減りが最小)
%   [2-4] 正答 vs 誤答の位相 (論文 Fig. 4): 誤答と同数の正答をランダムに抜き出し、残りの正答で基準波を作る
%   [2-5] 各セット前半 vs 後半の正答率, RT, ex-Gaussian
%
% データ処理は A1 / A8 と同じ:
%   列1 = 正誤, 列2 = RT [ms], 列3 = 色; warm-up (全色が出るまで) を除く; successive = 前の試行と同じ色;
%   リズム解析は 0 < RT < 2500 ms の正答試行, RT_TFM_v2 (lwin = 50 ms, 500 iterations);
%   位相 = peak +/- 0.5 Hz の 2 次 Butterworth + Hilbert (位相 0 = 行動リズムのピーク)
%
% 統計は論文と同じノンパラメトリック検定 (Statistics and Machine Learning Toolbox が必要):
%   signrank (群内), ranksum (群間), friedman (load), fishertest (人数の割合), V-test (位相, ローカル関数)
%   人数が少ないので、群間比較は「探索的」な参考値として扱うこと。
% ------------------------------------------------------------------------

close all; clear; clc;

%% ===== 0. Settings =====================================================
% ---- 読み込むフォルダ (このスクリプトのフォルダからの相対パス, または絶対パス) ----
%   参加者が Exp1 / Exp2 のどちらかは、ファイルの構成から自動で判定する。
%   例: Exp1 の高齢者も入れるなら {'ValidYoung', 'ValidOld', 'Datas1', 'Datas2', 'Datas3'} のように足す
%       (同じフォルダ名の参加者は最初の 1 人だけ使う。名前の表記ゆれによる重複は警告を出す)
dataFolders         = {'DatasYoung', 'DatasOld'};
excludeParticipants = {};       % 除外したい参加者フォルダ名, 例: {'20_YUKA OIKAWa copy'}
oldAgeThreshold     = 65;       % フォルダ名の先頭の年齢がこれ以上なら Old

% ---- 共通 ----
reactionTimeColumn = 2;
minRowsColorCheck  = 150;       % A1 / A8 と同じ warm-up ルール
allsets            = [nan, 8, 5, 4, 3, 3, 2, 2];   % pair 数ごとのセット数 (A1 と同じ)
rtMin              = 0;         % RT > rtMin
rtCutoffRhythm     = 2500;      % リズム / 位相解析に使う RT の上限 [ms] (A1 / A8 と同じ)
rtCutoffExg        = 10000;     % ex-Gaussian (wide) に使う RT の上限 [ms]
niteration         = 500;       % RT_TFM_v2
lwin               = 50;        % RT_TFM_v2 のカーネル幅 [ms]
timewidth          = 1:2500;
fs                 = 1000;
minRTforTFM        = 30;        % RT_TFM_v2 に必要な最低試行数
sigThreshold       = 1.645;      % peak z の有意ライン (論文と同じ)
useOriginalExgfit  = false;     % true: exgfit.m (fmincon) / false: 同じ尤度を fminsearch で
rng(1);

% ---- Exp1 ----
exp1Loads          = [3 4 5];

% ---- Exp2 ----
exp2Load           = 5;
exp2Sets           = 3;
exp2MinRowsPerSet  = 120;       % pair5 の 1 セットの行数がこれ以上なら「試行数を増やした実験」= Exp2
nEarlyLate         = 10;        % 各セットの最初 / 最後の 10 試行 -> 30 試行
minIncorrect       = 10;        % 正答 vs 誤答の解析に必要な誤答数 (論文と同じ)
learnWin           = 10;        % 学習曲線の V-value / RT を計算する移動窓 (A8 と同じ 10 試行)
nLearnPts          = 100;       % 学習曲線を何点に正規化するか (A8 と同じ)
nBins              = 12;        % 位相ヒストグラム (30 deg)

% ---- フォルダ ----
mf = mfilename('fullpath');
if isempty(mf), baseDir = pwd; else, baseDir = fileparts(mf); end
rootDir = fileparts(baseDir);
addpath(genpath(fullfile(rootDir, 'exgfit.m')));
addpath(genpath(fullfile(rootDir, 'exgauss')));
addpath(genpath(fullfile(rootDir, 'functions')));
if ~exist('signrank', 'file')
    error('Statistics and Machine Learning Toolbox (signrank, ranksum, friedman, fishertest) is required.');
end

groupLabels = {'Young', 'Old'};
groupColors = {[0.12 0.47 0.71], [0.85 0.33 0.10]};
condColors  = struct('suc', [0.75 0.10 0.10], 'non', [0.10 0.35 0.75]);   % 論文: successive = 赤, non-successive = 青
condLabels  = struct('suc', 'Successive', 'non', 'Non-successive');

outRoot = fullfile(baseDir, 'A14_Discussion');
outE1 = fullfile(outRoot, 'Exp1'); outE2 = fullfile(outRoot, 'Exp2');
if ~isfolder(outE1), mkdir(outE1); end
if ~isfolder(outE2), mkdir(outE2); end
sepLine = repmat('=', 1, 104);

%% ===== 1. Participant list and experiment assignment ===================
plist = struct('name', {}, 'path', {}, 'age', {}, 'group', {}, 'exp', {}, 'pairs', {}, 'rows5', {});
fprintf('=== A14_Discussion: participant list ===\n');
for d = 1:numel(dataFolders)
    fd = dataFolders{d};
    if ~isfolder(fd), fd = fullfile(baseDir, dataFolders{d}); end
    if ~isfolder(fd)
        fprintf('  [WARNING] folder not found: %s\n', dataFolders{d});
        continue;
    end
    ent = dir(fd);
    ent = ent([ent.isdir] & ~startsWith({ent.name}, '.'));
    for k = 1:numel(ent)
        nm = ent(k).name;
        if any(strcmp(nm, excludeParticipants))
            fprintf('  [excluded by setting] %s\n', nm); continue;
        end
        if any(strcmp(nm, {plist.name}))
            fprintf('  [skip] %s in %s: same folder name already loaded\n', nm, dataFolders{d}); continue;
        end
        tok = regexp(nm, '^(\d+)', 'tokens', 'once');
        if isempty(tok)
            fprintf('  [skip] %s: age not found in folder name\n', nm); continue;
        end
        age = str2double(tok{1});
        pdir = fullfile(fd, nm);
        [pairs, rows5] = listPairs(pdir, exp2Load);
        if isempty(pairs), continue; end
        if all(ismember(exp1Loads, pairs))
            ex = 'Exp1';
        elseif ismember(exp2Load, pairs) && ~any(ismember(setdiff(exp1Loads, exp2Load), pairs)) ...
                && rows5 >= exp2MinRowsPerSet
            ex = 'Exp2';
        else
            fprintf('  [skip] %s: pairs %s, pair%d rows %d -> neither Exp1 nor Exp2\n', nm, mat2str(pairs), exp2Load, rows5);
            continue;
        end
        grp = groupLabels{1 + (age >= oldAgeThreshold)};
        plist(end+1) = struct('name', nm, 'path', pdir, 'age', age, 'group', grp, 'exp', ex, ...
            'pairs', pairs, 'rows5', rows5); %#ok<SAGROW>
    end
end
fprintf('\n%-6s %-6s %-28s %4s  %-12s %s\n', 'Exp', 'Group', 'Name', 'Age', 'Pairs', 'pair5 rows/set');
for ex = {'Exp1', 'Exp2'}
    for g = 1:2
        idx = find(strcmp({plist.exp}, ex{1}) & strcmp({plist.group}, groupLabels{g}));
        for k = idx
            fprintf('%-6s %-6s %-28s %4d  %-12s %d\n', ex{1}, groupLabels{g}, shortName(plist(k).name, 28), ...
                plist(k).age, mat2str(plist(k).pairs), plist(k).rows5);
        end
    end
end
for ex = {'Exp1', 'Exp2'}
    nY = sum(strcmp({plist.exp}, ex{1}) & strcmp({plist.group}, 'Young'));
    nO = sum(strcmp({plist.exp}, ex{1}) & strcmp({plist.group}, 'Old'));
    fprintf('%s: Young n = %d, Old n = %d\n', ex{1}, nY, nO);
    if nY == 0 || nO == 0
        fprintf(['  [WARNING] %s has no %s participants -> group comparisons are skipped.\n' ...
                 '            Add the folders that hold them to dataFolders.\n'], ex{1}, groupLabels{1 + (nO == 0)});
    end
end
% 同じ人が 2 回入っていないか (名前の文字を並べ替えて比較)
for ex = {'Exp1', 'Exp2'}
    idx = find(strcmp({plist.exp}, ex{1}));
    keys = cellfun(@nameKey, {plist(idx).name}, 'UniformOutput', false);
    [uk, ~, ic] = unique(keys);
    for u = 1:numel(uk)
        if sum(ic == u) > 1
            fprintf('  [WARNING] %s: possible duplicate participant: %s\n', ex{1}, strjoin({plist(idx(ic == u)).name}, '  /  '));
        end
    end
end
fprintf('  (If these are the same person, add one of them to excludeParticipants.)\n\n');

%% #######################################################################
%% ===== 2. EXPERIMENT 1: memory load 3 / 4 / 5 (all participants) =======
%% #######################################################################
fprintf('%s\n EXPERIMENT 1: memory load (pairs %s), all participants\n%s\n', sepLine, mat2str(exp1Loads), sepLine);
idxE1 = find(strcmp({plist.exp}, 'Exp1'));
E1 = struct('group', {}, 'name', {}, 'age', {}, 'load', {}, 'cond', {}, 'nTrials', {}, 'HR', {}, ...
    'nRT', {}, 'medRT', {}, 'meanRT', {}, 'zTA', {}, 'peakZ', {}, 'peakF', {}, 'isSig', {}, ...
    'muW', {}, 'sigW', {}, 'tauW', {});
E1psd = {}; fAx = [];
condNames = {'suc', 'non'};
for p = idxE1
    fprintf('--- [Exp1] %s (%s, %d y) ---\n', plist(p).name, plist(p).group, plist(p).age);
    for L = exp1Loads
        sets = loadSets(plist(p).path, L, allsets(L), reactionTimeColumn, minRowsColorCheck);
        if all(cellfun(@isempty, sets))
            fprintf('    pair%d: no usable data\n', L); continue;
        end
        trials = struct('suc', [], 'non', []);
        for s = 1:numel(sets)
            X = sets{s};
            if isempty(X), continue; end
            isSuc = [false; X(2:end, 3) == X(1:end-1, 3)];
            trials.suc = [trials.suc; X(isSuc, :)];
            trials.non = [trials.non; X(~isSuc, :)];
        end
        for c = 1:2
            X = trials.(condNames{c});
            r = struct('group', plist(p).group, 'name', plist(p).name, 'age', plist(p).age, 'load', L, ...
                'cond', condNames{c}, 'nTrials', size(X, 1), 'HR', NaN, 'nRT', 0, 'medRT', NaN, 'meanRT', NaN, ...
                'zTA', NaN, 'peakZ', NaN, 'peakF', NaN, 'isSig', NaN, 'muW', NaN, 'sigW', NaN, 'tauW', NaN);
            psdz = [];
            if ~isempty(X)
                isC = X(:, 1) == 1; rt = X(:, 2);
                r.HR = 100 * mean(isC);
                rt25 = rt(isC & rt > rtMin & rt < rtCutoffRhythm);
                r.nRT = numel(rt25); r.medRT = median(rt25); r.meanRT = mean(rt25);
                if numel(rt25) >= minRTforTFM
                    try
                        [~,~,~,~,fNow,~,~,~,~,~,~,~,psdz,~,~,zTA,pz,pf] = RT_TFM_v2(rt25, niteration, lwin, timewidth, 0);
                        r.zTA = zTA; r.peakZ = pz; r.peakF = pf; r.isSig = double(pz > sigThreshold);
                        if isempty(fAx), fAx = fNow(:); end
                    catch ME
                        psdz = [];
                        fprintf('    [ERROR] RT_TFM_v2 pair%d %s: %s\n', L, condNames{c}, ME.message);
                    end
                end
                if strcmp(condNames{c}, 'non')
                    rtW = rt(isC & rt > rtMin & rt < rtCutoffExg);
                    [r.muW, r.sigW, r.tauW] = fitExg(rtW, useOriginalExgfit);
                end
            end
            E1(end+1) = r; %#ok<SAGROW>
            E1psd{end+1} = psdz(:); %#ok<SAGROW>
        end
        k1 = numel(E1);
        fprintf('    pair%d: HR suc/non = %.1f/%.1f %%, medRT = %.0f/%.0f ms, theta-alpha z = %.2f/%.2f, peak z (non) = %.2f at %.2f Hz\n', ...
            L, E1(k1-1).HR, E1(k1).HR, E1(k1-1).medRT, E1(k1).medRT, E1(k1-1).zTA, E1(k1).zTA, E1(k1).peakZ, E1(k1).peakF);
    end
end

if isempty(E1)
    fprintf('No Exp1 participants. Exp1 is skipped.\n');
    T1 = table();
else
    T1 = struct2table(E1);
    gMask1 = @(g, L, c) strcmp(T1.group, g) & T1.load == L & strcmp(T1.cond, c);

    % ---------------- statistics ----------------
    fprintf('\n%s\n EXP1 STATISTICS   (Young vs Old: two-sided Wilcoxon rank-sum, g = Hedges'' g [Old - Young])\n%s\n', sepLine, sepLine);
    e1Meas = {'HR', 'Hit rate (%)', {'suc', 'non'};
              'medRT', 'Median RT (ms)', {'suc', 'non'};
              'zTA', 'Behav. theta-alpha value', {'suc', 'non'};
              'peakZ', 'Peak z (4-13 Hz)', {'non'};
              'peakF', 'Peak frequency (Hz)', {'non'};
              'muW', 'ex-G mu (ms)', {'non'};
              'sigW', 'ex-G sigma (ms)', {'non'};
              'tauW', 'ex-G tau (ms)', {'non'}};
    fprintf('%-26s %-4s %4s | %-20s | %-20s | %8s %6s\n', 'Measure', 'cond', 'load', 'Young mean (SD) n', 'Old mean (SD) n', 'p', 'g');
    S1 = struct();
    for m = 1:size(e1Meas, 1)
        f = e1Meas{m, 1};
        for c = e1Meas{m, 3}
            for L = exp1Loads
                y = T1.(f)(gMask1('Young', L, c{1})); o = T1.(f)(gMask1('Old', L, c{1}));
                y = y(isfinite(y)); o = o(isfinite(o));
                pp = rsTest(y, o);
                fprintf('%-26s %-4s %4d | %-20s | %-20s | %8s %6.2f\n', e1Meas{m, 2}, c{1}, L, ...
                    msdn(y), msdn(o), fmtP(pp), hedgesG(y, o));
                S1.(f).(c{1}).(sprintf('L%d', L)) = struct('young', y, 'old', o, 'p', pp, 'g', hedgesG(y, o));
            end
        end
    end

    fprintf('\nBehavioral theta-alpha value > 0 (one-tailed signrank, as in the paper Fig. 2d)\n');
    for g = 1:2
        for c = condNames
            str = '';
            for L = exp1Loads
                v = T1.zTA(gMask1(groupLabels{g}, L, c{1})); v = v(isfinite(v));
                str = [str, sprintf('  %d-pair: %5.2f (n=%d) p=%s', L, mean(v), numel(v), fmtP(sr1(v)))]; %#ok<AGROW>
            end
            fprintf('  %-5s %-4s:%s\n', groupLabels{g}, c{1}, str);
        end
    end

    fprintf('\nNumber of participants with significant rhythm (non-successive, peak z > %.2f); Fisher exact Young vs Old\n', sigThreshold);
    for L = exp1Loads
        sy = T1.isSig(gMask1('Young', L, 'non')); so = T1.isSig(gMask1('Old', L, 'non'));
        sy = sy(~isnan(sy)); so = so(~isnan(so));
        fprintf('  %d-pair: Young %d/%d, Old %d/%d, p = %s\n', L, sum(sy), numel(sy), sum(so), numel(so), ...
            fmtP(fisherP(sum(sy), numel(sy), sum(so), numel(so))));
    end

    fprintf('\nEffect of load within group (Friedman across %s; participants with all loads) and change %d -> %d pair\n', ...
        mat2str(exp1Loads), exp1Loads(1), exp1Loads(end));
    fprintf('%-26s %-4s | %-34s | %-34s | %-10s\n', 'Measure', 'cond', 'Young: Friedman p, (Lmax-Lmin) p', 'Old: Friedman p, (Lmax-Lmin) p', 'Y vs O diff');
    for m = 1:size(e1Meas, 1)
        f = e1Meas{m, 1};
        for c = e1Meas{m, 3}
            str = cell(1, 2); dd = cell(1, 2);
            for g = 1:2
                M = loadMatrix(T1, f, groupLabels{g}, c{1}, exp1Loads);
                pF = NaN;
                if size(M, 1) >= 2, pF = friedman(M, 1, 'off'); end
                if isempty(M), dd{g} = []; else, dd{g} = M(:, end) - M(:, 1); end
                str{g} = sprintf('n=%2d  p=%-7s  d=%7.2f p=%-6s', size(M, 1), fmtP(pF), mean(dd{g}), fmtP(sr2(dd{g})));
            end
            fprintf('%-26s %-4s | %-34s | %-34s | %-10s\n', e1Meas{m, 2}, c{1}, str{1}, str{2}, fmtP(rsTest(dd{1}, dd{2})));
        end
    end

    % ---------------- figures ----------------
    fprintf('\nSaving Exp1 figures to %s\n', outE1);
    % Fig1: performance (論文 Fig. 1b, c)
    fig = figure('Name', 'E1 Fig1 Performance', 'Color', 'w', 'Position', [40 80 1000 400]);
    loadBarPanel(subplot(1, 2, 1), T1, 'medRT', {'suc', 'non'}, exp1Loads, groupLabels, groupColors, condLabels, 'Median RT (ms)');
    loadBarPanel(subplot(1, 2, 2), T1, 'HR', {'suc', 'non'}, exp1Loads, groupLabels, groupColors, condLabels, 'Hit rate (%)');
    sgtitle(fig, 'Exp1: performance by memory load (bar = mean, error bar = SEM, dots = individuals)');
    saveas(fig, fullfile(outE1, 'E1_Fig1_Performance.png'));

    % Fig2: frequency power (論文 Fig. 2c)
    fig = figure('Name', 'E1 Fig2 Frequency power', 'Color', 'w', 'Position', [60 80 330 * numel(exp1Loads) + 80, 620]);
    for g = 1:2
        for li = 1:numel(exp1Loads)
            ax = subplot(2, numel(exp1Loads), (g - 1) * numel(exp1Loads) + li); hold(ax, 'on');
            sel = find(gMask1(groupLabels{g}, exp1Loads(li), 'non'))';
            sel = sel(cellfun(@numel, E1psd(sel)) == numel(fAx));
            psdPanel(ax, fAx, E1psd(sel), groupColors{g});
            title(ax, sprintf('%s, %d-pair, non-successive (n = %d)', groupLabels{g}, exp1Loads(li), numel(sel)), ...
                'FontWeight', 'normal', 'FontSize', 10);
        end
    end
    sgtitle(fig, 'Exp1: frequency power of RT distributions');
    saveas(fig, fullfile(outE1, 'E1_Fig2_FrequencyPower.png'));

    % Fig3: theta-alpha value (論文 Fig. 2d)
    fig = figure('Name', 'E1 Fig3 Theta-alpha value', 'Color', 'w', 'Position', [80 100 760 440]);
    thetaAlphaPanel(axes(fig), T1, exp1Loads, groupLabels, groupColors, condLabels);
    saveas(fig, fullfile(outE1, 'E1_Fig3_ThetaAlphaValue.png'));

    % Fig4: rhythm features (non-successive)
    fig = figure('Name', 'E1 Fig4 Rhythm', 'Color', 'w', 'Position', [100 120 1300 380]);
    loadBarPanel(subplot(1, 3, 1), T1, 'peakF', {'non'}, exp1Loads, groupLabels, groupColors, condLabels, 'Peak frequency (Hz)');
    ax = subplot(1, 3, 2);
    loadBarPanel(ax, T1, 'peakZ', {'non'}, exp1Loads, groupLabels, groupColors, condLabels, 'Peak z (4-13 Hz)');
    yline(ax, sigThreshold, '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    ax = subplot(1, 3, 3); hold(ax, 'on');
    pct = nan(numel(exp1Loads), 2);
    for li = 1:numel(exp1Loads)
        for g = 1:2
            v = T1.isSig(gMask1(groupLabels{g}, exp1Loads(li), 'non')); v = v(~isnan(v));
            if ~isempty(v), pct(li, g) = 100 * mean(v); end
        end
    end
    hb = bar(ax, exp1Loads, pct, 'grouped');
    for g = 1:2, hb(g).FaceColor = groupColors{g}; end
    legend(ax, groupLabels, 'Box', 'off', 'Location', 'northwest');
    xlabel(ax, '#pair'); ylabel(ax, sprintf('%% participants with peak z > %.2f', sigThreshold)); ylim(ax, [0 100]);
    styleAx(ax);
    sgtitle(fig, 'Exp1: behavioral rhythm of non-successive correct RTs');
    saveas(fig, fullfile(outE1, 'E1_Fig4_Rhythm.png'));

    % Fig5: ex-Gaussian (non-successive)
    fig = figure('Name', 'E1 Fig5 ex-Gaussian', 'Color', 'w', 'Position', [120 140 1300 380]);
    exl = {'muW', '\mu (ms)'; 'sigW', '\sigma (ms)'; 'tauW', '\tau (ms)'};
    for m = 1:3
        loadBarPanel(subplot(1, 3, m), T1, exl{m, 1}, {'non'}, exp1Loads, groupLabels, groupColors, condLabels, exl{m, 2});
    end
    sgtitle(fig, sprintf('Exp1: ex-Gaussian of non-successive correct RT < %d ms', rtCutoffExg));
    saveas(fig, fullfile(outE1, 'E1_Fig5_exGaussian.png'));

    writetable(T1, fullfile(outE1, 'E1_table.csv'));
end

%% #######################################################################
%% ===== 3. EXPERIMENT 2: learning (5 pair), significant participants ====
%% #######################################################################
fprintf('\n%s\n EXPERIMENT 2: learning (pair%d), participants with significant rhythm (peak z > %.2f)\n%s\n', ...
    sepLine, exp2Load, sigThreshold, sepLine);
idxE2 = find(strcmp({plist.exp}, 'Exp2'));
Rall = emptyResult(); Rall(1) = [];
Ph = struct('selfE', {}, 'selfL', {}, 'exE', {}, 'exL', {}, 'looE', {}, 'looL', {}, 'ciCor', {}, 'ciInc', {});
LC = struct('rt', {}, 'acc', {}, 'v', {});
psd2 = {};

for p = idxE2
    fprintf('--- [Exp2] %s (%s, %d y) ---\n', plist(p).name, plist(p).group, plist(p).age);
    [sets, nRows] = loadSets(plist(p).path, exp2Load, exp2Sets, reactionTimeColumn, minRowsColorCheck);
    if all(cellfun(@isempty, sets))
        fprintf('    no usable data. skipped.\n'); continue;
    end
    R = emptyResult();
    R.group = plist(p).group; R.name = plist(p).name; R.age = plist(p).age;
    R.rowsPerSet = mean(nRows, 'omitnan');

    % ---- trial selection ----
    corSwAll = []; incSw25 = [];
    cor25 = cell(1, exp2Sets);
    accH = {[], []}; rtH = {[], []};
    accCurves = [];
    allT = vertcat(sets{:});
    for s = 1:exp2Sets
        X = sets{s};
        if isempty(X), continue; end
        nR = size(X, 1); rt = X(:, 2);
        isSw = [true; X(2:end, 3) ~= X(1:end-1, 3)];
        isC  = X(:, 1) == 1;
        okRT = rt > rtMin;
        h1   = (1:nR)' <= floor(nR / 2);
        corSw = isSw & isC & okRT;
        corSwAll = [corSwAll; rt(corSw)]; %#ok<AGROW>
        cor25{s} = rt(corSw & rt < rtCutoffRhythm);
        incSw25  = [incSw25; rt(isSw & ~isC & okRT & rt < rtCutoffRhythm)]; %#ok<AGROW>
        accH{1} = [accH{1}; isC(h1)];  %#ok<AGROW>
        accH{2} = [accH{2}; isC(~h1)]; %#ok<AGROW>
        rtH{1}  = [rtH{1}; rt(corSw &  h1 & rt < rtCutoffExg)]; %#ok<AGROW>
        rtH{2}  = [rtH{2}; rt(corSw & ~h1 & rt < rtCutoffExg)]; %#ok<AGROW>
        accCurves = [accCurves, progressCurve(double(isC), nLearnPts)]; %#ok<AGROW>  % A8 と同じく全試行の正誤
    end
    all25   = vertcat(cor25{:});
    corWide = corSwAll(corSwAll < rtCutoffExg);

    % ---- accuracy, RT, ex-Gaussian ----
    R.nTrials     = size(allT, 1);
    R.acc         = 100 * mean(allT(:, 1) == 1);
    R.nCor25      = numel(all25);
    R.nInc25      = numel(incSw25);
    R.pctOver2500 = 100 * mean(corSwAll >= rtCutoffRhythm);
    R.meanRTwide  = mean(corWide);
    R.medRTwide   = median(corWide);
    R.meanRT2500  = mean(all25);
    [R.muW,  R.sigW,  R.tauW ] = fitExg(corWide, useOriginalExgfit);
    [R.mu25, R.sig25, R.tau25] = fitExg(all25,   useOriginalExgfit);
    R.accH1 = 100 * mean(accH{1});  R.accH2 = 100 * mean(accH{2});
    R.meanRTH1 = mean(rtH{1});      R.meanRTH2 = mean(rtH{2});
    [R.muH1, R.sigH1, R.tauH1] = fitExg(rtH{1}, useOriginalExgfit);
    [R.muH2, R.sigH2, R.tauH2] = fitExg(rtH{2}, useOriginalExgfit);

    ph = struct('selfE', [], 'selfL', [], 'exE', [], 'exL', [], 'looE', [], 'looL', [], 'ciCor', [], 'ciInc', []);
    lc = struct('rt', nan(nLearnPts, 1), 'acc', mean(accCurves, 2), 'v', nan(nLearnPts, 1));
    psdNow = [];

    if numel(all25) < minRTforTFM
        fprintf('    fewer than %d correct RTs < %d ms: rhythm skipped (not included)\n', minRTforTFM, rtCutoffRhythm);
    else
        % ---- rhythm (main; decides inclusion) ----
        try
            [~,~,~,~,fNow,~,~,~,~,~,~,~,psdNow,wavenow,~,zTA,peak_z,peakf_z] = RT_TFM_v2(all25, niteration, lwin, timewidth, 0);
        catch ME
            fprintf('    [ERROR] RT_TFM_v2: %s -> not included\n', ME.message);
            zTA = NaN; peak_z = NaN; peakf_z = NaN; psdNow = []; fNow = [];
        end
        if isempty(fAx) && ~isempty(fNow), fAx = fNow(:); end
        R.zTA = zTA; R.peakZ = peak_z; R.peakF = peakf_z;
        R.isSig  = double(peak_z > sigThreshold);
        if isnan(peak_z), R.isSig = NaN; end
        R.cycles = R.meanRT2500 * peakf_z / 1000;
        fprintf('    acc = %.1f %%, mean RT (wide) = %.0f ms | peak z = %.2f at %.2f Hz -> %s\n', R.acc, R.meanRTwide, ...
            peak_z, peakf_z, ternary(R.isSig == 1, 'SIGNIFICANT (included)', 'n.s. (not included)'));

        if R.isSig == 1
            [b, a] = butter(2, [peakf_z - 0.5, peakf_z + 0.5] / (fs/2), 'bandpass');
            angSelf = angle(hilbert(filtfilt(b, a, wavenow(:))));
            rtv = all25(:);
            nT  = numel(rtv);
            idx = clampIdx(rtv, numel(timewidth));
            phSelf = angSelf(idx);

            % ---- LOO: その試行のカーネルだけを引いた基準波で位相を読む ----
            [~, isOut] = rmoutliers(rtv);          % RT_TFM_v2 と同じ外れ値除去
            inl = double(~isOut(:)');
            tt  = timewidth(:);
            K   = double(tt > (rtv' - lwin/2) & tt < (rtv' + lwin/2 - 1));   % KernelDensity (win = 0) と同じ箱型
            Kf  = filtfilt(b, a, K);
            fullTr = sum(Kf .* inl, 2);
            chk = max(abs(angle(exp(1i * (angle(hilbert(fullTr)) - angSelf)))));
            if chk > 0.05
                fprintf('    [check] self-phase reconstruction differs by %.3f rad (expected ~0)\n', chk);
            end
            angLOO = angle(hilbert(fullTr - Kf .* inl));
            phLOO  = angLOO(sub2ind(size(angLOO), idx, (1:nT)'));

            % ---- early / late (各セットの正答 switch 試行の最初 / 最後の 10; A8 と同じ) ----
            setN = []; wIdx = [];
            for s = 1:exp2Sets
                ns = numel(cor25{s});
                setN = [setN; ns * ones(ns, 1)]; %#ok<AGROW>
                wIdx = [wIdx; (1:ns)'];          %#ok<AGROW>
            end
            elig  = setN >= 2 * nEarlyLate;
            early = elig & wIdx <= nEarlyLate;
            late  = elig & wIdx >  setN - nEarlyLate;
            ph.selfE = phSelf(early); ph.selfL = phSelf(late);
            ph.looE  = phLOO(early);  ph.looL  = phLOO(late);
            R.rtE = mean(rtv(early)); R.rtL = mean(rtv(late));

            % ---- excl60: 早期・後期の試行を除いた RT で基準波を作り直す (論文の追加解析) ----
            rtKeep = rtv(~(early | late));
            if any(early) && numel(rtKeep) >= minRTforTFM
                try
                    [~,~,~,~,~,~,~,~,~,~,~,~,~,waveX,~,~,pzX,pfX] = RT_TFM_v2(rtKeep, niteration, lwin, timewidth, 0);
                    R.ex_peakZ = pzX; R.ex_isSig = double(pzX > sigThreshold);
                    [bx, ax_] = butter(2, [pfX - 0.5, pfX + 0.5] / (fs/2), 'bandpass');
                    angX = angle(hilbert(filtfilt(bx, ax_, waveX(:))));
                    ph.exE = angX(clampIdx(rtv(early), numel(timewidth)));
                    ph.exL = angX(clampIdx(rtv(late),  numel(timewidth)));
                catch ME
                    fprintf('    [ERROR] excl60 RT_TFM_v2: %s\n', ME.message);
                end
            end

            % ---- 正答 vs 誤答 (論文 Fig. 4): 誤答と同数の正答を抜き出し、残りの正答で基準波 ----
            nInc = numel(incSw25);
            if nInc >= minIncorrect && nT - nInc >= minRTforTFM
                pick = randperm(nT, nInc);
                rest = setdiff(1:nT, pick);
                try
                    [~,~,~,~,~,~,~,~,~,~,~,~,~,waveC,~,~,pzC,pfC] = RT_TFM_v2(rtv(rest), niteration, lwin, timewidth, 0);
                    R.ci_peakZ = pzC;
                    [bc, ac] = butter(2, [pfC - 0.5, pfC + 0.5] / (fs/2), 'bandpass');
                    angC = angle(hilbert(filtfilt(bc, ac, waveC(:))));
                    ph.ciCor = angC(clampIdx(rtv(pick), numel(timewidth)));
                    ph.ciInc = angC(clampIdx(incSw25, numel(timewidth)));
                catch ME
                    fprintf('    [ERROR] correct/incorrect RT_TFM_v2: %s\n', ME.message);
                end
            end

            % ---- V-values (V = sum(cos(phase)) = CircStat circ_vtest の V) ----
            R.vSelfE = vSum(ph.selfE); R.vSelfL = vSum(ph.selfL);
            R.vLooE  = vSum(ph.looE);  R.vLooL  = vSum(ph.looL);
            R.vExE   = vSum(ph.exE);   R.vExL   = vSum(ph.exL);
            R.vCor   = vSum(ph.ciCor); R.vInc   = vSum(ph.ciInc);
            R.nEarly = numel(ph.selfE); R.nLate = numel(ph.selfL);

            % ---- 学習曲線 (A8 と同じ: 10 試行の移動窓で V と平均 RT, セットごとに 100 点へ正規化して平均) ----
            vC = []; rC = [];
            for s = 1:exp2Sets
                r_s = cor25{s};
                if numel(r_s) < learnWin, continue; end
                nW = numel(r_s) - learnWin + 1;
                vw = zeros(nW, 1); rw = zeros(nW, 1);
                for w = 1:nW
                    rr = r_s(w:w + learnWin - 1);
                    vw(w) = sum(cos(angSelf(clampIdx(rr, numel(timewidth)))));
                    rw(w) = mean(rr);
                end
                vC = [vC, resampleCurve(vw, nLearnPts)]; %#ok<AGROW>
                rC = [rC, resampleCurve(rw, nLearnPts)]; %#ok<AGROW>
            end
            if ~isempty(vC), lc.v = mean(vC, 2); lc.rt = mean(rC, 2); end

            fprintf(['    early/late (n = %d/%d): RT %.0f -> %.0f ms | V self %.2f -> %.2f | V excl60 %.2f -> %.2f ' ...
                '(peak z %.2f) | V LOO %.2f -> %.2f\n'], R.nEarly, R.nLate, R.rtE, R.rtL, R.vSelfE, R.vSelfL, ...
                R.vExE, R.vExL, R.ex_peakZ, R.vLooE, R.vLooL);
            fprintf('    correct vs incorrect (n = %d each): V %.2f vs %.2f\n', numel(ph.ciCor), R.vCor, R.vInc);
        end
    end
    Rall(end+1) = R;     %#ok<SAGROW>
    Ph(end+1)   = ph;    %#ok<SAGROW>
    LC(end+1)   = lc;    %#ok<SAGROW>
    psd2{end+1} = psdNow(:); %#ok<SAGROW>
end

if isempty(Rall)
    fprintf('No Exp2 participants. Exp2 is skipped.\n');
    T2 = table(); G = struct(); W = struct(); pooled = struct();
else
    T2all = struct2table(Rall);
    sigAll = T2all.isSig == 1;
    T2 = T2all(sigAll, :);
    PhS = Ph(sigAll); LCS = LC(sigAll); psdS = psd2(sigAll);
    isY = strcmp(T2.group, 'Young'); isO = strcmp(T2.group, 'Old');
    gMask = {isY, isO};

    % ---------------- inclusion ----------------
    fprintf('\n%s\n EXP2 INCLUSION (non-successive correct RT, peak z > %.2f)\n%s\n', sepLine, sigThreshold, sepLine);
    for g = 1:2
        m = strcmp(T2all.group, groupLabels{g});
        fprintf('  %-5s: %d / %d significant   (n.s.: %s)\n', groupLabels{g}, sum(sigAll & m), sum(m & ~isnan(T2all.peakZ)), ...
            strjoin(cellfun(@(n) shortName(n, 22), T2all.name(m & ~sigAll), 'UniformOutput', false), ', '));
    end
    mY = strcmp(T2all.group, 'Young') & ~isnan(T2all.peakZ); mO = strcmp(T2all.group, 'Old') & ~isnan(T2all.peakZ);
    fprintf('  Fisher exact (proportion significant, Young vs Old): p = %s\n', ...
        fmtP(fisherP(sum(sigAll & mY), sum(mY), sum(sigAll & mO), sum(mO))));
    fprintf('  excl60 analysis keeps those still significant after removing early/late trials: Young %d, Old %d\n', ...
        sum(T2.ex_isSig(isY) == 1), sum(T2.ex_isSig(isO) == 1));
    fprintf('  correct vs incorrect analysis needs >= %d incorrect trials: Young %d, Old %d\n', minIncorrect, ...
        sum(~isnan(T2.vInc(isY))), sum(~isnan(T2.vInc(isO))));

    % ---------------- per-participant table ----------------
    fprintf('\n%-5s %-22s %3s %5s %6s %6s | %5s %5s %5s | %5s %5s %5s | %6s %6s %6s %6s\n', 'Grp', 'Name', 'Age', 'Acc%', ...
        'RTms', '>2.5s%', 'muW', 'sigW', 'tauW', 'f_Hz', 'pk_z', 'cyc', 'VselfE', 'VselfL', 'VexE', 'VexL');
    for k = 1:height(T2)
        fprintf('%-5s %-22s %3d %5.1f %6.0f %6.1f | %5.0f %5.0f %5.0f | %5.2f %5.2f %5.2f | %6.2f %6.2f %6.2f %6.2f\n', ...
            T2.group{k}, shortName(T2.name{k}, 22), T2.age(k), T2.acc(k), T2.meanRTwide(k), T2.pctOver2500(k), ...
            T2.muW(k), T2.sigW(k), T2.tauW(k), T2.peakF(k), T2.peakZ(k), T2.cycles(k), ...
            T2.vSelfE(k), T2.vSelfL(k), T2.vExE(k), T2.vExL(k));
    end

    % ---------------- group comparison ----------------
    fprintf('\n%s\n EXP2 GROUP COMPARISON (significant only; Young n = %d, Old n = %d)  two-sided rank-sum, g = Hedges'' g (Old - Young)\n%s\n', ...
        sepLine, sum(isY), sum(isO), sepLine);
    cmpList = {
        'acc',         'Accuracy (%)';
        'meanRTwide',  'Mean correct RT, wide (ms)';
        'medRTwide',   'Median correct RT, wide (ms)';
        'pctOver2500', 'Correct RTs >= 2500 ms (%)';
        'muW',         'ex-G mu, wide (ms)';
        'sigW',        'ex-G sigma, wide (ms)';
        'tauW',        'ex-G tau, wide (ms)';
        'mu25',        'ex-G mu, <2500 (ms)';
        'sig25',       'ex-G sigma, <2500 (ms)';
        'tau25',       'ex-G tau, <2500 (ms)';
        'zTA',         'Behav. theta-alpha value';
        'peakF',       'Peak frequency (Hz)';
        'peakZ',       'Peak z';
        'cycles',      'Cycles per RT (RT<2500 x f)'};
    fprintf('%-30s %-20s %-20s %9s %6s %7s\n', 'Measure', 'Young mean (SD) n', 'Old mean (SD) n', 'diff', 'g', 'p');
    G = struct();
    for m = 1:size(cmpList, 1)
        f = cmpList{m, 1};
        y = T2.(f)(isY); o = T2.(f)(isO); y = y(isfinite(y)); o = o(isfinite(o));
        pp = rsTest(y, o); gg = hedgesG(y, o);
        G.(f) = struct('young', mean(y), 'old', mean(o), 'g', gg, 'p', pp);
        fprintf('%-30s %-20s %-20s %9.2f %6.2f %7s\n', cmpList{m, 2}, msdn(y), msdn(o), mean(o) - mean(y), gg, fmtP(pp));
    end

    % ---------------- within group change ----------------
    fprintf('\n%s\n EXP2 WITHIN-GROUP CHANGE (1st -> 2nd)  p = signrank;  Inter.p = rank-sum of (2nd - 1st), Young vs Old\n%s\n', sepLine, sepLine);
    pairList = {
        'rtE',      'rtL',      'RT (ms), early vs late 30',           'all sig';
        'vSelfE',   'vSelfL',   'V-value self, early vs late',         'all sig';
        'vExE',     'vExL',     'V-value excl60, early vs late',       'excl60 sig';
        'vLooE',    'vLooL',    'V-value LOO, early vs late',          'all sig';
        'vCor',     'vInc',     'V-value correct vs incorrect',        '>= 10 incorrect';
        'accH1',    'accH2',    'Accuracy (%), 1st vs 2nd half',       'all sig';
        'meanRTH1', 'meanRTH2', 'Mean RT (ms), 1st vs 2nd half',       'all sig';
        'muH1',     'muH2',     'ex-G mu (ms), 1st vs 2nd half',       'all sig';
        'sigH1',    'sigH2',    'ex-G sigma (ms), 1st vs 2nd half',    'all sig';
        'tauH1',    'tauH2',    'ex-G tau (ms), 1st vs 2nd half',      'all sig'};
    fprintf('%-34s | %-32s | %-32s | %7s\n', 'Measure', 'Young: 1st -> 2nd  (p) n', 'Old: 1st -> 2nd  (p) n', 'Inter.p');
    W = struct();
    for m = 1:size(pairList, 1)
        f1 = pairList{m, 1}; f2 = pairList{m, 2};
        useM = true(height(T2), 1);
        if strcmp(f1, 'vExE'), useM = T2.ex_isSig == 1; end
        str = cell(1, 2); dif = cell(1, 2);
        for g = 1:2
            a = T2.(f1)(gMask{g} & useM); b = T2.(f2)(gMask{g} & useM);
            ok = isfinite(a) & isfinite(b); a = a(ok); b = b(ok);
            pp = sr2(b - a);
            str{g} = sprintf('%8.2f -> %8.2f (%s) %d', mean(a), mean(b), fmtP(pp), numel(a));
            dif{g} = b - a;
            W.(f1).(groupLabels{g}) = struct('first', mean(a), 'second', mean(b), 'p', pp, 'n', numel(a));
        end
        W.(f1).pInteraction = rsTest(dif{1}, dif{2});
        fprintf('%-34s | %-32s | %-32s | %7s\n', pairList{m, 3}, str{1}, str{2}, fmtP(W.(f1).pInteraction));
    end
    fprintf('\nV-value > 0 (one-tailed signrank; as in the paper Fig. 3e, 4a)\n');
    vList = {'vSelfE', 'vSelfL', 'vExE', 'vExL', 'vLooE', 'vLooL', 'vCor', 'vInc'};
    for g = 1:2
        str = '';
        for m = 1:numel(vList)
            useM = true(height(T2), 1);
            if startsWith(vList{m}, 'vEx'), useM = T2.ex_isSig == 1; end
            v = T2.(vList{m})(gMask{g} & useM); v = v(isfinite(v));
            str = [str, sprintf(' %s %s |', vList{m}, fmtP(sr1(v)))]; %#ok<AGROW>
        end
        fprintf('  %-5s:%s\n', groupLabels{g}, str);
    end

    % ---------------- pooled V-tests ----------------
    fprintf('\n%s\n EXP2 POOLED PHASE (all trials of a group together)  V-test against phase 0 (as in the paper Fig. 3f, 4b)\n%s\n', sepLine, sepLine);
    fprintf('%-6s %-26s %6s %8s %7s %7s %9s %9s\n', 'Group', 'Trials', 'n', 'V', 'meancos', 'R', 'meanDeg', 'p');
    pooled = struct();
    phFields = {'selfE', 'Early 30 (self)'; 'selfL', 'Late 30 (self)'; 'exE', 'Early 30 (excl60)'; ...
                'exL', 'Late 30 (excl60)'; 'looE', 'Early 30 (LOO)'; 'looL', 'Late 30 (LOO)'; ...
                'ciCor', 'Correct (extracted)'; 'ciInc', 'Incorrect'};
    for g = 1:2
        for q = 1:size(phFields, 1)
            use = gMask{g};
            if startsWith(phFields{q, 1}, 'ex'), use = use & T2.ex_isSig == 1; end
            th = vertcat(PhS(use).(phFields{q, 1}));
            c = circStats(th);
            pooled.(groupLabels{g}).(phFields{q, 1}) = c;
            fprintf('%-6s %-26s %6d %8.2f %7.2f %7.2f %9.1f %9s\n', groupLabels{g}, phFields{q, 2}, ...
                c.n, c.V, c.meanCos, c.R, rad2deg(c.mPhase), fmtP(c.p));
        end
    end

    % ---------------- figures ----------------
    fprintf('\nSaving Exp2 figures to %s\n', outE2);
    % Fig1: inclusion, performance, ex-Gaussian
    fig = figure('Name', 'E2 Fig1 Inclusion RT exGaussian', 'Color', 'w', 'Position', [40 60 1550 680]);
    ax = subplot(2, 4, 1); hold(ax, 'on');
    for g = 1:2
        m = strcmp(T2all.group, groupLabels{g}) & ~isnan(T2all.peakZ);
        v = T2all.peakZ(m); s = sigAll(m);
        jit = (rand(size(v)) - 0.5) * 0.3;
        scatter(ax, g + jit(s),  v(s),  45, 'Marker', 'o', 'MarkerFaceColor', groupColors{g}, 'MarkerEdgeColor', 'k');
        scatter(ax, g + jit(~s), v(~s), 45, 'Marker', 'o', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', groupColors{g}, 'LineWidth', 1.2);
        text(ax, g, max(T2all.peakZ) + 0.4, sprintf('%d/%d', sum(s), numel(s)), 'HorizontalAlignment', 'center');
    end
    yline(ax, sigThreshold, '--', 'Color', [0.4 0.4 0.4]);
    xlim(ax, [0.3 2.7]); xticks(ax, [1 2]); xticklabels(ax, groupLabels); ylabel(ax, 'Peak z (filled = included)');
    title(ax, 'Inclusion (all Exp2 participants)', 'FontWeight', 'normal', 'FontSize', 10); styleAx(ax);
    f1 = {'acc', 'Accuracy (%)'; 'meanRTwide', 'Mean correct RT (ms)'; 'pctOver2500', 'Correct RT \geq 2500 ms (%)'; ...
          'muW', '\mu (ms)'; 'sigW', '\sigma (ms)'; 'tauW', '\tau (ms)'};
    for m = 1:size(f1, 1)
        dotPanel(subplot(2, 4, 1 + m), T2, f1{m, 1}, gMask, groupLabels, groupColors, f1{m, 2});
    end
    ax = subplot(2, 4, 8); hold(ax, 'on');
    xx = 0:10:5000;
    for g = 1:2
        if ~any(gMask{g}), continue; end
        pdfG = exp(exgLogPdf(xx, mean(T2.muW(gMask{g}), 'omitnan'), mean(T2.sigW(gMask{g}), 'omitnan'), mean(T2.tauW(gMask{g}), 'omitnan')));
        plot(ax, xx, pdfG * 1000, 'LineWidth', 2.5, 'Color', groupColors{g}, 'DisplayName', groupLabels{g});
    end
    xline(ax, rtCutoffRhythm, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
    xlabel(ax, 'RT (ms)'); ylabel(ax, 'Density (per s)'); legend(ax, 'Box', 'off');
    title(ax, 'ex-G with group mean \mu, \sigma, \tau', 'FontWeight', 'normal', 'FontSize', 10); styleAx(ax);
    sgtitle(fig, sprintf('Exp2 (significant participants): performance and ex-Gaussian (correct RT < %d ms)', rtCutoffExg));
    saveas(fig, fullfile(outE2, 'E2_Fig1_Inclusion_RT_exGaussian.png'));

    % Fig2: learning curves (論文 Fig. 3b, c)
    fig = figure('Name', 'E2 Fig2 Learning curves', 'Color', 'w', 'Position', [60 80 1400 380]);
    lcF = {'rt', 'Mean RT (ms), 10-trial window'; 'acc', 'Accuracy (all trials)'; 'v', 'V-value (self), 10-trial window'};
    xp = linspace(0, 100, nLearnPts)';
    for m = 1:3
        ax = subplot(1, 3, m); hold(ax, 'on');
        for g = 1:2
            if ~any(gMask{g}), continue; end
            M = [LCS(gMask{g}).(lcF{m, 1})];
            mu_ = mean(M, 2, 'omitnan'); se = std(M, 0, 2, 'omitnan') ./ sqrt(sum(~isnan(M), 2));
            fill(ax, [xp; flipud(xp)], [mu_ - se; flipud(mu_ + se)], groupColors{g}, 'FaceAlpha', 0.2, ...
                'EdgeColor', 'none', 'HandleVisibility', 'off');
            plot(ax, xp, mu_, 'LineWidth', 2.5, 'Color', groupColors{g}, 'DisplayName', sprintf('%s (n = %d)', groupLabels{g}, size(M, 2)));
        end
        if m == 3, yline(ax, 0, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off'); end
        xlabel(ax, 'Progress within set (%)'); ylabel(ax, lcF{m, 2}); legend(ax, 'Box', 'off', 'Location', 'best'); styleAx(ax);
    end
    sgtitle(fig, 'Exp2: learning curves (mean \pm SEM across participants; each set normalized to 100 points, then averaged)');
    saveas(fig, fullfile(outE2, 'E2_Fig2_LearningCurves.png'));

    % Fig3: early vs late (論文 Fig. 3d, e)
    fig = figure('Name', 'E2 Fig3 Early vs late', 'Color', 'w', 'Position', [80 100 1500 400]);
    el = {'rtE', 'rtL', 'Mean RT (ms)', 'RT', true(height(T2), 1);
          'vSelfE', 'vSelfL', 'V-value', 'Self (paper main)', true(height(T2), 1);
          'vExE', 'vExL', 'V-value', 'Excl. 60 trials (paper control)', T2.ex_isSig == 1;
          'vLooE', 'vLooL', 'V-value', 'Leave-one-out', true(height(T2), 1)};
    for m = 1:4
        ax = subplot(1, 4, m);
        gm = {gMask{1} & el{m, 5}, gMask{2} & el{m, 5}};
        pairedPanel(ax, T2, el{m, 1}, el{m, 2}, gm, groupLabels, groupColors, {'Early 30', 'Late 30'}, el{m, 3}, m == 1);
        if m > 1, yline(ax, 0, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off'); end
        title(ax, el{m, 4}, 'FontWeight', 'normal');
    end
    sgtitle(fig, 'Exp2: first vs last 10 non-successive correct trials of each set (30 trials)');
    saveas(fig, fullfile(outE2, 'E2_Fig3_EarlyLate.png'));

    % Fig4: pooled polar histograms (論文 Fig. 3f)
    fig = figure('Name', 'E2 Fig4 Phase polar', 'Color', 'w', 'Position', [100 60 1300 680]);
    binEdges = linspace(-pi, pi, nBins + 1);
    pf = {'selfE', 'Early (self)'; 'selfL', 'Late (self)'; 'exE', 'Early (excl60)'; 'exL', 'Late (excl60)'};
    for g = 1:2
        for q = 1:4
            pax = subplot(2, 4, (g - 1) * 4 + q, polaraxes);
            use = gMask{g};
            if startsWith(pf{q, 1}, 'ex'), use = use & T2.ex_isSig == 1; end
            th = vertcat(PhS(use).(pf{q, 1}));
            if isempty(th), title(pax, sprintf('%s, %s: no data', groupLabels{g}, pf{q, 2})); continue; end
            polarPanel(pax, th, binEdges, groupColors{g}, sprintf('%s, %s', groupLabels{g}, pf{q, 2}));
        end
    end
    sgtitle(fig, 'Exp2: phase of reactions (pooled across participants), 0 = peak of behavioral rhythm');
    saveas(fig, fullfile(outE2, 'E2_Fig4_PhasePolar.png'));

    % Fig5: correct vs incorrect (論文 Fig. 4)
    fig = figure('Name', 'E2 Fig5 Correct vs incorrect', 'Color', 'w', 'Position', [120 80 1300 680]);
    for g = 1:2
        for q = 1:2
            pax = subplot(2, 3, (g - 1) * 3 + q, polaraxes);
            fld = {'ciCor', 'ciInc'}; lab = {'Correct (extracted)', 'Incorrect'};
            th = vertcat(PhS(gMask{g}).(fld{q}));
            if isempty(th), title(pax, sprintf('%s, %s: no data', groupLabels{g}, lab{q})); continue; end
            polarPanel(pax, th, binEdges, groupColors{g} * (1 - 0.4 * (q - 1)), sprintf('%s, %s', groupLabels{g}, lab{q}));
        end
    end
    ax = subplot(2, 3, [3 6]);
    pairedPanel(ax, T2, 'vCor', 'vInc', gMask, groupLabels, groupColors, {'Correct', 'Incorrect'}, 'V-value', true);
    yline(ax, 0, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    title(ax, sprintf('Per participant (>= %d incorrect)', minIncorrect), 'FontWeight', 'normal');
    sgtitle(fig, 'Exp2: correct vs incorrect reactions (reference rhythm from the remaining correct trials)');
    saveas(fig, fullfile(outE2, 'E2_Fig5_CorrectIncorrect.png'));

    % Fig6: 1st vs 2nd half
    fig = figure('Name', 'E2 Fig6 First vs second half', 'Color', 'w', 'Position', [140 100 1550 360]);
    hl = {'accH1', 'accH2', 'Accuracy (%)'; 'meanRTH1', 'meanRTH2', 'Mean correct RT (ms)'; ...
          'muH1', 'muH2', '\mu (ms)'; 'sigH1', 'sigH2', '\sigma (ms)'; 'tauH1', 'tauH2', '\tau (ms)'};
    for m = 1:5
        pairedPanel(subplot(1, 5, m), T2, hl{m, 1}, hl{m, 2}, gMask, groupLabels, groupColors, {'1st half', '2nd half'}, hl{m, 3}, m == 1);
    end
    sgtitle(fig, sprintf('Exp2: 1st vs 2nd half of each set, ex-Gaussian on correct RT < %d ms', rtCutoffExg));
    saveas(fig, fullfile(outE2, 'E2_Fig6_FirstSecondHalf.png'));

    % Fig7: rhythm
    fig = figure('Name', 'E2 Fig7 Rhythm', 'Color', 'w', 'Position', [160 120 1500 380]);
    rl = {'zTA', 'Behav. theta-alpha value'; 'peakF', 'Peak frequency (Hz)'; 'peakZ', 'Peak z'; 'cycles', 'Cycles per RT'};
    for m = 1:4
        dotPanel(subplot(1, 5, m), T2, rl{m, 1}, gMask, groupLabels, groupColors, rl{m, 2});
    end
    ax = subplot(1, 5, 5); hold(ax, 'on'); hMean = gobjects(1, 2);
    patch(ax, [4 13 13 4], [-10 -10 10 10], [0.92 0.92 0.92], 'EdgeColor', 'none', 'HandleVisibility', 'off');
    yline(ax, 0, 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    for g = 1:2
        sel = find(gMask{g})';
        sel = sel(cellfun(@numel, psdS(sel)) == numel(fAx));
        if isempty(sel), continue; end
        Z = [psdS{sel}];
        % 個人 (群の色を薄く) -> 群平均 (太線) の順に描く
        for s_ = 1:size(Z, 2)
            plot(ax, fAx, Z(:, s_), '-', 'Color', [groupColors{g} 0.35], 'LineWidth', 0.9, 'HandleVisibility', 'off');
        end
        hMean(g) = plot(ax, fAx, mean(Z, 2), 'LineWidth', 2.5, 'Color', groupColors{g}, ...
            'DisplayName', sprintf('%s (n = %d)', groupLabels{g}, numel(sel))); %#ok<SAGROW>
    end
    set(ax, 'XScale', 'log'); xlim(ax, [3 20]); ylim(ax, [-3 6]); xticks(ax, [4 8 16]);
    xlabel(ax, 'Frequency [Hz]'); ylabel(ax, 'Z amp. [a.u.]'); legend(ax, 'Box', 'off'); styleAx(ax);
    title(ax, 'thin: individuals, thick: group mean', 'FontWeight', 'normal', 'FontSize', 10);
    sgtitle(fig, sprintf('Exp2: behavioral rhythm of non-successive correct RTs < %d ms (significant participants)', rtCutoffRhythm));
    saveas(fig, fullfile(outE2, 'E2_Fig7_Rhythm.png'));

    writetable(T2all, fullfile(outE2, 'E2_table_all.csv'));
end

%% ===== 4. Save ==========================================================
save(fullfile(outRoot, 'A14_Discussion_results.mat'), 'plist', 'T1', 'T2', 'G', 'W', 'pooled', 'sigThreshold');
if exist('T2all', 'var'), save(fullfile(outRoot, 'A14_Discussion_results.mat'), 'T2all', 'PhS', 'LCS', '-append'); end

%% ===== 5. Short summary to share ========================================
fprintf('\n%s\n SUMMARY TO SHARE (copy from here)\n%s\n', sepLine, sepLine);
if ~isempty(T1)
    fprintf('[Exp1] memory load, all participants: Young n = %d, Old n = %d\n', ...
        numel(unique(T1.name(strcmp(T1.group, 'Young')))), numel(unique(T1.name(strcmp(T1.group, 'Old')))));
    for L = exp1Loads
        for c = condNames
            y = T1.zTA(gMask1('Young', L, c{1})); o = T1.zTA(gMask1('Old', L, c{1}));
            y = y(isfinite(y)); o = o(isfinite(o));
            fprintf('  %d-pair %-4s theta-alpha z: Young %5.2f (>0 p %s) | Old %5.2f (>0 p %s) | Y vs O p %s\n', L, c{1}, ...
                mean(y), fmtP(sr1(y)), mean(o), fmtP(sr1(o)), fmtP(rsTest(y, o)));
        end
    end
end
if ~isempty(T2)
    fprintf('[Exp2] learning, significant only: Young %d/%d, Old %d/%d\n', sum(isY), sum(mY), sum(isO), sum(mO));
    for f = {'acc', 'meanRTwide', 'muW', 'sigW', 'tauW', 'peakF', 'peakZ'}
        fprintf('  %-12s Young %8.2f | Old %8.2f | g = %5.2f | p = %s\n', f{1}, G.(f{1}).young, G.(f{1}).old, G.(f{1}).g, fmtP(G.(f{1}).p));
    end
    for m = 1:size(pairList, 1)
        f1 = pairList{m, 1};
        fprintf('  %-34s Young %7.2f -> %7.2f (p %s, n %d) | Old %7.2f -> %7.2f (p %s, n %d) | inter. p %s\n', pairList{m, 3}, ...
            W.(f1).Young.first, W.(f1).Young.second, fmtP(W.(f1).Young.p), W.(f1).Young.n, ...
            W.(f1).Old.first, W.(f1).Old.second, fmtP(W.(f1).Old.p), W.(f1).Old.n, fmtP(W.(f1).pInteraction));
    end
    for g = 1:2
        P = pooled.(groupLabels{g});
        fprintf('  Pooled %-5s: Early(self) p %s | Late(self) p %s | Early(excl60) p %s | Late(excl60) p %s | Correct p %s | Incorrect p %s\n', ...
            groupLabels{g}, fmtP(P.selfE.p), fmtP(P.selfL.p), fmtP(P.exE.p), fmtP(P.exL.p), fmtP(P.ciCor.p), fmtP(P.ciInc.p));
    end
end
fprintf('%s\n', sepLine);


%% ######################## LOCAL FUNCTIONS ##############################
function R = emptyResult()
f = {'acc','nTrials','rowsPerSet','nCor25','nInc25','pctOver2500', ...
     'meanRTwide','medRTwide','meanRT2500','muW','sigW','tauW','mu25','sig25','tau25', ...
     'accH1','accH2','meanRTH1','meanRTH2','muH1','sigH1','tauH1','muH2','sigH2','tauH2', ...
     'zTA','peakZ','peakF','isSig','cycles','rtE','rtL','nEarly','nLate', ...
     'vSelfE','vSelfL','vLooE','vLooL','vExE','vExL','ex_peakZ','ex_isSig', ...
     'vCor','vInc','ci_peakZ'};
R = struct('group', '', 'name', '', 'age', NaN);
for k = 1:numel(f), R.(f{k}) = NaN; end
end

function [pairs, rows5] = listPairs(pdir, load5)
% 参加者フォルダにある pair 番号と、pair<load5>_set1 の行数
csvs = dir(fullfile(pdir, '*.csv'));
pairs = []; rows5 = 0;
for c = 1:numel(csvs)
    t = regexpi(csvs(c).name, '_pair(\d+)_set(\d+)\.csv$', 'tokens', 'once');
    if isempty(t), continue; end
    pairs(end+1) = str2double(t{1}); %#ok<AGROW>
    if str2double(t{1}) == load5 && str2double(t{2}) == 1
        rows5 = size(readmatrix(fullfile(pdir, csvs(c).name), 'NumHeaderLines', 0), 1);
    end
end
pairs = unique(pairs);
end

function [sets, nRows] = loadSets(pdir, wmload, nSets, rtCol, minRowsColorCheck)
% A1 / A8 と同じ読込・warm-up 処理。sets{s} = [正誤, RT(ms), 色]
sets = cell(1, nSets); nRows = nan(1, nSets);
csvs = dir(fullfile(pdir, '*.csv'));
for s = 1:nSets
    file = '';
    for c = 1:numel(csvs)
        t = regexpi(csvs(c).name, '_pair(\d+)_set(\d+)\.csv$', 'tokens', 'once');
        if ~isempty(t) && str2double(t{1}) == wmload && str2double(t{2}) == s
            file = fullfile(pdir, csvs(c).name); break;
        end
    end
    if isempty(file), continue; end
    raw = readmatrix(file, 'NumHeaderLines', 0);
    if size(raw, 2) < max(rtCol, 3), continue; end
    raw(any(isnan(raw(:, [1 rtCol 3])), 2), :) = [];
    rt = raw(:, rtCol); v = rt(rt > 0);
    if ~isempty(v) && max(v) < 5, raw(:, rtCol) = raw(:, rtCol) * 1000; end
    n = size(raw, 1); nRows(s) = n;
    if n < 10, continue; end
    completeidx = 1;
    if n >= minRowsColorCheck
        ids = unique(raw(:, 3));
        if numel(ids) > wmload, ids = ids(1:wmload); end
        appeared = false(size(ids)); completeidx = 0;
        for i = 1:n
            appeared(ids == raw(i, 3)) = true;
            if all(appeared), completeidx = i; break; end
        end
    end
    if completeidx == 0, continue; end
    post = raw(completeidx:end, :);
    sets{s} = post(:, [1 rtCol 3]);
end
end

function M = loadMatrix(T1, field, grp, cond, loads)
% 行 = 参加者, 列 = load (すべての load で値がある参加者だけ)
names = unique(T1.name(strcmp(T1.group, grp)));
M = nan(numel(names), numel(loads));
for i = 1:numel(names)
    for j = 1:numel(loads)
        v = T1.(field)(strcmp(T1.name, names{i}) & T1.load == loads(j) & strcmp(T1.cond, cond));
        if ~isempty(v), M(i, j) = v(1); end
    end
end
M = M(all(isfinite(M), 2), :);
end

function y = progressCurve(x, nPts)
% 試行の進行 (0-100%) を nPts 個のビンに分けて平均し、空のビンは補間 (A8 と同じ)
x = x(:); n = numel(x);
bins = min(ceil((1:n)' * nPts / n), nPts);
y = accumarray(bins, x, [nPts, 1], @mean, NaN);
ob = find(~isnan(y));
if isempty(ob), y(:) = NaN;
elseif numel(ob) == 1, y(:) = y(ob);
else, y = interp1(ob, y(ob), (1:nPts)', 'linear', 'extrap');
end
end

function y = resampleCurve(x, nPts)
x = x(:);
if numel(x) == 1, y = repmat(x, nPts, 1); return; end
y = interp1(linspace(0, 1, numel(x)), x, linspace(0, 1, nPts)', 'linear');
end

function [mu, sig, tau] = fitExg(x, useOrig)
% 最尤法による ex-Gaussian フィット (exgfit.m と同じ尤度)
x = x(:); x = x(~isnan(x));
mu = NaN; sig = NaN; tau = NaN;
if numel(x) < 20, return; end
m = mean(x); s = std(x);
tau0 = max(0.8 * s, 1);
sig0 = max([sqrt(max(s^2 - tau0^2, 0)), 0.2 * s, 1]);
mu0  = m - tau0;
if useOrig && exist('exgfit', 'file') == 2
    [mu, sig, tau] = exgfit(x', [mu0, sig0, tau0]);
    return;
end
nll  = @(q) -sum(exgLogPdf(x, q(1), exp(q(2)), exp(q(3))));
opts = optimset('Display', 'off', 'MaxFunEvals', 1e4, 'MaxIter', 1e4, 'TolX', 1e-8, 'TolFun', 1e-8);
q = fminsearch(nll, [mu0, log(sig0), log(tau0)], opts);
mu = q(1); sig = exp(q(2)); tau = exp(q(3));
end

function lp = exgLogPdf(x, mu, sig, tau)
z  = (x - mu) ./ sig - sig ./ tau;
lp = -log(tau) + (mu - x) ./ tau + sig.^2 ./ (2 * tau.^2) + logNormCdf(z);
end

function l = logNormCdf(z)
l = zeros(size(z));
neg = z < 0;
l(~neg) = log(0.5 * erfc(-z(~neg) / sqrt(2)));
l(neg)  = log(0.5 * erfcx(-z(neg) / sqrt(2))) - z(neg).^2 / 2;
end

function idx = clampIdx(rt, N)
idx = min(max(floor(rt(:)), 1), N);
end

function c = circStats(th)
% V-test against phase 0 (CircStat circ_vtest と同じ V と p)
th = th(:); n = numel(th);
c = struct('n', n, 'meanCos', NaN, 'R', NaN, 'mPhase', NaN, 'V', NaN, 'p', NaN);
if n == 0, return; end
z = mean(exp(1i * th));
c.meanCos = mean(cos(th));
c.R = abs(z); c.mPhase = angle(z);
c.V = sum(cos(th));
c.p = 0.5 * erfc(c.V * sqrt(2 / n) / sqrt(2));
end

function V = vSum(th)
% V-value = sum(cos(phase)) (CircStat circ_vtest の V); 試行がなければ NaN
if isempty(th), V = NaN; else, V = sum(cos(th(:))); end
end

function p = sr1(x)
% one-tailed Wilcoxon signed-rank, x > 0
x = x(isfinite(x));
if numel(x) < 2, p = NaN; else, p = signrank(x, 0, 'tail', 'right'); end
end

function p = sr2(d)
% two-sided Wilcoxon signed-rank of paired differences d
d = d(isfinite(d));
if numel(d) < 2, p = NaN; else, p = signrank(d); end
end

function p = rsTest(x, y)
% two-sided Wilcoxon rank-sum
x = x(isfinite(x)); y = y(isfinite(y));
if numel(x) < 2 || numel(y) < 2, p = NaN; else, p = ranksum(x, y); end
end

function p = fisherP(a, n1, b, n2)
% Fisher exact test of a/n1 vs b/n2
if n1 < 1 || n2 < 1, p = NaN; return; end
[~, p] = fishertest([a, n1 - a; b, n2 - b]);
end

function g = hedgesG(x, y)
% (mean(y) - mean(x)) / pooled SD, small-sample corrected
x = x(isfinite(x)); y = y(isfinite(y));
nx = numel(x); ny = numel(y); N = nx + ny;
if nx < 2 || ny < 2, g = NaN; return; end
sp = sqrt(((nx - 1) * var(x) + (ny - 1) * var(y)) / (N - 2));
g = (mean(y) - mean(x)) / sp * (1 - 3 / (4 * N - 9));
end

function loadBarPanel(ax, T1, field, conds, loads, groups, groupColors, condLabels, ylab)
% 棒グラフ: x = load, 棒 = 平均, 黒の縦線 = SEM, 点 = 個人 (Exp2 の dotPanel と同じ見た目)
%   色 = 群 (Exp2 と同じ)
%   non-successive = 薄く塗った棒と丸, successive = 白抜きの棒と四角
hold(ax, 'on');
mk = struct('suc', 's', 'non', 'o');
nSlot = 2 * numel(conds);
slotW = 0.8 / nSlot;
offs = ((1:nSlot) - (nSlot + 1) / 2) * slotW;
h = gobjects(0); lg = {};
for g = 1:2
    col = groupColors{g};
    for c = 1:numel(conds)
        cn = conds{c};
        if strcmp(cn, 'non'), fc = col; fa = 0.25; else, fc = [1 1 1]; fa = 1; end
        dx = offs((g - 1) * numel(conds) + c);
        hb = [];
        for j = 1:numel(loads)
            v = T1.(field)(strcmp(T1.group, groups{g}) & T1.load == loads(j) & strcmp(T1.cond, cn));
            v = v(isfinite(v));
            if isempty(v), continue; end
            x0 = loads(j) + dx;
            hb = bar(ax, x0, mean(v), slotW * 0.85, 'FaceColor', fc, 'FaceAlpha', fa, 'EdgeColor', col, 'LineWidth', 1.5);
            if numel(v) > 1
                errorbar(ax, x0, mean(v), std(v) / sqrt(numel(v)), 'k', 'LineStyle', 'none', 'LineWidth', 1.2, ...
                    'CapSize', 4, 'HandleVisibility', 'off');
            end
            scatter(ax, x0 + (rand(size(v)) - 0.5) * slotW * 0.6, v, 16, 'Marker', mk.(cn), 'MarkerFaceColor', col, ...
                'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
        end
        if ~isempty(hb)
            h(end+1) = hb; %#ok<AGROW>
            if numel(conds) > 1
                lg{end+1} = sprintf('%s, %s', groups{g}, condLabels.(cn)); %#ok<AGROW>
            else
                lg{end+1} = groups{g}; %#ok<AGROW>
            end
        end
    end
end
xlim(ax, [loads(1) - 0.5, loads(end) + 0.5]); xticks(ax, loads);
xlabel(ax, '#pair'); ylabel(ax, ylab);
if ~isempty(h), legend(ax, h, lg, 'Box', 'off', 'Location', 'best', 'FontSize', 8); end
styleAx(ax);
end

function psdPanel(ax, fAx, Zc, col)
patch(ax, [4 13 13 4], [-10 -10 10 10], [0.92 0.92 0.92], 'EdgeColor', 'none');
yline(ax, 0, 'Color', [0.5 0.5 0.5]);
if ~isempty(Zc)
    Z = [Zc{:}];
    for s = 1:size(Z, 2)
        plot(ax, fAx, Z(:, s), '-', 'Color', [col 0.35], 'LineWidth', 0.8);
    end
    plot(ax, fAx, mean(Z, 2), '-', 'Color', col, 'LineWidth', 3);
end
set(ax, 'XScale', 'log'); xlim(ax, [3 20]); ylim(ax, [-3 5]); xticks(ax, [4 8 16]);
xlabel(ax, 'Frequency [Hz]'); ylabel(ax, 'Z amp. [a.u.]');
styleAx(ax);
end

function thetaAlphaPanel(ax, T1, loads, groups, groupColors, condLabels)
% 論文 Fig. 2d と同じ: 棒 = 平均, 点 = 個人, 色の * = 0 より大きい (片側 signrank), 黒の * = Young vs Old (ranksum)
% 色 = 群 (Exp2 と同じ), non-successive = 塗りの棒と丸, successive = 白抜きの棒と四角
hold(ax, 'on');
conds = {'suc', 'non'}; mk = {'s', 'o'};
slotW = 0.8 / 4; offs = ((1:4) - 2.5) * slotW;
v_all = T1.zTA(isfinite(T1.zTA));
yTop = max([v_all; 1]) + 0.6; yBot = min([v_all; -1]) - 0.4;
h = gobjects(0); lg = {};
for j = 1:numel(loads)
    for g = 1:2
        for c = 1:2
            x0 = j + offs((g - 1) * 2 + c);
            v = T1.zTA(strcmp(T1.group, groups{g}) & T1.load == loads(j) & strcmp(T1.cond, conds{c}));
            v = v(isfinite(v));
            if isempty(v), continue; end
            col = groupColors{g};
            if strcmp(conds{c}, 'non'), fc = col; fa = 0.35; else, fc = 'w'; fa = 1; end
            hb = bar(ax, x0, mean(v), slotW * 0.85, 'FaceColor', fc, 'FaceAlpha', fa, 'EdgeColor', col, 'LineWidth', 1.5);
            if numel(v) > 1
                errorbar(ax, x0, mean(v), std(v) / sqrt(numel(v)), 'k', 'LineWidth', 1.2, 'CapSize', 4, 'HandleVisibility', 'off');
            end
            scatter(ax, x0 + (rand(size(v)) - 0.5) * slotW * 0.6, v, 18, 'Marker', mk{c}, 'MarkerFaceColor', col, ...
                'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
            st = pStars(sr1(v));
            if ~isempty(st), text(ax, x0, yTop - 0.3, st, 'HorizontalAlignment', 'center', 'FontSize', 12, 'Color', col); end
            if j == 1, h(end+1) = hb; lg{end+1} = sprintf('%s, %s', groups{g}, condLabels.(conds{c})); end %#ok<AGROW>
        end
    end
    for c = 1:2
        y = T1.zTA(strcmp(T1.group, groups{1}) & T1.load == loads(j) & strcmp(T1.cond, conds{c}));
        o = T1.zTA(strcmp(T1.group, groups{2}) & T1.load == loads(j) & strcmp(T1.cond, conds{c}));
        st = pStars(rsTest(y, o));
        if ~isempty(st)
            xa = j + offs(c); xb = j + offs(2 + c); yb = yTop + 0.1 + 0.35 * (c - 1);
            plot(ax, [xa xa xb xb], [yb - 0.1 yb yb yb - 0.1], 'k-', 'LineWidth', 1);
            text(ax, mean([xa xb]), yb + 0.05, st, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 11);
        end
    end
end
yline(ax, 0, 'k-');
xlim(ax, [0.4, numel(loads) + 0.6]); ylim(ax, [yBot, yTop + 0.9]);
xticks(ax, 1:numel(loads)); xticklabels(ax, arrayfun(@num2str, loads, 'UniformOutput', false));
xlabel(ax, '#pair'); ylabel(ax, 'Behav. theta-alpha value');
if ~isempty(h), legend(ax, h, lg, 'Box', 'off', 'Location', 'northwest', 'FontSize', 9); end
title(ax, sprintf(['Exp1: behavioral theta-alpha value (filled = non-successive, open = successive)\n' ...
    'color *: > 0, one-tailed signrank;  black *: Young vs Old, rank-sum']), 'FontWeight', 'normal', 'FontSize', 9);
styleAx(ax); ax.FontSize = 12;
end

function polarPanel(pax, th, binEdges, col, ttl)
polarhistogram(pax, th, binEdges, 'FaceColor', col, 'FaceAlpha', 0.6, 'EdgeColor', 'w');
hold(pax, 'on');
c = circStats(th);
rmax = max(histcounts(th, binEdges));
polarplot(pax, [c.mPhase c.mPhase], [0 rmax * c.R], 'k-', 'LineWidth', 2);   % 長さ = R x 最大ビン
pax.ThetaZeroLocation = 'right';
title(pax, sprintf('%s (n = %d)\nV = %.1f, V-test p = %s', ttl, c.n, c.V, fmtP(c.p)), 'FontWeight', 'normal', 'FontSize', 10);
end

function dotPanel(ax, T, field, gMask, labels, cols, ylab)
hold(ax, 'on');
vals = cell(1, 2);
for g = 1:2
    v = T.(field)(gMask{g}); v = v(isfinite(v)); vals{g} = v;
    if isempty(v), continue; end
    m = mean(v);
    bar(ax, g, m, 0.6, 'FaceColor', cols{g}, 'FaceAlpha', 0.25, 'EdgeColor', cols{g}, 'LineWidth', 1.5);
    if numel(v) > 1
        errorbar(ax, g, m, std(v) / sqrt(numel(v)), 'k', 'LineWidth', 1.5, 'CapSize', 8);
        jit = linspace(-0.15, 0.15, numel(v));
    else
        jit = 0;
    end
    scatter(ax, g + jit, v, 40, 'Marker', 'o', 'MarkerFaceColor', cols{g}, 'MarkerEdgeColor', 'k');
end
xlim(ax, [0.3 2.7]); xticks(ax, [1 2]); xticklabels(ax, labels);
ylabel(ax, ylab);
title(ax, sprintf('g = %.2f, p = %s', hedgesG(vals{1}, vals{2}), fmtP(rsTest(vals{1}, vals{2}))), ...
    'FontWeight', 'normal', 'FontSize', 10);
styleAx(ax);
end

function pairedPanel(ax, T, f1, f2, gMask, labels, cols, xlabs, ylab, ~)
hold(ax, 'on');
offs = [-0.07 0.07]; h = gobjects(1, 2);
for g = 1:2
    a = T.(f1)(gMask{g}); b = T.(f2)(gMask{g});
    ok = isfinite(a) & isfinite(b); a = a(ok); b = b(ok);
    for k = 1:numel(a)
        plot(ax, [1 2] + offs(g), [a(k) b(k)], '-o', 'Color', [cols{g} 0.35], 'LineWidth', 1, ...
            'MarkerSize', 4, 'MarkerFaceColor', cols{g}, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
    end
    if ~isempty(a)
        h(g) = plot(ax, [1 2] + offs(g), [mean(a) mean(b)], '-o', 'Color', cols{g}, 'LineWidth', 3, ...
            'MarkerSize', 8, 'MarkerFaceColor', cols{g}, ...
            'DisplayName', sprintf('%s (n = %d), p = %s', labels{g}, numel(a), fmtP(sr2(b - a))));
    end
end
xlim(ax, [0.6 2.4]); xticks(ax, [1 2]); xticklabels(ax, xlabs);
ylabel(ax, ylab);
ok = isgraphics(h);
if any(ok), legend(ax, h(ok), 'Box', 'off', 'Location', 'best', 'FontSize', 8); end   % 凡例に群内の signrank p を表示
styleAx(ax);
end

function styleAx(ax)
ax.LineWidth = 1.5; ax.TickDir = 'out'; ax.FontName = 'Arial'; ax.FontSize = 11; box(ax, 'off');
end

function s = pStars(p)
if isnan(p) || p >= 0.05, s = '';
elseif p < 0.001, s = '***';
elseif p < 0.01,  s = '**';
else,             s = '*';
end
end

function s = fmtP(p)
if isnan(p), s = 'n/a';
elseif p < 0.001, s = '<.001';
else, s = sprintf('%.3f', p);
end
end

function s = msdn(v)
v = v(isfinite(v));
if isempty(v), s = 'n/a'; return; end
s = sprintf('%.2f (%.2f) %d', mean(v), std(v), numel(v));
end

function s = shortName(n, L)
n = regexprep(n, '\s*copy$', '', 'ignorecase');
if numel(n) > L, s = n(1:L); else, s = n; end
end

function k = nameKey(n)
n = regexprep(n, '^\d+_', '');
n = regexprep(n, '\s*copy$', '', 'ignorecase');
n = lower(n(isletter(n)));
k = sort(n);
end

function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end
