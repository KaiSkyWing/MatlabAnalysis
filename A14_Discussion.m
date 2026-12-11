%% A14_Discussion.m
% ------------------------------------------------------------------------
% 若年群 (Young) と高齢群 (Old) の違いを、考察 (Discussion) 用に比較する。
% 図を A14_Discussion/ に保存し、Command Window に表と要約を出力する。
%
% 比較する内容
%   [1] RT と ex-Gaussian (mu / sigma / tau)
%       - 遅さが mu (分布全体のずれ) と tau (遅い裾) のどちらに出ているか
%       - 2 通りでフィット:
%           wide : 正答 switch 試行の RT < rtCutoffExg (既定 10000 ms)  ← RT の考察はこちらを主に
%           2500 : 正答 switch 試行の RT < 2500 ms (リズム解析と同じデータ)
%         2500 ms で切ると高齢者の遅い試行が大量に抜け、tau が過小評価されるため。
%       - 各セットの前半 / 後半 (学習による変化) でもフィット
%   [2] リズム: ピーク周波数 (peakf_z), peak_z, 1 反応あたりのサイクル数 (= 平均RT x 周波数)
%   [3] 位相: 早期 30 試行 (各セット最初の 10) / 後期 30 試行 (各セット最後の 10)
%       - self : A8 / A13 と同じ (位相の基準波に、その試行自身も含まれる → 循環性あり)
%       - LOO  : A12 と同じ考え方 (その試行を除いた基準波で位相を読む → 循環性なし)  ← 推奨
%       指標: mean cos(phase) (= V / n, 位相 0 への集中度, -1..1) と
%             平均ベクトル長 R (どの位相であれ集まっている度合い, 0..1)
%   [4] 誤答試行の位相 (基準波 = 全正答試行) を正答 (LOO) と比較
%
% データ処理は A8_LearningCurve_Acurracy_IndividualAll と同じ:
%   pair5, set1-3, 列1 = 正誤, 列2 = RT, 列3 = 色, non-successive (switch) 試行,
%   リズム解析は 0 < RT < 2500 ms の正答試行, RT_TFM_v2 (lwin = 50, 500 iterations),
%   peak ± 0.5 Hz の 2 次 Butterworth + Hilbert (位相 0 = 行動リズムのピーク)
%
% 統計 (人数が少ないので「探索的」な参考値として扱うこと):
%   群間  : 平均差の正確な並べ替え検定 (exact permutation) + Hedges' g
%   群内  : 前半 vs 後半の符号反転検定 (exact sign-flip; n = 3 では p >= 0.25 にしかならない)
%   位相  : V-test (位相 0 の周りの非一様性)。被験者ごと / 群でプールしたもの
% Statistics Toolbox は不要 (Signal Processing Toolbox は必要)。
% ------------------------------------------------------------------------

close all; clear; clc;

%% ===== 0. Settings =====================================================
wmload             = 5;        % pair 数
nSets              = 3;        % set1-3
reactionTimeColumn = 2;
minRowsColorCheck  = 150;      % A8 と同じ warm-up ルール
rtMin              = 0;        % RT > rtMin
rtCutoffRhythm     = 2500;     % リズム / 位相解析に使う RT の上限 [ms] (A8 と同じ)
rtCutoffExg        = 10000;    % ex-Gaussian (wide) に使う RT の上限 [ms]
nEarlyLate         = 10;       % 各セットの最初 / 最後の 10 試行 → 30 試行
niteration         = 500;      % RT_TFM_v2
lwin               = 50;       % RT_TFM_v2 のカーネル幅 [ms]
timewidth          = 1:2500;
fs                 = 1000;
significantline    = 1.645;    % peak_z の有意判定 (表示のみ。解析からは除外しない)
phaseInclusionZ    = -Inf;     % 位相解析に含める peak_z の下限 (A13 と同じく全員)
minIncorrect       = 10;       % 誤答の位相を被験者ごとに評価する最低試行数
oldAgeThreshold    = 65;       % フォルダ名の年齢がこれ以上なら Old
ageMismatchAction  = 'exclude';% フォルダと年齢が合わない人: 'exclude' / 'reassign' / 'keep'
excludeParticipants = {};      % 除外したいフォルダ名, 例: {'20_YUKA OIKAWa copy'}
useOriginalExgfit  = false;    % true: exgfit.m (fmincon) を使う / false: 同じ尤度を fminsearch で
nBins              = 12;       % 位相ヒストグラム (30 deg)
nPermMax           = 20000;    % 並べ替えの組合せがこれを超えたらランダムサンプリング
rng(1);

% ---- フォルダ ----
mf = mfilename('fullpath');
if isempty(mf), baseDir = pwd; else, baseDir = fileparts(mf); end
rootDir = fileparts(baseDir);
addpath(genpath(fullfile(rootDir, 'exgfit.m')));
addpath(genpath(fullfile(rootDir, 'exgauss')));
addpath(genpath(fullfile(rootDir, 'functions')));

groupLabels  = {'Young', 'Old'};
groupFolders = {fullfile(baseDir, 'ValidYoung'), fullfile(baseDir, 'ValidOld')};
groupIsOld   = [false, true];
groupColors  = {[0.12 0.47 0.71], [0.85 0.33 0.10]};

outDir = fullfile(baseDir, 'A14_Discussion');
if ~isfolder(outDir), mkdir(outDir); end

%% ===== 1. Participant list ============================================
plist = struct('name', {}, 'path', {}, 'age', {}, 'group', {});
fprintf('=== A14_Discussion: participant list ===\n');
for g = 1:numel(groupLabels)
    if ~isfolder(groupFolders{g})
        error('Folder not found: %s', groupFolders{g});
    end
    ent = dir(groupFolders{g});
    ent = ent([ent.isdir] & ~startsWith({ent.name}, '.'));
    for k = 1:numel(ent)
        nm = ent(k).name;
        if any(strcmp(nm, excludeParticipants))
            fprintf('  [excluded by setting] %s\n', nm);
            continue;
        end
        tok = regexp(nm, '^(\d+)', 'tokens', 'once');
        if isempty(tok)
            fprintf('  [skip] %s: age not found in folder name\n', nm);
            continue;
        end
        age = str2double(tok{1});
        gUse = g;
        if (age >= oldAgeThreshold) ~= groupIsOld(g)
            switch ageMismatchAction
                case 'exclude'
                    fprintf('  [WARNING] %s (age %d) is in %s folder -> EXCLUDED (ageMismatchAction = ''exclude'')\n', ...
                        nm, age, groupLabels{g});
                    continue;
                case 'reassign'
                    gUse = 3 - g;
                    fprintf('  [WARNING] %s (age %d) is in %s folder -> moved to %s\n', ...
                        nm, age, groupLabels{g}, groupLabels{gUse});
                otherwise
                    fprintf('  [WARNING] %s (age %d) is in %s folder -> kept in %s\n', ...
                        nm, age, groupLabels{g}, groupLabels{g});
            end
        end
        plist(end+1) = struct('name', nm, 'path', fullfile(groupFolders{g}, nm), ...
            'age', age, 'group', groupLabels{gUse}); %#ok<SAGROW>
    end
end

% ---- 同じ人が 2 回入っていないか (名前の文字を並べ替えて比較) ----
keys = cellfun(@nameKey, {plist.name}, 'UniformOutput', false);
[uk, ~, ic] = unique(keys);
dupFound = false;
for u = 1:numel(uk)
    if sum(ic == u) > 1
        if ~dupFound
            fprintf('\n  [WARNING] Possible duplicate participants (same letters in name):\n');
            dupFound = true;
        end
        fprintf('     - %s\n', strjoin({plist(ic == u).name}, '  /  '));
    end
end
if dupFound
    fprintf(['     If these are the same person, add one of them to excludeParticipants.\n' ...
             '     (Group tests assume each participant is a different person.)\n']);
end
fprintf('\n');

%% ===== 2. Per-participant analysis =====================================
Rall = emptyResult(); Rall(1) = [];
Ph = struct('selfE', {}, 'selfL', {}, 'looE', {}, 'looL', {}, 'looAll', {}, 'inc', {});

for p = 1:numel(plist)
    fprintf('--- [%d/%d] %s (%s, %d y) ---\n', p, numel(plist), plist(p).name, plist(p).group, plist(p).age);
    [sets, nRows] = loadParticipant(plist(p).path, wmload, nSets, reactionTimeColumn, minRowsColorCheck);
    if all(cellfun(@isempty, sets))
        fprintf('    no pair%d data. skipped.\n', wmload);
        continue;
    end

    R = emptyResult();
    R.group = plist(p).group; R.name = plist(p).name; R.age = plist(p).age;
    R.rowsPerSet = mean(nRows, 'omitnan');

    % ---- trial selection ----
    allT = vertcat(sets{:});
    corSwAll = []; incSw25 = [];
    cor25 = cell(1, nSets);
    accH = {[], []}; rtH = {[], []};
    for s = 1:nSets
        X = sets{s};
        if isempty(X), continue; end
        nR   = size(X, 1);
        rt   = X(:, 2);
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
    end
    all25  = vertcat(cor25{:});
    corWide = corSwAll(corSwAll < rtCutoffExg);

    % ---- [1] accuracy, RT, ex-Gaussian ----
    R.nTrials     = size(allT, 1);
    R.acc         = 100 * mean(allT(:, 1) == 1);
    R.nCorWide    = numel(corWide);
    R.nCor25      = numel(all25);
    R.nInc25      = numel(incSw25);
    R.pctOver2500 = 100 * mean(corSwAll >= rtCutoffRhythm);
    R.pctOverWide = 100 * mean(corSwAll >= rtCutoffExg);
    R.meanRTwide  = mean(corWide);
    R.medRTwide   = median(corWide);
    R.meanRT2500  = mean(all25);
    R.IES         = R.meanRTwide / (R.acc / 100);
    [R.muW,  R.sigW,  R.tauW ] = fitExg(corWide, useOriginalExgfit);
    [R.mu25, R.sig25, R.tau25] = fitExg(all25,   useOriginalExgfit);
    R.accH1 = 100 * mean(accH{1});  R.accH2 = 100 * mean(accH{2});
    R.meanRTH1 = mean(rtH{1});      R.meanRTH2 = mean(rtH{2});
    [R.muH1, R.sigH1, R.tauH1] = fitExg(rtH{1}, useOriginalExgfit);
    [R.muH2, R.sigH2, R.tauH2] = fitExg(rtH{2}, useOriginalExgfit);

    fprintf('    acc = %.1f %%, correct RT (wide) mean = %.0f ms, %% >= 2500 ms = %.1f %%\n', ...
        R.acc, R.meanRTwide, R.pctOver2500);
    fprintf('    ex-G wide: mu = %.0f, sigma = %.0f, tau = %.0f | <2500: mu = %.0f, sigma = %.0f, tau = %.0f\n', ...
        R.muW, R.sigW, R.tauW, R.mu25, R.sig25, R.tau25);

    ph = struct('selfE', [], 'selfL', [], 'looE', [], 'looL', [], 'looAll', [], 'inc', []);

    % ---- [2] rhythm ----
    if numel(all25) >= 30
        [~,~,~,~,~,~,~,~,~,~,~,~,~, wavenow, ~, ~, peak_z, peakf_z, ~] = ...
            RT_TFM_v2(all25, niteration, lwin, timewidth, 0);
        R.peakZ  = peak_z;
        R.peakF  = peakf_z;
        R.isSig  = double(peak_z > significantline);
        R.cycles = R.meanRT2500 * peakf_z / 1000;
        fprintf('    rhythm: peak f = %.2f Hz, peak z = %.2f (%s), cycles per RT = %.2f\n', ...
            peakf_z, peak_z, ternary(R.isSig == 1, 'sig', 'n.s.'), R.cycles);

        % ---- [3][4] phase ----
        if peak_z > phaseInclusionZ
            [b, a] = butter(2, [peakf_z - 0.5, peakf_z + 0.5] / (fs/2), 'bandpass');
            angSelf = angle(hilbert(filtfilt(b, a, wavenow(:))));

            % LOO: 各試行の箱型カーネル (KernelDensity, win = 0 と同じ形) を引いて位相を読む
            rtv = all25(:);
            [~, isOut] = rmoutliers(rtv);          % RT_TFM_v2 と同じ外れ値除去
            inl = double(~isOut(:)');
            tt  = timewidth(:);
            K   = double(tt > (rtv' - lwin/2) & tt < (rtv' + lwin/2 - 1));
            Kf  = filtfilt(b, a, K);
            fullTr = sum(Kf .* inl, 2);
            angFull = angle(hilbert(fullTr));
            chk = max(abs(angle(exp(1i * (angFull - angSelf)))));
            if chk > 0.05
                fprintf('    [check] self-phase reconstruction differs by %.3f rad (expected ~0)\n', chk);
            end
            angLOO = angle(hilbert(fullTr - Kf .* inl));

            nT  = numel(rtv);
            idx = clampIdx(rtv, numel(tt));
            phSelf = angSelf(idx);
            phLOO  = angLOO(sub2ind(size(angLOO), idx, (1:nT)'));
            phInc  = angSelf(clampIdx(incSw25, numel(tt)));

            % early / late (A8 と同じ: 各セットの正答 switch 試行の最初 / 最後の 10)
            setN = []; wIdx = [];
            for s = 1:nSets
                ns = numel(cor25{s});
                setN = [setN; ns * ones(ns, 1)]; %#ok<AGROW>
                wIdx = [wIdx; (1:ns)'];          %#ok<AGROW>
            end
            elig  = setN >= 2 * nEarlyLate;
            early = elig & wIdx <= nEarlyLate;
            late  = elig & wIdx >  setN - nEarlyLate;

            ph.selfE = phSelf(early); ph.selfL = phSelf(late);
            ph.looE  = phLOO(early);  ph.looL  = phLOO(late);
            ph.looAll = phLOO;        ph.inc   = phInc;

            c = circStats(ph.selfE); R.selfE_cos = c.meanCos; R.selfE_R = c.R;
            c = circStats(ph.selfL); R.selfL_cos = c.meanCos; R.selfL_R = c.R;
            c = circStats(ph.looE);  R.looE_cos = c.meanCos;  R.looE_R = c.R;  R.looE_V = c.V; R.looE_p = c.p; R.nEarly = c.n;
            c = circStats(ph.looL);  R.looL_cos = c.meanCos;  R.looL_R = c.R;  R.looL_V = c.V; R.looL_p = c.p; R.nLate = c.n;
            c = circStats(ph.looAll);R.looAll_cos = c.meanCos; R.looAll_R = c.R; R.looAll_p = c.p;
            if numel(phInc) >= minIncorrect
                c = circStats(phInc); R.inc_cos = c.meanCos; R.inc_R = c.R; R.inc_p = c.p;
            end
            fprintf('    phase (LOO): early mean cos = %.2f (R = %.2f), late mean cos = %.2f (R = %.2f), incorrect mean cos = %.2f (n = %d)\n', ...
                R.looE_cos, R.looE_R, R.looL_cos, R.looL_R, R.inc_cos, R.nInc25);
        end
    else
        fprintf('    fewer than 30 correct RTs < %d ms: rhythm / phase skipped\n', rtCutoffRhythm);
    end

    Rall(end+1) = R; %#ok<SAGROW>
    Ph(end+1)   = ph; %#ok<SAGROW>
end

T = struct2table(Rall);
isY = strcmp(T.group, 'Young');
isO = strcmp(T.group, 'Old');
gMask = {isY, isO};

%% ===== 3. Command Window output =========================================
sepLine = repmat('=', 1, 100);
fprintf('\n%s\n PER-PARTICIPANT TABLE (pair%d, set1-%d)\n%s\n', sepLine, wmload, nSets, sepLine);
fprintf('%-5s %-22s %3s %5s %5s %6s %6s | %5s %5s %5s | %5s %5s %5s | %5s %5s %5s\n', ...
    'Grp', 'Name', 'Age', 'Rows', 'Acc%', 'RTms', '>2.5s%', 'muW', 'sigW', 'tauW', 'mu25', 'sig25', 'tau25', 'f_Hz', 'pk_z', 'cyc');
for k = 1:height(T)
    fprintf('%-5s %-22s %3d %5.0f %5.1f %6.0f %6.1f | %5.0f %5.0f %5.0f | %5.0f %5.0f %5.0f | %5.2f %5.2f %5.2f\n', ...
        T.group{k}, shortName(T.name{k}, 22), T.age(k), T.rowsPerSet(k), T.acc(k), T.meanRTwide(k), T.pctOver2500(k), ...
        T.muW(k), T.sigW(k), T.tauW(k), T.mu25(k), T.sig25(k), T.tau25(k), T.peakF(k), T.peakZ(k), T.cycles(k));
end
fprintf('\nPhase (mean cos = concentration at phase 0; R = mean vector length)\n');
fprintf('%-5s %-22s | %-17s | %-17s | %-23s | %-12s\n', 'Grp', 'Name', 'self E / L cos', 'LOO E / L cos', 'LOO E / L  p(V-test)', 'Inc cos (n)');
for k = 1:height(T)
    fprintf('%-5s %-22s | %6.2f / %6.2f   | %6.2f / %6.2f   | %8s / %8s     | %5.2f (%3d)\n', ...
        T.group{k}, shortName(T.name{k}, 22), T.selfE_cos(k), T.selfL_cos(k), T.looE_cos(k), T.looL_cos(k), ...
        fmtP(T.looE_p(k)), fmtP(T.looL_p(k)), T.inc_cos(k), T.nInc25(k));
end

% ---- group comparison ----
fprintf('\n%s\n GROUP COMPARISON  (Young n = %d, Old n = %d)   diff = Old - Young\n', sepLine, sum(isY), sum(isO));
fprintf(' p = exact permutation test, g = Hedges'' g. Small n: treat as exploratory.\n%s\n', sepLine);
cmpList = {
    'acc',         'Accuracy (%)';
    'meanRTwide',  'Mean correct RT, wide (ms)';
    'medRTwide',   'Median correct RT, wide (ms)';
    'IES',         'Inverse efficiency RT/acc (ms)';
    'pctOver2500', 'Correct RTs >= 2500 ms (%)';
    'muW',         'ex-G mu, wide (ms)';
    'sigW',        'ex-G sigma, wide (ms)';
    'tauW',        'ex-G tau, wide (ms)';
    'mu25',        'ex-G mu, <2500 (ms)';
    'sig25',       'ex-G sigma, <2500 (ms)';
    'tau25',       'ex-G tau, <2500 (ms)';
    'peakF',       'Peak frequency (Hz)';
    'peakZ',       'Peak z';
    'cycles',      'Cycles per RT (RT<2500 x f)';
    'looAll_cos',  'Phase: mean cos, all correct (LOO)';
    'looAll_R',    'Phase: R, all correct (LOO)';
    'inc_cos',     'Phase: mean cos, incorrect'};
fprintf('%-36s %18s %18s %9s %6s %7s\n', 'Measure', 'Young mean (SD)', 'Old mean (SD)', 'diff', 'g', 'p');
G = struct();
for m = 1:size(cmpList, 1)
    f = cmpList{m, 1};
    y = T.(f)(isY); o = T.(f)(isO);
    [pp, gg, dd] = permTwoSample(y, o, nPermMax);
    G.(f) = struct('young', mean(y, 'omitnan'), 'old', mean(o, 'omitnan'), 'diff', dd, 'g', gg, 'p', pp);
    fprintf('%-36s %18s %18s %9.2f %6.2f %7s\n', cmpList{m, 2}, msd(y), msd(o), dd, gg, fmtP(pp));
end
fprintf('Significant rhythm (peak z > %.3f): Young %d/%d, Old %d/%d\n', significantline, ...
    sum(T.isSig(isY) == 1), sum(isY), sum(T.isSig(isO) == 1), sum(isO));

% ---- within group: first vs second half / early vs late ----
fprintf('\n%s\n WITHIN GROUP CHANGE  (1st -> 2nd)   p = exact sign-flip test;  Interaction p = (2nd-1st) Young vs Old\n%s\n', sepLine, sepLine);
pairList = {
    'accH1',    'accH2',    'Accuracy (%), 1st vs 2nd half';
    'meanRTH1', 'meanRTH2', 'Mean RT (ms), 1st vs 2nd half';
    'muH1',     'muH2',     'ex-G mu (ms), 1st vs 2nd half';
    'sigH1',    'sigH2',    'ex-G sigma (ms), 1st vs 2nd half';
    'tauH1',    'tauH2',    'ex-G tau (ms), 1st vs 2nd half';
    'selfE_cos','selfL_cos','Phase mean cos, early vs late (self)';
    'looE_cos', 'looL_cos', 'Phase mean cos, early vs late (LOO)';
    'looE_R',   'looL_R',   'Phase R, early vs late (LOO)'};
fprintf('%-38s | %-30s | %-30s | %7s\n', 'Measure', 'Young: 1st -> 2nd  (p)', 'Old: 1st -> 2nd  (p)', 'Inter.p');
W = struct();
for m = 1:size(pairList, 1)
    f1 = pairList{m, 1}; f2 = pairList{m, 2};
    str = cell(1, 2); dif = cell(1, 2);
    for g = 1:2
        a = T.(f1)(gMask{g}); b = T.(f2)(gMask{g});
        ok = ~isnan(a) & ~isnan(b);
        [pp, ~] = signFlip(a(ok), b(ok));
        str{g} = sprintf('%8.2f -> %8.2f  (%s)', mean(a(ok)), mean(b(ok)), fmtP(pp));
        dif{g} = b(ok) - a(ok);
        W.(f1).(groupLabels{g}) = struct('first', mean(a(ok)), 'second', mean(b(ok)), 'p', pp);
    end
    pInt = permTwoSample(dif{1}, dif{2}, nPermMax);
    W.(f1).pInteraction = pInt;
    fprintf('%-38s | %-30s | %-30s | %7s\n', pairList{m, 3}, str{1}, str{2}, fmtP(pInt));
end

% ---- pooled V-tests (A8 Fig 3f と同じ考え方; 群ごとにプール) ----
fprintf('\n%s\n POOLED PHASE (all trials of a group together)   V-test against phase 0\n%s\n', sepLine, sepLine);
fprintf('%-6s %-22s %6s %8s %7s %7s %9s %9s\n', 'Group', 'Trials', 'n', 'V', 'meancos', 'R', 'meanDeg', 'p');
pooled = struct();
phFields = {'selfE', 'Early 30 (self)'; 'selfL', 'Late 30 (self)'; 'looE', 'Early 30 (LOO)'; ...
            'looL', 'Late 30 (LOO)'; 'looAll', 'All correct (LOO)'; 'inc', 'Incorrect'};
for g = 1:2
    idxG = find(gMask{g});
    for q = 1:size(phFields, 1)
        th = vertcat(Ph(idxG).(phFields{q, 1}));
        c = circStats(th);
        pooled.(groupLabels{g}).(phFields{q, 1}) = c;
        fprintf('%-6s %-22s %6d %8.2f %7.2f %7.2f %9.1f %9s\n', groupLabels{g}, phFields{q, 2}, ...
            c.n, c.V, c.meanCos, c.R, rad2deg(c.mPhase), fmtP(c.p));
    end
end

% ---- correct vs incorrect within group ----
fprintf('\nCorrect (LOO) vs incorrect, per participant mean cos (participants with >= %d incorrect trials):\n', minIncorrect);
for g = 1:2
    a = T.looAll_cos(gMask{g}); b = T.inc_cos(gMask{g});
    ok = ~isnan(a) & ~isnan(b);
    [pp, ~] = signFlip(a(ok), b(ok));
    fprintf('  %-5s: correct %.2f vs incorrect %.2f (n = %d), sign-flip p = %s\n', ...
        groupLabels{g}, mean(a(ok)), mean(b(ok)), sum(ok), fmtP(pp));
end

%% ===== 4. Figures =======================================================
fprintf('\nSaving figures to %s\n', outDir);

% ---- Fig 1: RT and ex-Gaussian ----
fig1 = figure('Name', 'A14 Fig1 RT and ex-Gaussian', 'Color', 'w', 'Position', [40 60 1550 680]);
row1 = {'acc', 'Accuracy (%)'; 'meanRTwide', 'Mean correct RT (ms)'; 'muW', '\mu (ms)'; 'sigW', '\sigma (ms)'; 'tauW', '\tau (ms)'};
row2 = {'pctOver2500', 'Correct RT \geq 2500 ms (%)'; 'mu25', '\mu (ms), RT < 2500'; 'sig25', '\sigma (ms), RT < 2500'; 'tau25', '\tau (ms), RT < 2500'};
for m = 1:5
    ax = subplot(2, 5, m);
    dotPanel(ax, T, row1{m, 1}, gMask, groupLabels, groupColors, row1{m, 2}, nPermMax);
end
for m = 1:4
    ax = subplot(2, 5, 5 + m);
    dotPanel(ax, T, row2{m, 1}, gMask, groupLabels, groupColors, row2{m, 2}, nPermMax);
end
ax = subplot(2, 5, 10); hold(ax, 'on');
xx = 0:10:5000;
for g = 1:2
    pdfG = exp(exgLogPdf(xx, mean(T.muW(gMask{g}), 'omitnan'), mean(T.sigW(gMask{g}), 'omitnan'), mean(T.tauW(gMask{g}), 'omitnan')));
    plot(ax, xx, pdfG * 1000, 'LineWidth', 2.5, 'Color', groupColors{g}, 'DisplayName', groupLabels{g});
end
xline(ax, rtCutoffRhythm, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
xlabel(ax, 'RT (ms)'); ylabel(ax, 'Density (per s)');
title(ax, 'ex-G with group mean \mu, \sigma, \tau', 'FontWeight', 'normal', 'FontSize', 10);
legend(ax, 'Box', 'off'); styleAx(ax);
sgtitle(fig1, sprintf('RT and ex-Gaussian (top: correct RT < %d ms, bottom: < %d ms)', rtCutoffExg, rtCutoffRhythm));
saveas(fig1, fullfile(outDir, 'A14_Fig1_RT_exGaussian.png'));

% ---- Fig 2: learning (1st vs 2nd half of each set) ----
fig2 = figure('Name', 'A14 Fig2 First vs second half', 'Color', 'w', 'Position', [60 80 1550 360]);
hl = {'accH1', 'accH2', 'Accuracy (%)'; 'meanRTH1', 'meanRTH2', 'Mean correct RT (ms)'; ...
      'muH1', 'muH2', '\mu (ms)'; 'sigH1', 'sigH2', '\sigma (ms)'; 'tauH1', 'tauH2', '\tau (ms)'};
for m = 1:5
    ax = subplot(1, 5, m);
    pairedPanel(ax, T, hl{m, 1}, hl{m, 2}, gMask, groupLabels, groupColors, {'1st half', '2nd half'}, hl{m, 3}, m == 1);
end
sgtitle(fig2, 'Change within each set (1st vs 2nd half), ex-Gaussian on correct RT < 10 s');
saveas(fig2, fullfile(outDir, 'A14_Fig2_FirstSecondHalf.png'));

% ---- Fig 3: rhythm ----
fig3 = figure('Name', 'A14 Fig3 Rhythm', 'Color', 'w', 'Position', [80 100 900 360]);
rl = {'peakF', 'Peak frequency (Hz)'; 'peakZ', 'Peak z'; 'cycles', 'Cycles per RT'};
for m = 1:3
    ax = subplot(1, 3, m);
    dotPanel(ax, T, rl{m, 1}, gMask, groupLabels, groupColors, rl{m, 2}, nPermMax);
    if strcmp(rl{m, 1}, 'peakZ'), yline(ax, significantline, '--', 'Color', [0.5 0.5 0.5]); end
end
sgtitle(fig3, 'Behavioral rhythm (4-13 Hz) of correct RTs < 2500 ms');
saveas(fig3, fullfile(outDir, 'A14_Fig3_Rhythm.png'));

% ---- Fig 4: phase concentration early vs late ----
fig4 = figure('Name', 'A14 Fig4 Phase early vs late', 'Color', 'w', 'Position', [100 60 900 700]);
pl = {'selfE_cos', 'selfL_cos', 'Mean cos (phase 0)', 'Self (A8 method)';
      'selfE_R',   'selfL_R',   'R (any phase)',      'Self (A8 method)';
      'looE_cos',  'looL_cos',  'Mean cos (phase 0)', 'Leave-one-out';
      'looE_R',    'looL_R',    'R (any phase)',      'Leave-one-out'};
for m = 1:4
    ax = subplot(2, 2, m);
    pairedPanel(ax, T, pl{m, 1}, pl{m, 2}, gMask, groupLabels, groupColors, {'Early 30', 'Late 30'}, pl{m, 3}, m == 1);
    yline(ax, 0, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    title(ax, pl{m, 4}, 'FontWeight', 'normal');
end
sgtitle(fig4, 'Phase concentration of correct reactions (per participant)');
saveas(fig4, fullfile(outDir, 'A14_Fig4_PhaseEarlyLate.png'));

% ---- Fig 5: polar histograms (LOO), pooled per group ----
fig5 = figure('Name', 'A14 Fig5 Phase polar (LOO)', 'Color', 'w', 'Position', [120 80 760 700]);
binEdges = linspace(-pi, pi, nBins + 1);
pf = {'looE', 'Early 30'; 'looL', 'Late 30'};
for g = 1:2
    for q = 1:2
        pax = subplot(2, 2, (g - 1) * 2 + q, polaraxes);
        th = vertcat(Ph(gMask{g}).(pf{q, 1}));
        if isempty(th), continue; end
        polarhistogram(pax, th, binEdges, 'FaceColor', groupColors{g}, 'FaceAlpha', 0.6, 'EdgeColor', 'w');
        hold(pax, 'on');
        c = circStats(th);
        rmax = max(histcounts(th, binEdges));
        polarplot(pax, [c.mPhase c.mPhase], [0 rmax * c.R], 'k-', 'LineWidth', 2);   % 長さ = R x 最大ビン
        pax.ThetaZeroLocation = 'right';
        title(pax, sprintf('%s, %s (n = %d)\nmean cos = %.2f, V-test p = %s', groupLabels{g}, pf{q, 2}, c.n, c.meanCos, fmtP(c.p)), ...
            'FontWeight', 'normal', 'FontSize', 10);
    end
end
sgtitle(fig5, 'Phase of correct reactions (leave-one-out reference), 0 = peak');
saveas(fig5, fullfile(outDir, 'A14_Fig5_PhasePolar_LOO.png'));

% ---- Fig 6: correct vs incorrect ----
fig6 = figure('Name', 'A14 Fig6 Correct vs incorrect phase', 'Color', 'w', 'Position', [140 100 1300 380]);
ctrs = (binEdges(1:end-1) + binEdges(2:end)) / 2;
for g = 1:2
    ax = subplot(1, 3, g); hold(ax, 'on');
    thC = vertcat(Ph(gMask{g}).looAll);
    thI = vertcat(Ph(gMask{g}).inc);
    yline(ax, 0, 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
    if ~isempty(thC)
        cC = circStats(thC);
        plot(ax, ctrs, 100 * (histcounts(thC, binEdges) / numel(thC) - 1 / nBins), '-o', 'LineWidth', 2, ...
            'Color', groupColors{g}, 'MarkerFaceColor', groupColors{g}, ...
            'DisplayName', sprintf('Correct (n = %d), p = %s', cC.n, fmtP(cC.p)));
    end
    if ~isempty(thI)
        cI = circStats(thI);
        plot(ax, ctrs, 100 * (histcounts(thI, binEdges) / numel(thI) - 1 / nBins), '--s', 'LineWidth', 2, ...
            'Color', groupColors{g} * 0.6, 'DisplayName', sprintf('Incorrect (n = %d), p = %s', cI.n, fmtP(cI.p)));
    end
    xlim(ax, [-pi pi]); xticks(ax, [-pi -pi/2 0 pi/2 pi]); xticklabels(ax, {'-\pi', '-\pi/2', '0', '\pi/2', '\pi'});
    xlabel(ax, 'Phase of response (rad)'); ylabel(ax, 'Deviation from uniform (% of trials)');
    title(ax, groupLabels{g}, 'FontWeight', 'normal'); legend(ax, 'Box', 'off', 'Location', 'south'); styleAx(ax);
end
ax = subplot(1, 3, 3);
pairedPanel(ax, T, 'looAll_cos', 'inc_cos', gMask, groupLabels, groupColors, {'Correct', 'Incorrect'}, 'Mean cos (phase 0)', true);
yline(ax, 0, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
title(ax, sprintf('Per participant (>= %d incorrect)', minIncorrect), 'FontWeight', 'normal');
sgtitle(fig6, 'Correct (leave-one-out) vs incorrect reactions');
saveas(fig6, fullfile(outDir, 'A14_Fig6_CorrectIncorrect.png'));

%% ===== 5. Save ==========================================================
writetable(T, fullfile(outDir, 'A14_participant_table.csv'));
save(fullfile(outDir, 'A14_Discussion_results.mat'), 'T', 'Ph', 'G', 'W', 'pooled', 'plist');

%% ===== 6. Short summary to share ========================================
fprintf('\n%s\n SUMMARY TO SHARE (copy from here)\n%s\n', sepLine, sepLine);
fprintf('n: Young %d (age %.1f +/- %.1f), Old %d (age %.1f +/- %.1f)\n', sum(isY), mean(T.age(isY)), std(T.age(isY)), ...
    sum(isO), mean(T.age(isO)), std(T.age(isO)));
fprintf('Rows per set: Young %s, Old %s\n', mat2str(round(unique(T.rowsPerSet(isY)))'), mat2str(round(unique(T.rowsPerSet(isO)))'));
sumList = {'acc', 'meanRTwide', 'pctOver2500', 'muW', 'sigW', 'tauW', 'tau25', 'peakF', 'peakZ', 'cycles', 'looAll_cos', 'inc_cos'};
for m = 1:numel(sumList)
    f = sumList{m};
    fprintf('%-12s Young %8.2f | Old %8.2f | g = %5.2f | p = %s\n', f, G.(f).young, G.(f).old, G.(f).g, fmtP(G.(f).p));
end
for m = 1:size(pairList, 1)
    f1 = pairList{m, 1};
    fprintf('%-10s->2nd  Young %7.2f -> %7.2f (p %s) | Old %7.2f -> %7.2f (p %s) | inter. p %s\n', f1, ...
        W.(f1).Young.first, W.(f1).Young.second, fmtP(W.(f1).Young.p), ...
        W.(f1).Old.first, W.(f1).Old.second, fmtP(W.(f1).Old.p), fmtP(W.(f1).pInteraction));
end
for g = 1:2
    P = pooled.(groupLabels{g});
    fprintf('Pooled %-5s: Early(LOO) cos %.2f p %s | Late(LOO) cos %.2f p %s | Early(self) p %s | Late(self) p %s | Incorrect cos %.2f p %s\n', ...
        groupLabels{g}, P.looE.meanCos, fmtP(P.looE.p), P.looL.meanCos, fmtP(P.looL.p), ...
        fmtP(P.selfE.p), fmtP(P.selfL.p), P.inc.meanCos, fmtP(P.inc.p));
end
fprintf('%s\n', sepLine);


%% ######################## LOCAL FUNCTIONS ##############################
function R = emptyResult()
f = {'acc','nTrials','rowsPerSet','nCorWide','nCor25','nInc25','pctOver2500','pctOverWide', ...
     'meanRTwide','medRTwide','meanRT2500','IES','muW','sigW','tauW','mu25','sig25','tau25', ...
     'accH1','accH2','meanRTH1','meanRTH2','muH1','sigH1','tauH1','muH2','sigH2','tauH2', ...
     'peakZ','peakF','isSig','cycles', ...
     'selfE_cos','selfE_R','selfL_cos','selfL_R','looE_cos','looE_R','looE_V','looE_p','nEarly', ...
     'looL_cos','looL_R','looL_V','looL_p','nLate','looAll_cos','looAll_R','looAll_p', ...
     'inc_cos','inc_R','inc_p'};
R = struct('group', '', 'name', '', 'age', NaN);
for k = 1:numel(f), R.(f{k}) = NaN; end
end

function [sets, nRows] = loadParticipant(pdir, wmload, nSets, rtCol, minRowsColorCheck)
% A8 と同じ読込・warm-up 処理。sets{s} = [正誤, RT(ms), 色]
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
th = th(:); n = numel(th);
c = struct('n', n, 'meanCos', NaN, 'R', NaN, 'mPhase', NaN, 'V', NaN, 'p', NaN);
if n == 0, return; end
z = mean(exp(1i * th));
c.meanCos = mean(cos(th));
c.R = abs(z); c.mPhase = angle(z);
c.V = sum(cos(th));                       % CircStat circ_vtest と同じ V
c.p = 0.5 * erfc(c.V * sqrt(2 / n) / sqrt(2));
end

function [p, g, d] = permTwoSample(x, y, nPermMax)
% d = mean(y) - mean(x); 両側の正確な並べ替え検定と Hedges' g
x = x(:); y = y(:); x = x(~isnan(x)); y = y(~isnan(y));
nx = numel(x); ny = numel(y); N = nx + ny;
p = NaN; g = NaN; d = NaN;
if nx < 1 || ny < 1, return; end
d = mean(y) - mean(x);
if nx >= 2 && ny >= 2
    sp = sqrt(((nx - 1) * var(x) + (ny - 1) * var(y)) / (N - 2));
    g = d / sp * (1 - 3 / (4 * N - 9));
end
if nx < 2 || ny < 2, return; end
pool = [x; y];
if nchoosek(N, ny) <= nPermMax
    C = nchoosek(1:N, ny);
else
    C = zeros(nPermMax, ny);
    for k = 1:nPermMax, r = randperm(N); C(k, :) = r(1:ny); end
end
dp = zeros(size(C, 1), 1);
for k = 1:size(C, 1)
    m = false(N, 1); m(C(k, :)) = true;
    dp(k) = mean(pool(m)) - mean(pool(~m));
end
p = mean(abs(dp) >= abs(d) - 1e-12);
end

function [p, dm] = signFlip(a, b)
% 対応のあるデータの正確な符号反転検定 (b - a), 両側
d = b(:) - a(:); d = d(~isnan(d)); n = numel(d);
p = NaN; dm = NaN;
if n < 2, return; end
dm = mean(d);
if n <= 16
    S = 1 - 2 * (dec2bin(0:2^n - 1, n) == '1');
else
    S = 1 - 2 * (rand(20000, n) > 0.5);
end
p = mean(abs(mean(S .* d', 2)) >= abs(dm) - 1e-12);
end

function dotPanel(ax, T, field, gMask, labels, cols, ylab, nPermMax)
hold(ax, 'on');
vals = cell(1, 2);
for g = 1:2
    v = T.(field)(gMask{g}); v = v(~isnan(v)); vals{g} = v;
    if isempty(v), continue; end
    m = mean(v);
    bar(ax, g, m, 0.6, 'FaceColor', cols{g}, 'FaceAlpha', 0.25, 'EdgeColor', cols{g}, 'LineWidth', 1.5);
    if numel(v) > 1
        errorbar(ax, g, m, std(v) / sqrt(numel(v)), 'k', 'LineWidth', 1.5, 'CapSize', 8);
        jit = linspace(-0.15, 0.15, numel(v));
    else
        jit = 0;
    end
    scatter(ax, g + jit, v, 40, cols{g}, 'filled', 'MarkerEdgeColor', 'k');
end
[p, gg] = permTwoSample(vals{1}, vals{2}, nPermMax);
xlim(ax, [0.3 2.7]); xticks(ax, [1 2]); xticklabels(ax, labels);
ylabel(ax, ylab);
title(ax, sprintf('g = %.2f, p = %s', gg, fmtP(p)), 'FontWeight', 'normal', 'FontSize', 10);
styleAx(ax);
end

function pairedPanel(ax, T, f1, f2, gMask, labels, cols, xlabs, ylab, showLegend)
hold(ax, 'on');
offs = [-0.07 0.07]; h = gobjects(1, 2);
for g = 1:2
    a = T.(f1)(gMask{g}); b = T.(f2)(gMask{g});
    ok = ~isnan(a) & ~isnan(b); a = a(ok); b = b(ok);
    for k = 1:numel(a)
        plot(ax, [1 2] + offs(g), [a(k) b(k)], '-o', 'Color', [cols{g} 0.35], 'LineWidth', 1, ...
            'MarkerSize', 4, 'MarkerFaceColor', cols{g}, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
    end
    if ~isempty(a)
        h(g) = plot(ax, [1 2] + offs(g), [mean(a) mean(b)], '-o', 'Color', cols{g}, 'LineWidth', 3, ...
            'MarkerSize', 8, 'MarkerFaceColor', cols{g}, 'DisplayName', sprintf('%s (n = %d)', labels{g}, numel(a)));
    end
end
xlim(ax, [0.6 2.4]); xticks(ax, [1 2]); xticklabels(ax, xlabs);
ylabel(ax, ylab);
if showLegend
    ok = isgraphics(h);
    if any(ok), legend(ax, h(ok), 'Box', 'off', 'Location', 'best'); end
end
styleAx(ax);
end

function styleAx(ax)
ax.LineWidth = 1.5; ax.TickDir = 'out'; ax.FontName = 'Arial'; ax.FontSize = 11; box(ax, 'off');
end

function s = fmtP(p)
if isnan(p), s = 'n/a';
elseif p < 0.001, s = '<.001';
else, s = sprintf('%.3f', p);
end
end

function s = msd(v)
v = v(~isnan(v));
if isempty(v), s = 'n/a'; return; end
s = sprintf('%.2f (%.2f)', mean(v), std(v));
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
