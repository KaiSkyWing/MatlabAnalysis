% A10_ColorAnalysis3 - Per-trial response phase, by color (ter Wal et al. 2021 method)
% -------------------------------------------------------------------------
% Change from A10_ColorAnalysis2
%   A10_ColorAnalysis2 read each trial's phase from ONE reference wave
%   (RT_TFM_v2 'wavenow': 50 ms rectangular-kernel density after rmoutliers)
%   that also contained the trial itself. A trial adds a bump at its own RT,
%   which biases its phase toward 0 deg (Peak).
%   This script computes the phase as in ter Wal et al. (2021, Nat Commun),
%   Methods "RT analysis: phase of response" (same implementation as A12_RTPhase):
%
% Phase definition
%   1. Peak frequency: RT_TFM_v2 peakf_z on all correct nonsuccessive RTs
%      (all sets, all colors; one value per participant)
%   2. Reference trace: each reference RT -> Gaussian kernel
%      (sigma = 1/8 of one cycle = 1000/(8*peakf_z) ms), summed
%   3. 2nd-order Butterworth band-pass, peakf_z +/- 0.5 Hz (filtfilt)
%      -> Hilbert transform -> Peak = 0 deg, Trough = +/-180 deg
%   4. Correct trial  : phase at its RT on the trace built from all OTHER
%                       correct trials (leave-one-out)
%      Incorrect trial: phase at its RT on the trace built from ALL correct trials
%   Reference trials = correct nonsuccessive, 0 < RT < rt_max.
%   Phases are given to nonsuccessive trials only (correct and incorrect).
%
% referenceScope
%   'all'   : reference built from all colors, all sets (recommended;
%             the participant's oscillation, then split by color for display)
%   'color' : reference built separately for each color (all sets pooled),
%             LOO within that color. Few trials per color -> noisy reference.
%
% Output (ColorPhase_terWal folder)
%   ColorPhase_<subject>_Reference.png : reference trace, filtered wave, phase histograms
%   ColorPhase_<subject>_Set<k>.png    : rows = all colors / each color; columns = Phase, RT, Accuracy
%   ColorPhase_<subject>_Set<k>_RTLegend.png : legend of the per-color RT panels (shown in its own window)
%   ColorPhase_<subject>_terWal_Set<k>.png : ter Wal et al. (2021) Fig. 4 style, one figure per set,
%                                        all colors + each color of that set: deviation of the phase histogram from
%                                        uniform, correct (green, LOO) vs incorrect (purple),
%                                        V-test around 0 deg, permutation test of V_correct - V_incorrect
%                                        (correct/incorrect labels shuffled within each color of the set)
%   ColorPhase_<subject>_Progress.png  : ter Wal phase across Trial Progress (Set1-3 pooled),
%                                        rows = all colors / each color;
%                                        col 1 = phase of each trial vs progress,
%                                        col 2 = mean cos(phase) (= V/n, moving window) and
%                                                V-test per progress bin,
%                                        col 3 = deviation from uniform per progress bin
% -------------------------------------------------------------------------
close all;
clear;

wmload            = 5;
pair_number       = 5;
reactionTimeColumn = 2;     % RT column (same as A9)
significantline   = -Inf;   % peak_z threshold (-Inf = include everyone)
rt_max            = 2500;   % RT upper limit [ms]
bp_halfwidth      = 0.5;    % band-pass = peakf_z +/- bp_halfwidth [Hz] (ter Wal: 1 Hz wide)
min_rts_for_tfm   = 30;     % minimum number of RTs for RT_TFM_v2
referenceScope    = 'all';  % 'all' (all colors) or 'color' (each color separately)
min_ref_trials    = 10;     % minimum correct trials to build a reference (per scope group)
showErrorPhase    = true;   % also plot incorrect nonsuccessive trials (x) in Phase panels
nPerm             = 500;    % permutations (correct/incorrect label shuffle) for the ter Wal figure
nBins             = 12;     % phase bins for the ter Wal figure (12 = 30 deg; A12 uses 18)
nProgressBins     = 3;      % Trial Progress bins for the Progress figure (3 = early / middle / late)
cosWindow         = 10;     % moving window [correct trials] for mean cos(phase) in the Progress figure
accuracyWindow    = 5;    % moving-average window for Accuracy [trials]
phaseDotAlpha     = 1;    % opacity of nonsuccessive dots in Phase panels (0 = invisible, 1 = solid)

% -------------------------------------------------------------------------
% 1. Setup & Paths
% -------------------------------------------------------------------------
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/exgfit.m'));
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/exgauss'));
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/functions'));

if isfile('darktones.mat'),     load('darktones.mat');     end
if isfile('freqpositions.mat'), load('freqpositions.mat'); end
if isfolder('EEGfolder'),        addpath(genpath('EEGfolder')); end

niteration = 500;
lwin       = 50;
timewidth  = 1:rt_max;
plotyn     = 0;

outputDirectory = 'ColorPhase_terWal';
if ~ismember(referenceScope, {'all', 'color'})
    error('referenceScope must be ''all'' or ''color''.');
end
if ~isfolder(outputDirectory)
    mkdir(outputDirectory);
end

% Plot color for each color index in the data (0-7). Row = index + 1.
colorPalette = [
    0.90 0.10 0.10;   % 0 (1st): red
    0.10 0.30 0.90;   % 1 (2nd): blue
    0.10 0.65 0.20;   % 2 (3rd): green
    0.95 0.85 0.10;   % 3 (4th): yellow
    0.90 0.10 0.80;   % 4 (5th): magenta
    0.10 0.80 0.85;   % 5 (6th): cyan
    1.00 0.55 0.00;   % 6 (7th): orange
    0.50 0.15 0.65];  % 7 (8th): purple
colorNames = {'red', 'blue', 'green', 'yellow', 'magenta', 'cyan', 'orange', 'purple'};
getColor = @(cid) colorPalette(mod(round(cid), size(colorPalette, 1)) + 1, :);
getColorName = @(cid) colorNames{mod(round(cid), numel(colorNames)) + 1};

% -------------------------------------------------------------------------
% 2. Dataset / participant selection
% -------------------------------------------------------------------------
datasetOptions = {
    {'Datas1', 'Datas2', 'Datas3', 'Datas4'}, ...
    {'Datas5'}, ...
    {'DatasOld'}, ...
    {'DatasYoung'}, ...
    {'DatasYoungPrev'}, ...
    {'DatasYoungAfter'}, ...
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5', 'DatasOld', 'DatasYoung'}, ...
    {'SelectedIndividuals'}
};
datasetLabels = {
    'Datas1, Datas2, Datas3, Datas4', ...
    'Datas5', ...
    'DatasOld', ...
    'DatasYoung', ...
    'DatasYoungPrev', ...
    'DatasYoungAfter', ...
    'Individual (1 participant)', ...
    'SelectedIndividuals (choose folder)'
};
individualDataset = 7;
selectedIndividualsDataset = 8;

[selectedDataset, ok] = listdlg( ...
    'PromptString', 'Select dataset to analyze', ...
    'SelectionMode', 'single', ...
    'ListString', datasetLabels, ...
    'ListSize', [300 160]);
if ok == 0
    error('No dataset selected. Aborting.');
end
data_dirs = datasetOptions{selectedDataset};
selectedParticipant = '';

if selectedDataset == selectedIndividualsDataset
    selectedIndividualsDir = uigetdir(pwd, ...
        'Select directory containing individual participant folders');
    if isequal(selectedIndividualsDir, 0)
        error('No directory selected. Aborting.');
    end
    data_dirs = {selectedIndividualsDir};
elseif selectedDataset == individualDataset
    participant_names = {};
    participant_data_dirs = {};
    participant_labels = {};
    for dir_idx = 1:numel(data_dirs)
        if ~isfolder(data_dirs{dir_idx})
            continue;
        end
        entries = dir(data_dirs{dir_idx});
        participant_dirs = entries([entries.isdir] & ~ismember({entries.name}, {'.', '..'}));
        for participant_idx = 1:numel(participant_dirs)
            participant_names{end+1} = participant_dirs(participant_idx).name; %#ok<SAGROW>
            participant_data_dirs{end+1} = data_dirs{dir_idx}; %#ok<SAGROW>
            participant_labels{end+1} = sprintf('%s / %s', ...
                data_dirs{dir_idx}, participant_dirs(participant_idx).name); %#ok<SAGROW>
        end
    end
    if isempty(participant_names)
        error('No participant directories found.');
    end
    [selectedParticipantIndex, participantOk] = listdlg( ...
        'PromptString', 'Select participant to analyze', ...
        'SelectionMode', 'single', ...
        'ListString', participant_labels, ...
        'ListSize', [350 400]);
    if participantOk == 0
        error('No participant selected. Aborting.');
    end
    selectedParticipant = participant_names{selectedParticipantIndex};
    data_dirs = {participant_data_dirs{selectedParticipantIndex}};
end

% Show figures for a single participant; otherwise save only
showFigures = ~isempty(selectedParticipant);
if showFigures
    figVisible = 'on';
else
    figVisible = 'off';
end

% -------------------------------------------------------------------------
% 3. Main Processing Loop
% -------------------------------------------------------------------------
nIncluded = 0;
for dir_idx = 1:length(data_dirs)
    current_data_dir = data_dirs{dir_idx};
    if ~isfolder(current_data_dir)
        continue;
    end

    subj_entries = dir(current_data_dir);
    subj_dirs = subj_entries([subj_entries.isdir] & ~ismember({subj_entries.name}, {'.', '..'}));

    for s_idx = 1:length(subj_dirs)
        subj_name = subj_dirs(s_idx).name;
        if ~isempty(selectedParticipant) && ~strcmp(subj_name, selectedParticipant)
            continue;
        end
        subj_path = fullfile(current_data_dir, subj_name);
        subj_display = strrep(subj_name, '_', ' ');
        subj_file = regexprep(subj_name, '[^A-Za-z0-9_-]', '_');

        % ---------- 3-1. Load each set ----------
        cues_post_per_set = cell(1, 3);
        all_rtdiff_cor = [];

        for setn = 1:3
            csv_candidates = dir(fullfile(subj_path, '*.csv'));
            matched_file = '';
            for f = 1:length(csv_candidates)
                fn = lower(csv_candidates(f).name);
                if contains(fn, sprintf('pair%d', pair_number)) && ...
                        contains(fn, sprintf('set%d', setn))
                    matched_file = fullfile(subj_path, csv_candidates(f).name);
                    break;
                end
            end
            if isempty(matched_file)
                continue;
            end

            try
                opts = detectImportOptions(matched_file);
                raw = table2array(readtable(matched_file, opts));
            catch
                raw = readmatrix(matched_file);
            end
            if size(raw, 2) < reactionTimeColumn
                warning('%s does not contain RT column %d. Skipping.', ...
                    matched_file, reactionTimeColumn);
                continue;
            end

            raw(any(isnan(raw(:, 1:3)), 2), :) = [];
            n_raw = size(raw, 1);
            if n_raw < 10, continue; end

            % Warm-up complete check (use trials after every color has appeared)
            all_colors = raw(:, 3);
            unique_identifiers = unique(all_colors(~isnan(all_colors)));
            if length(unique_identifiers) > wmload
                unique_identifiers = unique_identifiers(1:wmload);
            end
            appeared_map = containers.Map('KeyType', 'double', 'ValueType', 'logical');
            for uid = unique_identifiers'
                appeared_map(uid) = false;
            end
            completeidx = 0;
            for i = 1:n_raw
                if isKey(appeared_map, raw(i, 3))
                    appeared_map(raw(i, 3)) = true;
                end
                if all(cell2mat(appeared_map.values))
                    completeidx = i;
                    break;
                end
            end
            if completeidx == 0, continue; end

            cues_post = raw(completeidx:end, :);
            cues_post_per_set{setn} = cues_post;

            % Nonsuccessive, correct, 0 < RT < rt_max (RTs for frequency analysis)
            is_switch = [true; cues_post(2:end, 3) ~= cues_post(1:end-1, 3)];
            rt_now = cues_post(:, reactionTimeColumn);
            valid_mask = is_switch & cues_post(:, 1) == 1 & rt_now > 0 & rt_now < rt_max;
            all_rtdiff_cor = [all_rtdiff_cor; rt_now(valid_mask)]; %#ok<AGROW>

            % Valid trial count per color
            fprintf('--- %s | Set %d (total valid: %d) ---\n', subj_name, setn, sum(valid_mask));
            for c_id = unique(cues_post(:, 3))'
                fprintf('   Color %g (%s): valid trials = %2d\n', ...
                    c_id, getColorName(c_id), sum(valid_mask & cues_post(:, 3) == c_id));
            end
        end

        if length(all_rtdiff_cor) < min_rts_for_tfm
            fprintf('[Skip] %s: valid RT = %d (< %d)\n', subj_name, ...
                length(all_rtdiff_cor), min_rts_for_tfm);
            continue;
        end

        % ---------- 3-2. Distribution oscillation (one per participant, all sets/colors) ----------
        try
            [~,~,~,~,~,~,~,~,~,~,~,~,~,~,~,~, peak_z, peakf_z, ~] = ...
                RT_TFM_v2(all_rtdiff_cor, niteration, lwin, timewidth, plotyn);
        catch ME
            fprintf('Error in RT_TFM_v2 for %s: %s\n', subj_name, ME.message);
            continue;
        end
        if peak_z <= significantline
            fprintf('[Non-sig] %s: peak_z = %.2f\n', subj_name, peak_z);
            continue;
        end
        fprintf('[Included] %s: peak_z = %.2f at %.2f Hz\n', subj_name, peak_z, peakf_z);

        % ---------- 3-3. Per-trial table (phases filled in 3-4) ----------
        T = table();
        for setn = 1:3
            cues_post = cues_post_per_set{setn};
            if isempty(cues_post), continue; end
            n_tr = size(cues_post, 1);

            rt_now = cues_post(:, reactionTimeColumn);
            is_switch = [true; cues_post(2:end, 3) ~= cues_post(1:end-1, 3)];
            correct = cues_post(:, 1) == 1;
            inRange = rt_now > 0 & rt_now < rt_max;
            phase_valid = is_switch & correct & inRange;    % correct nonsuccessive (reference + LOO phase)
            err_valid   = is_switch & ~correct & inRange;   % incorrect nonsuccessive (phase vs all correct)

            % Trial Progress [%]: within the set, and within each color of the set
            % (same definitions as the x axes of the Set figures)
            prog_set = (1:n_tr)' / n_tr * 100;
            prog_color = nan(n_tr, 1);
            for c_id = unique(cues_post(:, 3))'
                ic = find(cues_post(:, 3) == c_id);
                prog_color(ic) = (1:numel(ic))' / numel(ic) * 100;
            end

            Tset = table( ...
                repmat({subj_name}, n_tr, 1), repmat(setn, n_tr, 1), (1:n_tr)', ...
                cues_post(:, 3), correct, rt_now, is_switch, phase_valid, err_valid, nan(n_tr, 1), ...
                prog_set, prog_color, ...
                'VariableNames', {'Subject', 'Set', 'TrialNo', 'Color', 'Correct', ...
                'RT', 'IsSwitch', 'PhaseValid', 'ErrValid', 'PhaseDeg', 'ProgSet', 'ProgColor'});
            T = [T; Tset]; %#ok<AGROW>
        end

        % ---------- 3-4. Phase (ter Wal et al. 2021): LOO for correct, all-correct reference for incorrect ----------
        switch referenceScope
            case 'all'
                groupMasks = {true(height(T), 1)};
                groupNames = {'all colors'};
            case 'color'
                uc = unique(T.Color)';
                groupMasks = arrayfun(@(c) T.Color == c, uc, 'UniformOutput', false);
                groupNames = arrayfun(@(c) sprintf('color %g', c), uc, 'UniformOutput', false);
        end
        for g = 1:numel(groupMasks)
            mC = groupMasks{g} & T.PhaseValid;
            mE = groupMasks{g} & T.ErrValid;
            if sum(mC) < min_ref_trials
                fprintf('   [No phase] %s, %s: correct trials = %d (< %d)\n', ...
                    subj_name, groupNames{g}, sum(mC), min_ref_trials);
                continue;
            end
            [phC, phE] = phasesCorInc(T.RT(mC), T.RT(mE), peakf_z, timewidth, 1000, bp_halfwidth);
            T.PhaseDeg(mC) = rad2deg(phC);
            T.PhaseDeg(mE) = rad2deg(phE);
        end
        % Trials without a phase (group skipped) are treated as invalid
        T.PhaseValid = T.PhaseValid & ~isnan(T.PhaseDeg);
        T.ErrValid   = T.ErrValid & ~isnan(T.PhaseDeg);

        % ---------- 3-5. Phase reference figure (reference from all correct, all colors) ----------
        refRT = T.RT(T.IsSwitch & T.Correct & T.RT > 0 & T.RT < rt_max);
        [refTrace, refWave] = referenceTrace(refRT, peakf_z, timewidth, 1000, bp_halfwidth);
        plotPhaseReference(refTrace, refWave, refRT, ...
            T.PhaseDeg(T.PhaseValid), T.PhaseDeg(T.ErrValid), ...
            subj_display, peakf_z, peak_z, rt_max, referenceScope, figVisible, ...
            fullfile(outputDirectory, sprintf('ColorPhase_%s_Reference.png', subj_file)));

        % ---------- 3-5b. ter Wal et al. (2021) Fig. 4 style, by color, one figure per set ----------
        for setn = 1:3
            if ~any(T.Set == setn), continue; end
            fprintf('\n=== %s : ter Wal phase by color, Set %d (reference: %s) ===\n', ...
                subj_name, setn, referenceScope);
            plotTerWalByColor(T, setn, peakf_z, timewidth, 1000, bp_halfwidth, referenceScope, ...
                nPerm, nBins, getColor, getColorName, subj_display, figVisible, ...
                fullfile(outputDirectory, sprintf('ColorPhase_%s_terWal_Set%d.png', subj_file, setn)));
        end

        % ---------- 3-5c. ter Wal phase across Trial Progress, by color ----------
        fprintf('\n=== %s : ter Wal phase across Trial Progress (correct, Set1-3 pooled) ===\n', subj_name);
        plotPhaseProgress(T, nProgressBins, cosWindow, getColor, getColorName, ...
            subj_display, figVisible, ...
            fullfile(outputDirectory, sprintf('ColorPhase_%s_Progress.png', subj_file)));

        % ---------- 3-6. Per-set, per-color figures ----------
        fprintf('\n=== %s : Peak side = %% of trials with |phase| < 90 deg (first half -> second half of each color''s trials) ===\n', subj_name);
        for setn = 1:3
            Ts = T(T.Set == setn, :);
            if isempty(Ts), continue; end
            plotSetByColor(Ts, setn, subj_display, getColor, getColorName, rt_max, phaseDotAlpha, showErrorPhase, accuracyWindow, figVisible, ...
                fullfile(outputDirectory, sprintf('ColorPhase_%s_Set%d.png', subj_file, setn)));
        end
        nIncluded = nIncluded + 1;
    end
end

if nIncluded == 0
    error('No subjects were included.');
end
fprintf('\nDone! Saved figures for %d participant(s) in %s.\n', ...
    nIncluded, outputDirectory);


% =========================================================================
% Local functions
% =========================================================================
function [pk_early, pk_late, n_valid] = peakHalfFraction(phase_deg)
% % of trials on the Peak side (|phase| < 90 deg) in the first and second half
phase_deg = phase_deg(~isnan(phase_deg));
n_valid = numel(phase_deg);
if n_valid < 2
    pk_early = NaN; pk_late = NaN;
    return;
end
half = floor(n_valid / 2);
pk_early = mean(abs(phase_deg(1:half)) < 90) * 100;
pk_late  = mean(abs(phase_deg(half+1:end)) < 90) * 100;
end

function stylePhaseAxis(ax)
xlim(ax, [0 100]);
ylim(ax, [-180 180]);
yticks(ax, -180:90:180);
yticklabels(ax, {'-180 (T)', '-90', '0 (P)', '90', '180 (T)'});
yline(ax, 0, '-', 'Color', [0.4 0.4 0.4], 'LineWidth', 1);
yline(ax, -90, '--', 'Color', [0.6 0.6 0.6]);
yline(ax, 90, '--', 'Color', [0.6 0.6 0.6]);
grid(ax, 'on');
end

function [b, a, K] = refKernels(refRT, fpeak, tAxis, fs, halfwidth)
% Gaussian kernel per reference RT (sigma = 1/8 of one cycle) -> K [time x trial],
% and 2nd-order Butterworth band-pass fpeak +/- halfwidth (ter Wal et al., 2021)
sigma = 1000 / (8 * fpeak);                        % ms
K = exp(-((tAxis(:) - refRT(:)').^2) / (2 * sigma^2));
[b, a] = butter(2, [fpeak - halfwidth, fpeak + halfwidth] / (fs/2), 'bandpass');
end

function [phCor, phInc] = phasesCorInc(rtCor, rtInc, fpeak, tAxis, fs, halfwidth, fixedTr)
% Correct  : phase on the trace built from all OTHER correct trials (leave-one-out)
% Incorrect: phase on the trace built from ALL correct trials
% The filter is linear, so LOO trace i = full filtered trace - filtered kernel i.
% Phase [rad], 0 = peak of the oscillation. Same as A12_RTPhase.
% fixedTr (optional): band-passed trace of further reference trials that are
% not targets themselves (e.g. the other colors' correct trials).
[b, a, K] = refKernels(rtCor, fpeak, tAxis, fs, halfwidth);
Kf = filtfilt(b, a, K);                            % filter each column (trial)
fullTr = sum(Kf, 2);
if nargin >= 7 && ~isempty(fixedTr)
    fullTr = fullTr + fixedTr(:);
end
phFull = angle(hilbert(fullTr));
phInc = phFull(rtIndex(rtInc, tAxis));
phInc = phInc(:);
phLOO = angle(hilbert(fullTr - Kf));               % column i = trace without trial i
idx = rtIndex(rtCor, tAxis);
phCor = phLOO(sub2ind(size(phLOO), idx(:), (1:numel(idx))'));
end

function [trace, wave] = referenceTrace(refRT, fpeak, tAxis, fs, halfwidth)
% Full reference trace (sum of kernels) and its band-passed version, for display
[b, a, K] = refKernels(refRT, fpeak, tAxis, fs, halfwidth);
trace = sum(K, 2);
wave = filtfilt(b, a, trace);
end

function idx = rtIndex(rt, tAxis)
idx = round(rt(:)) - tAxis(1) + 1;
idx = min(max(idx, 1), numel(tAxis));
end

function [p, V] = vtest0(th)
% V-test around phase 0 (= CircStat circ_vtest); th in rad
th = th(~isnan(th));
n = numel(th);
if n == 0
    p = NaN; V = NaN;
    return;
end
V = sum(cos(th));
u = V * sqrt(2 / n);
p = 0.5 * erfc(u / sqrt(2));
end

function [phC, phE] = phasesForColors(rtCorByColor, rtIncByColor, rtFixed, scope, fpeak, tAxis, fs, halfwidth)
% Phases of the target colors' trials with the same reference rule as the main analysis.
%   scope 'all'  : reference = rtFixed (other colors' correct) + all targets' correct
%   scope 'color': reference = that color's correct only
% rtCorByColor / rtIncByColor : cell arrays, one cell per target color
phC = []; phE = [];
switch scope
    case 'all'
        fixedTr = [];
        if ~isempty(rtFixed)
            [~, fixedTr] = referenceTrace(rtFixed, fpeak, tAxis, fs, halfwidth);
        end
        [phC, phE] = phasesCorInc(vertcat(rtCorByColor{:}), vertcat(rtIncByColor{:}), ...
            fpeak, tAxis, fs, halfwidth, fixedTr);
    case 'color'
        for k = 1:numel(rtCorByColor)
            if isempty(rtCorByColor{k}), continue; end
            [pc, pe] = phasesCorInc(rtCorByColor{k}, rtIncByColor{k}, fpeak, tAxis, fs, halfwidth);
            phC = [phC; pc]; %#ok<AGROW>
            phE = [phE; pe]; %#ok<AGROW>
        end
end
end

function pPerm = permTestColors(T, targetColors, targetSet, fpeak, tAxis, fs, halfwidth, scope, nPerm)
% Permutation test of V_correct - V_incorrect (ter Wal et al., 2021) for the
% trials of targetColors in set targetSet. Correct/incorrect labels are
% shuffled within each color of that set (keeping its numbers of correct and
% incorrect trials), and the phases are recomputed with the same reference
% rule as the main analysis (LOO for the shuffled 'correct'):
%   scope 'all'  : reference = all correct trials (all colors, all sets)
%   scope 'color': reference = that color's correct trials (all sets)
% Correct trials outside the target (other colors / other sets) stay in the
% reference unchanged.
isTarget = ismember(T.Color, targetColors) & T.Set == targetSet;
phCobs = deg2rad(T.PhaseDeg(isTarget & T.PhaseValid));
phEobs = deg2rad(T.PhaseDeg(isTarget & T.ErrValid));
if isempty(phEobs) || isempty(phCobs)
    pPerm = NaN;
    return;
end
[~, vc] = vtest0(phCobs);
[~, ve] = vtest0(phEobs);
VdiffObs = vc - ve;

nT = numel(targetColors);
pool = cell(nT, 1); nC = zeros(nT, 1); fixedTr = cell(nT, 1);
for k = 1:nT
    inK = isTarget & T.Color == targetColors(k);
    mC = inK & T.PhaseValid;
    mE = inK & T.ErrValid;
    pool{k} = [T.RT(mC); T.RT(mE)];
    nC(k) = sum(mC);
    if strcmp(scope, 'color')
        rtFixed = T.RT(T.PhaseValid & ~isTarget & T.Color == targetColors(k));
        if ~isempty(rtFixed)
            [~, fixedTr{k}] = referenceTrace(rtFixed, fpeak, tAxis, fs, halfwidth);
        end
    end
end
fixedAll = [];
if strcmp(scope, 'all')
    rtFixed = T.RT(T.PhaseValid & ~isTarget);
    if ~isempty(rtFixed)
        [~, fixedAll] = referenceTrace(rtFixed, fpeak, tAxis, fs, halfwidth);
    end
end

VdiffShuf = zeros(nPerm, 1);
for it = 1:nPerm
    cc = cell(nT, 1); ee = cell(nT, 1);
    for k = 1:nT
        idx = randperm(numel(pool{k}));
        cc{k} = pool{k}(idx(1:nC(k)));
        ee{k} = pool{k}(idx(nC(k)+1:end));
    end
    if strcmp(scope, 'all')
        [pc, pe] = phasesCorInc(vertcat(cc{:}), vertcat(ee{:}), fpeak, tAxis, fs, halfwidth, fixedAll);
    else
        pc = []; pe = [];
        for k = 1:nT
            if isempty(cc{k}) && isempty(fixedTr{k}), continue; end
            if isempty(cc{k})
                % no correct target trials: incorrect vs fixed reference only
                pk = angle(hilbert(fixedTr{k}));
                pe = [pe; pk(rtIndex(ee{k}, tAxis))]; %#ok<AGROW>
                continue;
            end
            [a1, a2] = phasesCorInc(cc{k}, ee{k}, fpeak, tAxis, fs, halfwidth, fixedTr{k});
            pc = [pc; a1]; %#ok<AGROW>
            pe = [pe; a2]; %#ok<AGROW>
        end
    end
    [~, vc] = vtest0(pc);
    [~, ve] = vtest0(pe);
    VdiffShuf(it) = vc - ve;
end
pPerm = (sum(VdiffShuf >= VdiffObs) + 1) / (nPerm + 1);
end

function plotTerWalByColor(T, setn, fpeak, tAxis, fs, halfwidth, scope, nPerm, nBins, ...
    getColor, getColorName, subj_display, figVisible, outPath)
% ter Wal et al. (2021) Fig. 4 (left panel) style for ONE set: one panel for all
% colors of the set and one per color. A color in one set is treated as a
% different item from the same color in another set.
% Phases are those of the main analysis (T.PhaseDeg); T must hold all sets so
% that the permutation keeps the rest of the reference intact.
col_cor = [0.20 0.63 0.35];   % correct = green
col_inc = [0.55 0.30 0.65];   % incorrect = purple
inSet = T.Set == setn;
colors = unique(T.Color(inSet & (T.PhaseValid | T.ErrValid)))';
nPanels = numel(colors) + 1;
nCols = min(3, nPanels);
nRows = ceil(nPanels / nCols);
edges = linspace(-180, 180, nBins + 1);
ctrs = (edges(1:end-1) + edges(2:end)) / 2;

fh = figure('Name', sprintf('ter Wal phase by color - %s - Set %d', subj_display, setn), 'Visible', figVisible);
set(fh, 'Position', [100, 80, 420 * nCols, 330 * nRows]);

for p = 1:nPanels
    if p == 1
        target = colors;
        ttl = 'All colors';
        ttlCol = [0 0 0];
    else
        target = colors(p - 1);
        ttl = sprintf('Color %g (%s)', target, getColorName(target));
        ttlCol = getColor(target);
    end
    isT = ismember(T.Color, target) & inSet;
    phC = T.PhaseDeg(isT & T.PhaseValid);
    phE = T.PhaseDeg(isT & T.ErrValid);
    [pC, VC] = vtest0(deg2rad(phC));
    [pE, VE] = vtest0(deg2rad(phE));
    pPerm = permTestColors(T, target, setn, fpeak, tAxis, fs, halfwidth, scope, nPerm);

    ax = subplot(nRows, nCols, p); hold on;
    yline(ax, 0, 'Color', [0.6 0.6 0.6], 'LineWidth', 1, 'HandleVisibility', 'off');
    hs = gobjects(0); lgText = {};
    if ~isempty(phC)
        devC = histcounts(phC, edges) - numel(phC) / nBins;
        hs(end+1) = plot(ctrs, devC, '-o', 'LineWidth', 2, 'Color', col_cor, ...
            'MarkerFaceColor', col_cor, 'MarkerSize', 4); %#ok<AGROW>
        lgText{end+1} = sprintf('Correct (n = %d): V = %.1f, %s', numel(phC), VC, starStr(pC)); %#ok<AGROW>
    end
    if ~isempty(phE)
        devE = histcounts(phE, edges) - numel(phE) / nBins;
        hs(end+1) = plot(ctrs, devE, '-o', 'LineWidth', 2, 'Color', col_inc, ...
            'MarkerFaceColor', col_inc, 'MarkerSize', 4); %#ok<AGROW>
        lgText{end+1} = sprintf('Incorrect (n = %d): V = %.1f, %s', numel(phE), VE, starStr(pE)); %#ok<AGROW>
    end
    if ~isempty(hs)
        legend(hs, lgText, 'Location', 'southoutside', 'Box', 'off', 'FontSize', 8);
    end
    xlim(ax, [-180 180]);
    xticks(ax, -180:90:180);
    xticklabels(ax, {'-180 (T)', '-90', '0 (P)', '90', '180 (T)'});
    if p == 1 || mod(p - 1, nCols) == 0
        ylabel(ax, 'Deviation from uniform (count)');
    end
    xlabel(ax, 'Phase of response [deg]');
    title(ax, sprintf('%s: perm p = %.3g', ttl, pPerm), 'Color', ttlCol * 0.85, 'FontWeight', 'normal');
    set(ax, 'TickDir', 'out', 'FontName', 'arial', 'Box', 'off', 'LineWidth', 1.2);

    fprintf('   %-22s | correct n = %3d, V = %6.2f, p = %.3g | incorrect n = %3d, V = %6.2f, p = %.3g | perm p = %.3g\n', ...
        ttl, numel(phC), VC, pC, numel(phE), VE, pE, pPerm);
end

sgtitle(sprintf(['%s | Pair 5 | Set %d | ter Wal et al. 2021 phase (reference: %s, %.2f Hz)\n' ...
    'V-test around 0 deg (Peak); perm = V_{correct} - V_{incorrect}, labels shuffled within color'], ...
    subj_display, setn, scope, fpeak));
saveas(fh, outPath);
if strcmp(figVisible, 'off'), close(fh); end
end

function plotPhaseProgress(T, nProgBins, cosWindow, getColor, getColorName, ...
    subj_display, figVisible, outPath)
% ter Wal phase (correct = LOO, incorrect = vs all correct) across Trial Progress.
% Set1-3 pooled; x = progress within the set (all colors) or within the color.
% Statistics use correct trials only:
%   cos(phase) of one trial is its contribution to the V statistic (V = sum cos),
%   so mean cos(phase) in a window = V/n (1 = all at Peak, -1 = all at Trough).
%   - moving mean over cosWindow correct trials (ordered by progress)
%   - V-test around 0 deg in each progress bin
%   - r = Pearson correlation of cos(phase) with progress (trend test)
nPh = 12;                                    % phase bins (30 deg) for column 3
phEdges = linspace(-180, 180, nPh + 1);
phCtrs = (phEdges(1:end-1) + phEdges(2:end)) / 2;
progEdges = linspace(0, 100, nProgBins + 1);
progCtrs = (progEdges(1:end-1) + progEdges(2:end)) / 2;
if nProgBins == 3
    binNames = {'Early', 'Middle', 'Late'};
else
    binNames = arrayfun(@(b) sprintf('%.0f-%.0f%%', progEdges(b), progEdges(b+1)), ...
        1:nProgBins, 'UniformOutput', false);
end
setMarkers = {'o', 's', '^'};

colors = unique(T.Color(T.PhaseValid | T.ErrValid))';
nRows = numel(colors) + 1;
fh = figure('Name', ['ter Wal phase across progress - ' subj_display], 'Visible', figVisible);
set(fh, 'Position', [100, 50, 1250, 210 * nRows]);

for r = 1:nRows
    if r == 1
        isRow = true(height(T), 1);
        prog = T.ProgSet;
        rowName = 'All colors';
        baseCol = [0.3 0.3 0.3];
        xl = 'Trial Progress, % (set)';
    else
        c = colors(r - 1);
        isRow = T.Color == c;
        prog = T.ProgColor;
        rowName = sprintf('Color %g (%s)', c, getColorName(c));
        baseCol = getColor(c);
        xl = 'Trial Progress, % (this color)';
    end
    mC = isRow & T.PhaseValid;
    mE = isRow & T.ErrValid;
    xC = prog(mC); phC = T.PhaseDeg(mC); setC = T.Set(mC);
    [xC, ord] = sort(xC); phC = phC(ord); setC = setC(ord);
    cosC = cos(deg2rad(phC));

    % ---- Column 1: phase of each trial ----
    ax = subplot(nRows, 3, (r - 1) * 3 + 1); hold on;
    hSet = gobjects(0); setLbl = {};
    for s = 1:3
        ms = setC == s;
        if ~any(ms), continue; end
        if r == 1
            % all-colors row: color = trial color, marker = set
            rowColors = T.Color(mC); rowColors = rowColors(ord);
            dotCol = cell2mat(arrayfun(@(cc) getColor(cc), rowColors(ms), 'UniformOutput', false));
            hSet(end+1) = scatter(xC(ms), phC(ms), 20, dotCol, setMarkers{s}, 'filled'); %#ok<AGROW>
        else
            hSet(end+1) = scatter(xC(ms), phC(ms), 24, baseCol, setMarkers{s}, 'filled', ...
                'MarkerEdgeColor', 'k'); %#ok<AGROW>
        end
        setLbl{end+1} = sprintf('Set %d', s); %#ok<AGROW>
    end
    if any(mE)
        scatter(prog(mE), T.PhaseDeg(mE), 30, [0.5 0.5 0.5], 'x', 'LineWidth', 1.2);
    end
    stylePhaseAxis(ax);
    for b = 2:nProgBins
        xline(ax, progEdges(b), ':', 'Color', [0.5 0.5 0.5]);
    end
    ylabel('Phase [deg]');
    title(sprintf('%s: phase (dot = correct, x = incorrect)', rowName), 'FontWeight', 'normal');
    if ~isempty(hSet) && r == 1
        legend(hSet, setLbl, 'Location', 'eastoutside', 'FontSize', 7);
    end
    if r == nRows || r == 1, xlabel(xl); end

    % ---- Column 2: mean cos(phase) = V/n across progress ----
    ax = subplot(nRows, 3, (r - 1) * 3 + 2); hold on;
    yline(ax, 0, '-', 'Color', [0.6 0.6 0.6]);
    if numel(cosC) >= cosWindow
        yMv = movmean(cosC, cosWindow, 'Endpoints', 'discard');
        xMv = movmean(xC, cosWindow, 'Endpoints', 'discard');
        plot(xMv, yMv, '-', 'Color', [baseCol 0.6], 'LineWidth', 1.5);
    end
    binStr = cell(1, nProgBins);
    for b = 1:nProgBins
        if b == 1
            mb = xC >= progEdges(b) & xC <= progEdges(b+1);
        else
            mb = xC > progEdges(b) & xC <= progEdges(b+1);
        end
        nb = sum(mb);
        [pV, V] = vtest0(deg2rad(phC(mb)));
        if nb >= 2
            mcos = mean(cosC(mb));
            sem = std(cosC(mb)) / sqrt(nb);
            errorbar(progCtrs(b), mcos, sem, 'o', 'Color', baseCol * 0.8, ...
                'MarkerFaceColor', baseCol, 'MarkerSize', 7, 'LineWidth', 1.5, 'CapSize', 4);
            text(progCtrs(b), min(mcos + sem + 0.12, 0.95), starStr(pV), ...
                'HorizontalAlignment', 'center', 'FontSize', 9);
        else
            mcos = NaN;
        end
        binStr{b} = sprintf('%s n=%d', binNames{b}, nb);
        fprintf('   %-22s | %-8s | correct n = %3d, mean cos = %6.3f, V = %6.2f, p = %.3g\n', ...
            rowName, binNames{b}, nb, mcos, V, pV);
    end
    [rr, pr] = corrP(xC, cosC);
    xlim(ax, [0 100]); ylim(ax, [-1 1]); grid on;
    ylabel('mean cos(phase) = V/n');
    title(sprintf('Peak-locking (r = %.2f, p = %.3g)', rr, pr), 'FontWeight', 'normal');
    text(ax, 2, -0.88, strjoin(binStr, ', '), 'FontSize', 7, 'Color', [0.35 0.35 0.35]);
    if r == nRows || r == 1, xlabel(xl); end
    fprintf('   %-22s | trend: r(cos, progress) = %.3f, p = %.3g (n = %d)\n', rowName, rr, pr, numel(cosC));

    % ---- Column 3: deviation from uniform per progress bin ----
    ax = subplot(nRows, 3, (r - 1) * 3 + 3); hold on;
    yline(ax, 0, '-', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
    hB = gobjects(0); lb = {};
    for b = 1:nProgBins
        if b == 1
            mb = xC >= progEdges(b) & xC <= progEdges(b+1);
        else
            mb = xC > progEdges(b) & xC <= progEdges(b+1);
        end
        if sum(mb) < 2, continue; end
        dev = histcounts(phC(mb), phEdges) / sum(mb) - 1 / nPh;   % proportion - uniform
        shade = 0.75 - 0.75 * (b - 1) / max(nProgBins - 1, 1);    % light (early) -> full (late)
        lc = baseCol + (1 - baseCol) * shade;
        hB(end+1) = plot(phCtrs, dev, '-o', 'Color', lc, 'MarkerFaceColor', lc, ...
            'MarkerSize', 3, 'LineWidth', 1.8); %#ok<AGROW>
        lb{end+1} = sprintf('%s (n=%d)', binNames{b}, sum(mb)); %#ok<AGROW>
    end
    xlim(ax, [-180 180]);
    xticks(ax, -180:90:180);
    xticklabels(ax, {'-180 (T)', '-90', '0 (P)', '90', '180 (T)'});
    grid on;
    ylabel('Proportion - uniform');
    title('Deviation from uniform by progress', 'FontWeight', 'normal');
    if ~isempty(hB)
        legend(hB, lb, 'Location', 'eastoutside', 'FontSize', 7);
    end
    if r == nRows || r == 1, xlabel('Phase of response [deg]'); end
end

sgtitle(sprintf(['%s | Pair 5 | Set1-3 pooled | ter Wal et al. 2021 phase across Trial Progress\n' ...
    'Stats on correct trials: mean cos = V/n (1 = Peak-locked), V-test per bin (* p<.05), r = trend'], ...
    subj_display));
saveas(fh, outPath);
if strcmp(figVisible, 'off'), close(fh); end
end

function [r, p] = corrP(x, y)
% Pearson correlation and two-sided p (no Statistics Toolbox)
x = x(:); y = y(:);
ok = ~isnan(x) & ~isnan(y);
x = x(ok); y = y(ok);
n = numel(x);
if n < 4
    r = NaN; p = NaN;
    return;
end
cc = corrcoef(x, y);
r = cc(1, 2);
df = n - 2;
t = r * sqrt(df / max(1 - r^2, eps));
p = betainc(df / (df + t^2), df / 2, 0.5);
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

function plotPhaseReference(refTrace, wave2, rts, phCor, phErr, subj_display, peakf_z, peak_z, ...
    rt_max, referenceScope, figVisible, outPath)
fh = figure('Name', ['Phase reference - ' subj_display], 'Visible', figVisible);
set(fh, 'Position', [100, 100, 1100, 380]);

% Left: summed Gaussian kernels and band-passed wave, Peak (0 deg) / Trough (180 deg)
subplot(1, 2, 1);
t = (1:numel(refTrace))';
yyaxis left
area(t, refTrace, 'FaceColor', [0.5 0.5 0.5], 'FaceAlpha', 0.4, 'EdgeColor', 'k', 'LineWidth', 1.5);
hold on;
yl = ylim;
scatter(rts, yl(1) - 0.08 * diff(yl) + 0.04 * diff(yl) * (rand(size(rts)) - 0.5), ...
    12, 'k', 'filled', 'MarkerFaceAlpha', 0.4);
ylim([yl(1) - 0.15 * diff(yl), yl(2)]);
ylabel(sprintf('Summed Gaussian kernels (\\sigma = %.1f ms)', 1000 / (8 * peakf_z)));
yyaxis right
plot(t, wave2, 'Color', [0.85 0.33 0.10], 'LineWidth', 1.5);
ylabel('Band-passed trace');
pk = find(islocalmax(wave2));
tr = find(islocalmin(wave2));
for k = pk', xline(k, '-', 'Color', [0.55 0.75 0.90]); end
for k = tr', xline(k, ':', 'Color', [0.80 0.45 0.50], 'LineWidth', 1.2); end
xlim([0 rt_max]);
xlabel('RT [ms]');
title(sprintf('%s: %.2f Hz (peak z = %.2f), all correct\nSolid = Peak (0 deg), Dotted = Trough (180 deg)', ...
    subj_display, peakf_z, peak_z));
set(gca, 'TickDir', 'out', 'FontName', 'arial', 'Box', 'off');

% Right: histogram of trial phases (correct = LOO, incorrect = vs all correct)
subplot(1, 2, 2); hold on;
edges = -180:30:180;
histogram(phCor, edges, 'FaceColor', [0.20 0.63 0.35], 'FaceAlpha', 0.6);
if ~isempty(phErr)
    histogram(phErr, edges, 'FaceColor', [0.55 0.30 0.65], 'FaceAlpha', 0.6);
end
[pC, VC] = vtest0(deg2rad(phCor));
[pE, VE] = vtest0(deg2rad(phErr));
lgText = {sprintf('Correct (LOO), n = %d, V = %.1f, p = %.3g', numel(phCor), VC, pC)};
if ~isempty(phErr)
    lgText{end+1} = sprintf('Incorrect, n = %d, V = %.1f, p = %.3g', numel(phErr), VE, pE);
end
legend(lgText, 'Location', 'southoutside', 'FontSize', 8);
xlim([-180 180]);
xticks(-180:90:180);
xticklabels({'-180 (T)', '-90', '0 (P)', '90', '180 (T)'});
xlabel('Phase [deg]');
ylabel('Count');
title(sprintf('All colors, all sets (reference: %s)', referenceScope));
grid on;
set(gca, 'TickDir', 'out', 'FontName', 'arial', 'Box', 'off');

saveas(fh, outPath);
if strcmp(figVisible, 'off'), close(fh); end
end

function plotSetByColor(Ts, setn, subj_display, getColor, getColorName, rt_max, phaseDotAlpha, showErrorPhase, accuracyWindow, figVisible, outPath)
colors = unique(Ts.Color)';
nColors = numel(colors);
nRows = nColors + 1;
n_tr = max(Ts.TrialNo);
setProgress = Ts.TrialNo / n_tr * 100;   % Trial Progress within the set [%]

fh = figure('Name', sprintf('%s - Set %d', subj_display, setn), 'Visible', figVisible);
set(fh, 'Position', [100, 50, 1200, 190 * nRows]);

% ---------- Row 1: all colors ----------
% Phase
ax = subplot(nRows, 3, 1); hold on;
for c = colors
    m = Ts.Color == c & Ts.PhaseValid;
    scatter(setProgress(m), Ts.PhaseDeg(m), 22, getColor(c), 'filled', ...
        'MarkerFaceAlpha', phaseDotAlpha, 'MarkerEdgeAlpha', phaseDotAlpha);
    if showErrorPhase
        mE = Ts.Color == c & Ts.ErrValid;
        scatter(setProgress(mE), Ts.PhaseDeg(mE), 36, getColor(c), 'x', 'LineWidth', 1.5);
    end
end
stylePhaseAxis(ax);
ylabel('Phase [deg]');
[e, l, n] = peakHalfFraction(Ts.PhaseDeg(Ts.PhaseValid));
[pV, V] = vtest0(deg2rad(Ts.PhaseDeg(Ts.PhaseValid)));
title(sprintf('All colors: Phase (correct V = %.1f, p = %.3g)', V, pV));
xlabel('Trial Progress, % (all colors)');
fprintf('   Set %d | All colors : %5.1f%% -> %5.1f%% (n=%d)\n', setn, e, l, n);

% RT
ax = subplot(nRows, 3, 2); hold on;
for c = colors
    m = Ts.Color == c & Ts.PhaseValid;
    scatter(setProgress(m), Ts.RT(m), 18, getColor(c), 'filled');
end
xlim(ax, [0 100]); ylim(ax, [0 rt_max]); grid on;
ylabel('RT [ms]');
title('All colors: RT (nonsuccessive, correct)');
xlabel('Trial Progress, % (all colors)');

% Accuracy (moving average)
ax = subplot(nRows, 3, 3); hold on;
lg = gobjects(0); lgLabel = {};
for c = colors
    m = Ts.Color == c;
    [xAcc, yAcc] = movingAccuracy(setProgress(m), Ts.Correct(m), accuracyWindow);
    lg(end+1) = plot(xAcc, yAcc, '-', 'Color', getColor(c), 'LineWidth', 1.5); %#ok<AGROW>
    lgLabel{end+1} = sprintf('Color %g', c); %#ok<AGROW>
end
xlim(ax, [0 100]); ylim(ax, [0 105]); grid on;
ylabel('Accuracy [%]');
title(sprintf('All colors: Accuracy (window = %d trials)', accuracyWindow));
xlabel('Trial Progress, % (all colors)');
legend(lg, lgLabel, 'Location', 'eastoutside', 'FontSize', 7);

% ---------- Rows 2-: each color ----------
% x axis = Trial Progress within each color: k-th trial of N -> k / N * 100 %
for ci = 1:nColors
    c = colors(ci);
    col = getColor(c);
    Tc = Ts(Ts.Color == c, :);
    row = ci + 1;
    isLast = (ci == nColors);
    colorTrial = (1:height(Tc))' / height(Tc) * 100;   % Trial Progress within this color [%]

    % Phase
    ax = subplot(nRows, 3, (row - 1) * 3 + 1); hold on;
    m = Tc.PhaseValid;
    scatter(colorTrial(m), Tc.PhaseDeg(m), 26, col, 'filled', 'MarkerEdgeColor', 'k', ...
        'MarkerFaceAlpha', phaseDotAlpha, 'MarkerEdgeAlpha', phaseDotAlpha);
    mE = Tc.ErrValid;
    if showErrorPhase
        scatter(colorTrial(mE), Tc.PhaseDeg(mE), 36, 'r', 'x', 'LineWidth', 1.5);
    end
    stylePhaseAxis(ax);
    ylabel('Phase [deg]');
    [e, l, n] = peakHalfFraction(Tc.PhaseDeg(m));
    [pV, V] = vtest0(deg2rad(Tc.PhaseDeg(m)));
    title(sprintf('Color %g: Phase (correct V = %.1f, p = %.3g)', c, V, pV));
    fprintf('   Set %d | Color %g (%s) : %5.1f%% -> %5.1f%% (n=%d) | V = %.2f, p = %.3g | incorrect n = %d\n', ...
        setn, c, getColorName(c), e, l, n, V, pV, sum(mE));
    if isLast, xlabel('Trial Progress, % (this color)'); end

    % RT: filled = nonsuccessive correct (used for phase), open grey = successive correct, red x = wrong
    ax = subplot(nRows, 3, (row - 1) * 3 + 2); hold on;
    inRange = Tc.RT > 0 & Tc.RT < rt_max;
    mRep = ~Tc.IsSwitch & Tc.Correct & inRange;
    mErr = ~Tc.Correct & inRange;
    scatter(colorTrial(mRep), Tc.RT(mRep), 14, [0.6 0.6 0.6]);
    scatter(colorTrial(mErr), Tc.RT(mErr), 30, 'r', 'x', 'LineWidth', 1.2);
    scatter(colorTrial(m), Tc.RT(m), 26, col, 'filled', 'MarkerEdgeColor', 'k');
    xlim(ax, [0 100]); ylim(ax, [0 rt_max]); grid on;
    ylabel('RT [ms]');
    title(sprintf('Color %g: RT', c));
    if isLast, xlabel('Trial Progress, % (this color)'); end

    % Correct/wrong and moving-average accuracy
    ax = subplot(nRows, 3, (row - 1) * 3 + 3); hold on;
    [xAcc, yAcc] = movingAccuracy(colorTrial, Tc.Correct, accuracyWindow);
    plot(xAcc, yAcc, '-', 'Color', col, 'LineWidth', 2);
    scatter(colorTrial(Tc.Correct), 100 * ones(sum(Tc.Correct), 1), 18, col, 'filled');
    scatter(colorTrial(~Tc.Correct), zeros(sum(~Tc.Correct), 1), 30, 'r', 'x', 'LineWidth', 1.2);
    xlim(ax, [0 100]); ylim(ax, [-5 105]); grid on;
    ylabel('Accuracy [%]');
    title(sprintf('Color %g: Accuracy (%.0f%%, n=%d, window = %d)', ...
        c, mean(Tc.Correct) * 100, height(Tc), accuracyWindow));
    if isLast, xlabel('Trial Progress, % (this color)'); end
end

sgtitle(sprintf(['%s | Pair 5 | Set %d   (P = Peak 0 deg, T = Trough +/-180 deg)\n' ...
    'Phase: ter Wal et al. 2021 (dot = correct, LOO; x = incorrect)'], subj_display, setn));
saveas(fh, outPath);
if strcmp(figVisible, 'off'), close(fh); end

% RT legend in its own window (kept off the RT plots so it does not cover data)
[outDir, outName] = fileparts(outPath);
plotRTLegend(colors, setn, subj_display, getColor, getColorName, figVisible, ...
    fullfile(outDir, [outName '_RTLegend.png']));
end

function plotRTLegend(colors, setn, subj_display, getColor, getColorName, figVisible, outPath)
% Legend-only figure for the per-color RT panels of plotSetByColor.
nC = numel(colors);
fh = figure('Name', sprintf('RT legend - %s - Set %d', subj_display, setn), 'Visible', figVisible);
set(fh, 'Position', [1320, 300, 260, 60 + 22 * (nC + 2)], 'Color', 'w');
ax = axes(fh); hold(ax, 'on');
h = gobjects(0); lbl = {};
for c = colors
    h(end+1) = scatter(ax, NaN, NaN, 26, getColor(c), 'filled', 'MarkerEdgeColor', 'k'); %#ok<AGROW>
    lbl{end+1} = sprintf('Nonsuccessive: Color %g (%s)', c, getColorName(c)); %#ok<AGROW>
end
h(end+1) = scatter(ax, NaN, NaN, 14, [0.6 0.6 0.6]);
lbl{end+1} = 'Successive (correct)';
h(end+1) = scatter(ax, NaN, NaN, 30, 'r', 'x', 'LineWidth', 1.2);
lbl{end+1} = 'Wrong';
axis(ax, 'off');
lgd = legend(ax, h, lbl, 'Location', 'west', 'FontSize', 9, 'Box', 'off');
title(lgd, sprintf('RT  (Set %d)', setn));
saveas(fh, outPath);
if strcmp(figVisible, 'off'), close(fh); end
end

function [xAcc, yAcc] = movingAccuracy(trialNo, correct, win)
% Moving-average accuracy over `win` consecutive trials of one color.
% Only full windows are used (no shrinking at the ends), so the first and
% last floor(win/2) trials have no value. Each value is plotted at the mean
% x position (Trial Progress) of the trials in its window.
trialNo = trialNo(:);
correct = double(correct(:));
n = numel(correct);
win = max(1, round(win));
if n < win
    xAcc = NaN; yAcc = NaN;
    return;
end
yAcc = movmean(correct, win, 'Endpoints', 'discard') * 100;
xAcc = movmean(trialNo, win, 'Endpoints', 'discard');
end
