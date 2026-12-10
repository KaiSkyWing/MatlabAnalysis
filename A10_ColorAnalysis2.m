% A10_ColorAnalysis2 - Per-trial response phase, by color
% -------------------------------------------------------------------------
% Change from A9_ColorAnalysis
%   A9 computed a V-value per color. The V-value measures how strongly phases
%   cluster, so it is meaningless for a single trial (window length 1), and
%   with ~20 trials per color a window of 10 distorts both ends.
%   This script drops the V-value and plots, for every trial, the phase of the
%   participant's RT-distribution oscillation at which the response occurred.
%   (Phase concept of Ideriha & Ushiyama, 2026, Sci Rep, Fig. 3f, shown as a
%    scatter of trial number vs. phase instead of a rose plot.)
%
% Phase definition
%   1. RT_TFM_v2 on all correct nonsuccessive RTs (all sets, all colors)
%   2. Band-pass the density (wavenow) at peakf_z +/- 0.5 Hz (theta-alpha
%      frequency with the highest z) -> Hilbert transform
%      -> distribution Peak = 0 deg, Trough = +/-180 deg
%   3. Phase of each trial = phase value at that trial's RT [ms]
%
% Output (ColorPhase folder)
%   ColorPhase_<subject>_Reference.png : phase reference (density, filtered wave, Peak/Trough)
%   ColorPhase_<subject>_Set<k>.png    : rows = all colors / each color; columns = Phase, RT, Accuracy
% -------------------------------------------------------------------------
close all;
clear;

wmload            = 5;
pair_number       = 5;
reactionTimeColumn = 2;     % RT column (same as A9)
significantline   = -Inf;   % peak_z threshold (-Inf = include everyone)
rt_max            = 2500;   % RT upper limit [ms]
bp_halfwidth      = 0.5;    % band-pass = peakf_z +/- bp_halfwidth [Hz]
min_rts_for_tfm   = 30;     % minimum number of RTs for RT_TFM_v2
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

outputDirectory = 'ColorPhase';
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
            [~,~,~,~,~,~,~,~,~,~,~,~,~, wavenow, ~, ~, peak_z, peakf_z, ~] = ...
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

        % ---------- 3-3. Phase waveform (Peak = 0 deg, Trough = +/-180 deg) ----------
        wavenow = wavenow(:);
        try
            wave2 = bp(wavenow, 1000, 2, peakf_z - bp_halfwidth, peakf_z + bp_halfwidth);
        catch
            [b, a] = butter(2, [(peakf_z - bp_halfwidth), (peakf_z + bp_halfwidth)] / (1000/2), 'bandpass');
            wave2 = filtfilt(b, a, wavenow);
        end
        wave2 = wave2(:);
        angl = angle(hilbert(wave2));   % [rad], -pi .. pi
        nAngl = numel(angl);

        % ---------- 3-4. Per-trial phase table ----------
        T = table();
        for setn = 1:3
            cues_post = cues_post_per_set{setn};
            if isempty(cues_post), continue; end
            n_tr = size(cues_post, 1);

            rt_now = cues_post(:, reactionTimeColumn);
            is_switch = [true; cues_post(2:end, 3) ~= cues_post(1:end-1, 3)];
            correct = cues_post(:, 1) == 1;
            phase_valid = is_switch & correct & rt_now > 0 & rt_now < rt_max;

            phase_deg = nan(n_tr, 1);
            idx = min(max(round(rt_now(phase_valid)), 1), nAngl);
            phase_deg(phase_valid) = rad2deg(angl(idx));

            Tset = table( ...
                repmat({subj_name}, n_tr, 1), repmat(setn, n_tr, 1), (1:n_tr)', ...
                cues_post(:, 3), correct, rt_now, is_switch, phase_valid, phase_deg, ...
                'VariableNames', {'Subject', 'Set', 'TrialNo', 'Color', 'Correct', ...
                'RT', 'IsSwitch', 'PhaseValid', 'PhaseDeg'});
            T = [T; Tset]; %#ok<AGROW>
        end

        % ---------- 3-5. Phase reference figure ----------
        plotPhaseReference(wavenow, wave2, all_rtdiff_cor, T.PhaseDeg(T.PhaseValid), ...
            subj_display, peakf_z, peak_z, rt_max, figVisible, ...
            fullfile(outputDirectory, sprintf('ColorPhase_%s_Reference.png', subj_file)));

        % ---------- 3-6. Per-set, per-color figures ----------
        fprintf('\n=== %s : Peak side = %% of trials with |phase| < 90 deg (first half -> second half of each color''s trials) ===\n', subj_name);
        for setn = 1:3
            Ts = T(T.Set == setn, :);
            if isempty(Ts), continue; end
            plotSetByColor(Ts, setn, subj_display, getColor, getColorName, rt_max, phaseDotAlpha, accuracyWindow, figVisible, ...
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

function plotPhaseReference(wavenow, wave2, rts, phases, subj_display, peakf_z, peak_z, ...
    rt_max, figVisible, outPath)
fh = figure('Name', ['Phase reference - ' subj_display], 'Visible', figVisible);
set(fh, 'Position', [100, 100, 1100, 380]);

% Left: density and band-passed wave, Peak (0 deg) / Trough (180 deg)
subplot(1, 2, 1);
t = (1:numel(wavenow))';
yyaxis left
area(t, wavenow, 'FaceColor', [0.5 0.5 0.5], 'FaceAlpha', 0.4, 'EdgeColor', 'k', 'LineWidth', 1.5);
hold on;
yl = ylim;
scatter(rts, yl(1) - 0.08 * diff(yl) + 0.04 * diff(yl) * (rand(size(rts)) - 0.5), ...
    12, 'k', 'filled', 'MarkerFaceAlpha', 0.4);
ylim([yl(1) - 0.15 * diff(yl), yl(2)]);
ylabel('Density [1/ms]');
yyaxis right
plot(t, wave2, 'Color', [0.85 0.33 0.10], 'LineWidth', 1.5);
ylabel('Band-passed density');
pk = find(islocalmax(wave2));
tr = find(islocalmin(wave2));
for k = pk', xline(k, '-', 'Color', [0.55 0.75 0.90]); end
for k = tr', xline(k, ':', 'Color', [0.80 0.45 0.50], 'LineWidth', 1.2); end
xlim([0 rt_max]);
xlabel('RT [ms]');
title(sprintf('%s: %.2f Hz (peak z = %.2f)\nSolid = Peak (0 deg), Dotted = Trough (180 deg)', ...
    subj_display, peakf_z, peak_z));
set(gca, 'TickDir', 'out', 'FontName', 'arial', 'Box', 'off');

% Right: histogram of all trial phases
subplot(1, 2, 2);
histogram(phases, -180:30:180, 'FaceColor', [0.3 0.3 0.6]);
xlim([-180 180]);
xticks(-180:90:180);
xticklabels({'-180 (T)', '-90', '0 (P)', '90', '180 (T)'});
xlabel('Phase [deg]');
ylabel('Count');
title(sprintf('All colors, all sets (n = %d)', numel(phases)));
grid on;
set(gca, 'TickDir', 'out', 'FontName', 'arial', 'Box', 'off');

saveas(fh, outPath);
if strcmp(figVisible, 'off'), close(fh); end
end

function plotSetByColor(Ts, setn, subj_display, getColor, getColorName, rt_max, phaseDotAlpha, accuracyWindow, figVisible, outPath)
colors = unique(Ts.Color)';
nColors = numel(colors);
nRows = nColors + 1;
n_tr = max(Ts.TrialNo);
setProgress = Ts.TrialNo / n_tr * 100;   % Trial Progress within the set [%]
legendTransparency = 0.6;   % transparency of the RT legend background (0 = opaque, 1 = clear)
rtLegends = gobjects(0);

fh = figure('Name', sprintf('%s - Set %d', subj_display, setn), 'Visible', figVisible);
set(fh, 'Position', [100, 50, 1200, 190 * nRows]);

% ---------- Row 1: all colors ----------
% Phase
ax = subplot(nRows, 3, 1); hold on;
for c = colors
    m = Ts.Color == c & Ts.PhaseValid;
    scatter(setProgress(m), Ts.PhaseDeg(m), 22, getColor(c), 'filled', ...
        'MarkerFaceAlpha', phaseDotAlpha, 'MarkerEdgeAlpha', phaseDotAlpha);
end
stylePhaseAxis(ax);
ylabel('Phase [deg]');
[e, l, n] = peakHalfFraction(Ts.PhaseDeg(Ts.PhaseValid));
title('All colors: Phase');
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
    stylePhaseAxis(ax);
    ylabel('Phase [deg]');
    [e, l, n] = peakHalfFraction(Tc.PhaseDeg(m));
    title(sprintf('Color %g: Phase', c));
    fprintf('   Set %d | Color %g (%s) : %5.1f%% -> %5.1f%% (n=%d)\n', ...
        setn, c, getColorName(c), e, l, n);
    if isLast, xlabel('Trial Progress, % (this color)'); end

    % RT: filled = nonsuccessive correct (used for phase), open grey = successive correct, red x = wrong
    ax = subplot(nRows, 3, (row - 1) * 3 + 2); hold on;
    inRange = Tc.RT > 0 & Tc.RT < rt_max;
    mRep = ~Tc.IsSwitch & Tc.Correct & inRange;
    mErr = ~Tc.Correct & inRange;
    hRep = scatter(colorTrial(mRep), Tc.RT(mRep), 14, [0.6 0.6 0.6]);
    hErr = scatter(colorTrial(mErr), Tc.RT(mErr), 30, 'r', 'x', 'LineWidth', 1.2);
    hNon = scatter(colorTrial(m), Tc.RT(m), 26, col, 'filled', 'MarkerEdgeColor', 'k');
    xlim(ax, [0 100]); ylim(ax, [0 rt_max]); grid on;
    ylabel('RT [ms]');
    title(sprintf('Color %g: RT', c));
    rtLegends(end+1) = legend([hNon, hRep, hErr], {'Nonsuccessive', 'Successive', 'Wrong'}, ...
        'Location', 'southeast', 'FontSize', 7); %#ok<AGROW>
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

sgtitle(sprintf('%s | Pair 5 | Set %d   (P = Peak 0 deg, T = Trough +/-180 deg)', subj_display, setn));

% Make the RT legend background semi-transparent (must be set after rendering)
drawnow;
for k = 1:numel(rtLegends)
    setLegendTransparency(rtLegends(k), legendTransparency);
end
saveas(fh, outPath);
if strcmp(figVisible, 'off'), close(fh); end
end

function setLegendTransparency(lgd, transparency)
% Legend has no public alpha property; this uses the BoxFace primitive.
% Rendered (and saved) correctly after drawnow; silently skipped if unsupported.
try
    lgd.BoxFace.ColorType = 'truecoloralpha';
    lgd.BoxFace.ColorData = uint8([255; 255; 255; round(255 * (1 - transparency))]);
catch
end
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
