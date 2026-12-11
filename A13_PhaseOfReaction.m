% A13_PhaseOfReaction
% Fig 3f-style circular histograms of reaction phase, split by
% participant x set x color (5-pair condition, non-successive correct trials).
%
% Phase reference is computed exactly as in A8_LearningCurve_Acurracy_IndividualAll:
%   all non-successive correct RTs of the participant (sets 1-3 pooled)
%   -> RT_TFM_v2 -> peak frequency (4-13 Hz) -> bandpass (peak +/- 0.5 Hz)
%   -> Hilbert phase (phase 0 = peak of behavioral rhythm).
% Each reaction is then assigned the phase at its RT, and phases are
% plotted separately for each of the 5 colors of each set (1 window = 1 set).
% Early/Late split is NOT applied (too few trials per color).
%
% Output: PhaseOfReaction/<age>y_<name>_Set<n>.png   e.g. 79y_kimurahajime_Set1.png
%
% NOTE: the plotted trials are also used to build the RT distribution that
% defines the phase (same circularity caveat as Fig 3f in the paper).

wmload = 5;
minRowsColorCheck = 150;   % same rule as A8
significantline   = -Inf; % peak_z threshold (A8 default)
onlySignificant   = true;  % true: skip participants without significant rhythm (as A8)
                           % false: plot everyone, title marks "n.s."
reactionTimeColumn = 2;
showStats         = false; % true: show statistics in figures (V-test V/p, peak z, n.s. mark)
accuracyWindow = 5;        % moving-average window for Accuracy [trials] (same as A10)
nBins    = 12;             % 30 deg bins (same as Fig 3f)
binEdges = linspace(-pi, pi, nBins + 1);

close all;

% -------------------------------------------------------------------------
% 1. Setup & Paths
% -------------------------------------------------------------------------
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/exgfit.m'));
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/exgauss'));
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/functions'));

if isfile('darktones.mat'),     load('darktones.mat');     end
if isfile('freqpositions.mat'), load('freqpositions.mat'); end

niteration = 500;
lwin       = 50;
timewidth  = 1:2500;
plotyn     = 0;

outputDirectory = 'PhaseOfReaction';
if ~isfolder(outputDirectory)
    mkdir(outputDirectory);
end

% Plot color for each color index in the data (0-7). Row = index + 1.
% (same palette as A10_ColorAnalysis3)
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
getColor     = @(cid) colorPalette(mod(round(cid), size(colorPalette, 1)) + 1, :);
getColorName = @(cid) colorNames{mod(round(cid), numel(colorNames)) + 1};

% -------------------------------------------------------------------------
% 2. Dataset / participant selection
% -------------------------------------------------------------------------
datasetOptions = {
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5'}, ...
    {'DatasOld'}, ...
    {'DatasYoung'}, ...
    {'ValidOld'}, ...
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5'}, ...
    {'SelectedIndividuals'}, ...
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5'}, ...
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5'}
};
datasetLabels = {
    'Datas1, Datas2, Datas3, Datas4, Datas5 (all participants)', ...
    'DatasOld', ...
    'DatasYoung', ...
    'ValidOld', ...
    'Individual (1 participant)', ...
    'SelectedIndividuals (choose folder)', ...
    'AllOld', ...
    'AllYoung'
};
individualDataset          = 5;
selectedIndividualsDataset = 6;
allOldDataset              = 7;
allYoungDataset            = 8;
oldAgeThreshold = 65;

[selectedDataset, ok] = listdlg( ...
    'PromptString', 'Select dataset to analyze', ...
    'SelectionMode', 'single', ...
    'ListString', datasetLabels, ...
    'ListSize', [350 200]);
if ok == 0
    error('No dataset selected. Aborting.');
end
data_dirs = datasetOptions{selectedDataset};
selectedParticipant = '';
ageFilter = '';
if selectedDataset == allOldDataset
    ageFilter = 'old';
elseif selectedDataset == allYoungDataset
    ageFilter = 'young';
end

if selectedDataset == selectedIndividualsDataset
    selectedIndividualsDir = uigetdir(pwd, ...
        'Select directory containing individual participant folders');
    if isequal(selectedIndividualsDir, 0)
        error('No directory selected. Aborting.');
    end
    data_dirs = {selectedIndividualsDir};
end

if selectedDataset == individualDataset
    participant_names = {};
    participant_data_dirs = {};
    participant_labels = {};
    for dir_idx = 1:numel(data_dirs)
        if ~isfolder(data_dirs{dir_idx}), continue; end
        entries = dir(data_dirs{dir_idx});
        pdirs = entries([entries.isdir] & ~ismember({entries.name}, {'.', '..'}));
        for p = 1:numel(pdirs)
            participant_names{end+1}     = pdirs(p).name; %#ok<AGROW>
            participant_data_dirs{end+1} = data_dirs{dir_idx}; %#ok<AGROW>
            participant_labels{end+1}    = sprintf('%s / %s', data_dirs{dir_idx}, pdirs(p).name); %#ok<AGROW>
        end
    end
    if isempty(participant_names)
        error('No participant directories found.');
    end
    [pIdx, pOk] = listdlg( ...
        'PromptString', 'Select participant to analyze', ...
        'SelectionMode', 'single', ...
        'ListString', participant_labels, ...
        'ListSize', [350 400]);
    if pOk == 0
        error('No participant selected. Aborting.');
    end
    selectedParticipant = participant_names{pIdx};
    data_dirs = {participant_data_dirs{pIdx}};
end

% Show windows on screen only when a single participant is analyzed;
% otherwise figures are saved without being displayed (avoid ~100 windows).
showFigures = (selectedDataset == individualDataset);

% -------------------------------------------------------------------------
% 3. Main loop
% -------------------------------------------------------------------------
nSaved = 0;
for dir_idx = 1:length(data_dirs)
    current_data_dir = data_dirs{dir_idx};
    if ~isfolder(current_data_dir), continue; end

    subj_entries = dir(current_data_dir);
    subj_dirs = subj_entries([subj_entries.isdir] & ~ismember({subj_entries.name}, {'.', '..'}));

    for s_idx = 1:length(subj_dirs)
        subj_name = subj_dirs(s_idx).name;
        if ~isempty(selectedParticipant) && ~strcmp(subj_name, selectedParticipant)
            continue;
        end
        ageToken = regexp(subj_name, '^(\d+)', 'tokens', 'once');
        if ~isempty(ageFilter)
            if isempty(ageToken)
                fprintf('[Skip] %s: age not found in folder name\n', subj_name);
                continue;
            end
            subj_age = str2double(ageToken{1});
            if strcmp(ageFilter, 'old') && subj_age < oldAgeThreshold, continue; end
            if strcmp(ageFilter, 'young') && subj_age >= oldAgeThreshold, continue; end
        end
        subj_path = fullfile(current_data_dir, subj_name);

        % --- collect non-successive correct trials (RT + color) per set ---
        valid_rts_per_set   = cell(1, 3);
        valid_cols_per_set  = cell(1, 3);
        set_colors          = cell(1, 3);   % the 5 colors used in each set
        cues_post_per_set   = cell(1, 3);   % all post-warm-up trials (for Accuracy, as A10)
        all_rtdiff_cor      = [];

        for setn = 1:3
            csv_candidates = dir(fullfile(subj_path, '*.csv'));
            matched_file = '';
            for f = 1:length(csv_candidates)
                fn = lower(csv_candidates(f).name);
                if contains(fn, 'pair5') && contains(fn, sprintf('set%d', setn))
                    matched_file = fullfile(subj_path, csv_candidates(f).name);
                    break;
                end
            end
            if isempty(matched_file), continue; end

            try
                opts = detectImportOptions(matched_file);
                raw = table2array(readtable(matched_file, opts));
            catch
                raw = readmatrix(matched_file);
            end
            if size(raw, 2) < reactionTimeColumn
                error('File %s does not contain reaction-time column %d.', ...
                    matched_file, reactionTimeColumn);
            end
            raw(any(isnan(raw(:, 1:3)), 2), :) = [];
            n_raw = size(raw, 1);
            if n_raw < 10, continue; end

            uniq_cols = unique(raw(:, 3));
            if numel(uniq_cols) > wmload
                uniq_cols = uniq_cols(1:wmload);
            end
            set_colors{setn} = uniq_cols(:)';

            % Warm-up: start after all colors appeared once (same rule as A8)
            if n_raw >= minRowsColorCheck
                appeared = false(size(uniq_cols));
                completeidx = 0;
                for i = 1:n_raw
                    appeared(uniq_cols == raw(i, 3)) = true;
                    if all(appeared)
                        completeidx = i;
                        break;
                    end
                end
            else
                completeidx = 1;
            end
            if completeidx == 0, continue; end
            cues_post = raw(completeidx:end, :);
            cues_post_per_set{setn} = cues_post;

            % Non-successive trials only
            is_switch = [true; cues_post(2:end, 3) ~= cues_post(1:end-1, 3)];
            diff_inp  = cues_post(is_switch, :);

            % Correct (col 1 == 1) and 0 < RT < 2500
            valid_mask = diff_inp(:, 1) == 1 & ...
                diff_inp(:, reactionTimeColumn) > 0 & ...
                diff_inp(:, reactionTimeColumn) < 2500;
            valid_rts_per_set{setn}  = diff_inp(valid_mask, reactionTimeColumn);
            valid_cols_per_set{setn} = diff_inp(valid_mask, 3);
            all_rtdiff_cor = [all_rtdiff_cor; valid_rts_per_set{setn}(:)]; %#ok<AGROW>
        end

        if length(all_rtdiff_cor) < 30
            fprintf('[Skip] %s: only %d valid trials\n', subj_name, length(all_rtdiff_cor));
            continue;
        end

        % --- phase reference from pooled RT distribution (as A8) ---
        try
            [~,~,~,~,~,~,~,~,~,~,~,~,~, wavenow, ~, ~, peak_z, peakf_z, ~] = ...
                RT_TFM_v2(all_rtdiff_cor, niteration, lwin, timewidth, plotyn);
        catch ME
            fprintf('Error in RT_TFM_v2 for %s: %s\n', subj_name, ME.message);
            continue;
        end
        isSig = peak_z > significantline;
        if ~isSig && onlySignificant
            fprintf('[Non-sig] %s: peak_z = %.2f\n', subj_name, peak_z);
            continue;
        end
        fprintf('[%s] %s: peak_z = %.2f at %.2f Hz\n', ...
            ternary(isSig, 'SIGNIFICANT', 'n.s.'), subj_name, peak_z, peakf_z);

        try
            wave2 = bp(wavenow, 1000, 2, peakf_z - 0.5, peakf_z + 0.5);
        catch
            [b, a] = butter(2, [(peakf_z - 0.5)/(1000/2), (peakf_z + 0.5)/(1000/2)], 'bandpass');
            wave2 = filtfilt(b, a, wavenow);
        end
        angl = angle(hilbert(wave2));

        % --- file / display name: "79_KIMURAHAJIME" -> "79y_kimurahajime" ---
        nameRest = regexprep(subj_name, '^\d+_?', '');
        nameRest = lower(strtrim(nameRest));
        nameRest = regexprep(nameRest, '[^a-z0-9 _-]', '');
        if ~isempty(ageToken)
            baseName = sprintf('%sy_%s', ageToken{1}, nameRest);
        else
            baseName = nameRest;
        end

        % --- one window per set, 5 colors side by side ---
        for setn = 1:3
            rts_set  = valid_rts_per_set{setn};
            cols_set = valid_cols_per_set{setn};
            colorIDs = set_colors{setn};
            if isempty(rts_set) || isempty(colorIDs)
                continue;
            end
            idx = min(max(floor(rts_set), 1), length(angl));
            phases_set = reshape(angl(idx), [], 1);

            % common radial limit across the 5 colors of this set
            maxCount = 1;
            for c = 1:numel(colorIDs)   % (All-colors panel uses its own scale)
                maxCount = max([maxCount, histcounts(phases_set(cols_set == colorIDs(c)), binEdges)]);
            end
            rmax = max(2, ceil(maxCount / 2) * 2);

            fh = figure('Name', sprintf('%s Set%d', baseName, setn), ...
                'Color', 'w', 'Visible', ternary(showFigures, 'on', 'off'));
            set(fh, 'Position', [50, 100, 1800, 720]);
            nColor = numel(colorIDs);
            nCol = nColor + 1;          % last column = all colors of this set
            cues_set = cues_post_per_set{setn};

            for c = 1:nColor
                cid = colorIDs(c);
                col = getColor(cid);

                % ---- Row 1: Accuracy of this color (same as A10_ColorAnalysis3) ----
                % all post-warm-up trials of this color (successive + non-successive);
                % x = Trial Progress within this color; line = moving average
                % (window = accuracyWindow); dot at 100 = correct, red x at 0 = wrong
                ax = subplot(2, nCol, c); hold(ax, 'on');
                cc = cues_set(cues_set(:, 3) == cid, 1) == 1;
                colorTrial = (1:numel(cc))' / max(numel(cc), 1) * 100;
                [xAcc, yAcc] = movingAccuracy(colorTrial, cc, accuracyWindow);
                plot(ax, xAcc, yAcc, '-', 'Color', col, 'LineWidth', 2);
                scatter(ax, colorTrial(cc), 100 * ones(sum(cc), 1), 18, col, 'filled');
                scatter(ax, colorTrial(~cc), zeros(sum(~cc), 1), 30, 'r', 'x', 'LineWidth', 1.2);
                xlim(ax, [0 100]); ylim(ax, [-5 105]); grid(ax, 'on');
                set(ax, 'FontName', 'arial', 'FontSize', 10);
                xlabel(ax, 'Trial Progress, % (this color)');
                if c == 1, ylabel(ax, 'Accuracy [%]'); end
                title(ax, sprintf('%s: Accuracy (%.0f%%, n=%d)', ...
                    getColorName(cid), mean(cc) * 100, numel(cc)), 'FontWeight', 'normal');
                hold(ax, 'off');

                % ---- Row 2: phase of reactions (circular histogram) ----
                ph  = phases_set(cols_set == cid);
                pax = subplot(2, nCol, nCol + c, polaraxes);
                if ~isempty(ph)
                    polarhistogram(pax, ph, binEdges, ...
                        'FaceColor', getColor(cid), 'FaceAlpha', 0.8, 'EdgeColor', 'k');
                    hold(pax, 'on');
                    % mean resultant vector (length scaled to rmax)
                    mvec = mean(exp(1i * ph));
                    polarplot(pax, [0 angle(mvec)], [0 abs(mvec) * rmax], ...
                        'k-', 'LineWidth', 2);
                    hold(pax, 'off');
                end
                pax.RLim = [0, rmax];
                pax.ThetaTick = [0 90 180 270];
                pax.FontName = 'arial';
                pax.FontSize = 11;
                if showStats && numel(ph) >= 2
                    [pv, vv] = circ_vtest(ph, 0);
                    ttl = sprintf('%s (n = %d)\nV = %.2f, p = %.3f', ...
                        getColorName(cid), numel(ph), vv, pv);
                else
                    ttl = sprintf('%s (n = %d)', getColorName(cid), numel(ph));
                end
                title(pax, ttl, 'FontWeight', 'normal');
            end

            % ---- Rightmost column: all colors of this set (set average) ----
            % Accuracy: all post-warm-up trials of the set; x = Trial Progress within
            % the set; moving-average window = accuracyWindow x nColor trials
            % (i.e. about accuracyWindow trials per color, comparable to the color panels)
            allColor = [0.2 0.2 0.2];
            winAll = accuracyWindow * nColor;
            ax = subplot(2, nCol, nCol); hold(ax, 'on');
            ca = cues_set(:, 1) == 1;
            setTrial = (1:numel(ca))' / max(numel(ca), 1) * 100;
            [xAcc, yAcc] = movingAccuracy(setTrial, ca, winAll);
            plot(ax, xAcc, yAcc, '-', 'Color', allColor, 'LineWidth', 2);
            scatter(ax, setTrial(ca), 100 * ones(sum(ca), 1), 10, allColor, 'filled');
            scatter(ax, setTrial(~ca), zeros(sum(~ca), 1), 30, 'r', 'x', 'LineWidth', 1.2);
            xlim(ax, [0 100]); ylim(ax, [-5 105]); grid(ax, 'on');
            set(ax, 'FontName', 'arial', 'FontSize', 10);
            xlabel(ax, 'Trial Progress, % (set)');
            title(ax, sprintf('All colors: Accuracy (%.0f%%, n=%d)\nwindow = %d trials', ...
                mean(ca) * 100, numel(ca), winAll), 'FontWeight', 'normal');
            hold(ax, 'off');

            % Phase: all non-successive correct trials of the set (own radial scale)
            pax = subplot(2, nCol, 2 * nCol, polaraxes);
            polarhistogram(pax, phases_set, binEdges, ...
                'FaceColor', allColor, 'FaceAlpha', 0.6, 'EdgeColor', 'k');
            rmaxAll = max(2, ceil(max(histcounts(phases_set, binEdges)) / 2) * 2);
            hold(pax, 'on');
            mvec = mean(exp(1i * phases_set));
            polarplot(pax, [0 angle(mvec)], [0 abs(mvec) * rmaxAll], 'k-', 'LineWidth', 2);
            hold(pax, 'off');
            pax.RLim = [0, rmaxAll];
            pax.ThetaTick = [0 90 180 270];
            pax.FontName = 'arial';
            pax.FontSize = 11;
            if showStats && numel(phases_set) >= 2
                [pv, vv] = circ_vtest(phases_set, 0);
                title(pax, sprintf('All colors (n = %d)\nV = %.2f, p = %.3f', ...
                    numel(phases_set), vv, pv), 'FontWeight', 'normal');
            else
                title(pax, sprintf('All colors (n = %d)', numel(phases_set)), 'FontWeight', 'normal');
            end

            if showStats
                sgtitle(fh, sprintf('%s  Set %d   (peak %.1f Hz, z = %.2f%s)', ...
                    strrep(baseName, '_', ' '), setn, peakf_z, peak_z, ...
                    ternary(isSig, '', ', n.s.')), 'FontSize', 13);
            else
                sgtitle(fh, sprintf('%s  Set %d   (peak %.1f Hz)', ...
                    strrep(baseName, '_', ' '), setn, peakf_z), 'FontSize', 13);
            end

            outPath = fullfile(outputDirectory, sprintf('%s_Set%d.png', baseName, setn));
            saveas(fh, outPath);
            nSaved = nSaved + 1;
            fprintf('  Saved %s\n', outPath);
            if ~showFigures
                close(fh);
            end
        end
    end
end

fprintf('\nDone. %d figures saved in %s\n', nSaved, outputDirectory);

function [xAcc, yAcc] = movingAccuracy(trialNo, correct, win)
% Moving-average accuracy over `win` consecutive trials of one color
% (copied from A10_ColorAnalysis3). Only full windows are used.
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

function out = ternary(cond, a, b)
if cond
    out = a;
else
    out = b;
end
end
