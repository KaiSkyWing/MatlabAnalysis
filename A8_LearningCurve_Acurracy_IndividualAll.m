% E07 - Behavioral learning curve analysis (RT and V-value)
wmload = 5;
minRowsColorCheck = 150;  % CSV の行数がこれ以上のときだけ「全色が出たか」をチェック（未満なら全色既出とみなし1試行目から解析）
significantline = -Inf;
debugSubject = '72_YOKOIWAMOTO';   % DEBUG: '' = print all participants
%significantline = 1.96;
%significantline = -Inf;

close all;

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
timewidth  = 1:2500;
plotyn     = 0;

v_array_complete  = [];
RT_array_complete = [];
accuracy_array_complete = [];
% Fig 3f: phases of early / late 10 non-successive correct trials per set
nEarlyLate = 10;            % 10 trials x 3 sets = 30 trials per participant
early_phases_all = [];      % aggregated across participants (rad)
late_phases_all  = [];
% Fig 3d/e: per-participant mean RT and V-value of early / late 30 trials
early_RT_sbj_all = [];
late_RT_sbj_all  = [];
early_V_sbj_all  = [];
late_V_sbj_all   = [];
allowOverlapEL   = false;   % true: use sets with >= 10 trials even if early/late 10 overlap (-> always 30 per participant)
showStatsDEF     = true;   % true: show statistics (p-values, stars) for Fig 3d/e/f

datasetOptions = {
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5', 'Datas6'}, ...
    {'DatasOld'}, ...
    {'DatasYoung'}, ...
    {'ValidOld'}, ...
    {'DatasYoungAfter'}, ...
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5', 'Datas6'}, ...
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5', 'Datas6'}, ...
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5', 'Datas6'}, ...
    {'SelectedIndividuals'}, ...
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5', 'Datas6'}, ...
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5', 'Datas6'}
};
datasetLabels = {
    'Datas1, Datas2, Datas3, Datas4, Datas5, Datas6', ...
    'DatasOld', ...
    'DatasYoung', ...
    'ValidOld', ...
    'DatasYoungAfter', ...
    'Individual', ...
    'LaterIndividual', ...
    'Individual All', ...
    'SelectedIndividuals', ...
    'AllOld', ...
    'AllYoung'
};
oldAgeThreshold = 65;   % AllOld: age >= 65, AllYoung: age < 65 (age = leading number of folder name)
[selectedDataset, ok] = listdlg( ...
    'PromptString', 'Select dataset to analyze', ...
    'SelectionMode', 'single', ...
    'ListString', datasetLabels, ...
    'ListSize', [300 200]);
if ok == 0
    error('No dataset selected. Aborting.');
end
data_dirs = datasetOptions{selectedDataset};
selectedParticipant = '';
reactionTimeColumn = 2;
selectedIndividualsDataset = find(strcmp(datasetLabels, 'SelectedIndividuals'));
allOldDataset   = find(strcmp(datasetLabels, 'AllOld'));
allYoungDataset = find(strcmp(datasetLabels, 'AllYoung'));
ageFilter = '';   % '', 'old', or 'young'
if selectedDataset == allOldDataset
    ageFilter = 'old';
elseif selectedDataset == allYoungDataset
    ageFilter = 'young';
end
if selectedDataset == 7
    data_dirs = {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5'};
    reactionTimeColumn = 5;
end
if selectedDataset == selectedIndividualsDataset
    selectedIndividualsDir = uigetdir(pwd, ...
        'Select directory containing individual participant folders');
    if isequal(selectedIndividualsDir, 0)
        error('No directory selected. Aborting.');
    end
    data_dirs = {selectedIndividualsDir};
end
if selectedDataset == 7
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
            participant_name = participant_dirs(participant_idx).name;
            participant_names{end+1} = participant_name;
            participant_data_dirs{end+1} = data_dirs{dir_idx};
            participant_labels{end+1} = sprintf('%s / %s', ...
                data_dirs{dir_idx}, participant_name);
        end
    end
    if isempty(participant_names)
        error('No participant directories found in Datas1, Datas2, Datas3, or Datas4.');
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
elseif selectedDataset == 6
    participant_names = {};
    for dir_idx = 1:numel(data_dirs)
        if ~isfolder(data_dirs{dir_idx})
            continue;
        end
        entries = dir(data_dirs{dir_idx});
        participant_dirs = entries([entries.isdir] & ~ismember({entries.name}, {'.', '..'}));
        participant_names = [participant_names, {participant_dirs.name}];
    end
    participant_names = unique(participant_names, 'stable');
    if isempty(participant_names)
        error('No participant directories found in the selected dataset(s).');
    end
    [selectedParticipantIndex, participantOk] = listdlg( ...
        'PromptString', 'Select participant to analyze', ...
        'SelectionMode', 'single', ...
        'ListString', participant_names, ...
        'ListSize', [300 400]);
    if participantOk == 0
        error('No participant selected. Aborting.');
    end
    selectedParticipant = participant_names{selectedParticipantIndex};
end

% -------------------------------------------------------------------------
% 2. Main Processing Loop
% -------------------------------------------------------------------------
includedParticipantNames = {};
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
        if ~isempty(ageFilter)
            ageToken = regexp(subj_name, '^(\d+)', 'tokens', 'once');
            if isempty(ageToken)
                fprintf('[Skip] %s: age not found in folder name\n', subj_name);
                continue;
            end
            subj_age = str2double(ageToken{1});
            if strcmp(ageFilter, 'old') && subj_age < oldAgeThreshold
                continue;
            elseif strcmp(ageFilter, 'young') && subj_age >= oldAgeThreshold
                continue;
            end
        end
        subj_path = fullfile(current_data_dir, subj_name);
        
        % Store valid RT vectors for each set
        valid_rts_per_set = cell(1, 3);
        all_rtdiff_cor    = [];
        accuracy_array_sbj = zeros(100, 1);
        accuracy_sets_count = 0;
        
        for setn = 1:3
            % Case-insensitive search for *pair5*set[setn].csv
            csv_candidates = dir(fullfile(subj_path, '*.csv'));
            matched_file = '';
            for f = 1:length(csv_candidates)
                fn = lower(csv_candidates(f).name);
                if contains(fn, 'pair5') && contains(fn, sprintf('set%d', setn))
                    matched_file = fullfile(subj_path, csv_candidates(f).name);
                    break;
                end
            end
            
            if isempty(matched_file)
                continue;
            end
            
            try
                opts = detectImportOptions(matched_file);
                raw_table = readtable(matched_file, opts);
                raw = table2array(raw_table);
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
            
            if n_raw >= minRowsColorCheck
                % Warm-up complete check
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
            else
                % n_raw < minRowsColorCheck: 全色が既に出た前提で1試行目から解析
                completeidx = 1;
            end
            
            if completeidx == 0, continue; end
            cues_post = raw(completeidx:end, :);

            % Accuracy is stored in column 1 (1 = correct); bin trials by progress.
            trial_accuracy = double(cues_post(:, 1) == 1);
            trial_bins = min(ceil((1:numel(trial_accuracy))' * 100 / numel(trial_accuracy)), 100);
            accuracy_curve = accumarray(trial_bins, trial_accuracy, [100, 1], @mean, NaN);
            observed_bins = find(~isnan(accuracy_curve));
            if numel(observed_bins) == 1
                accuracy_curve(:) = accuracy_curve(observed_bins);
            else
                accuracy_curve = interp1(observed_bins, accuracy_curve(observed_bins), ...
                    (1:100)', 'linear', 'extrap');
            end
            accuracy_array_sbj = accuracy_array_sbj + accuracy_curve;
            accuracy_sets_count = accuracy_sets_count + 1;
            
            % Switch trials only
            is_switch = [true; cues_post(2:end, 3) ~= cues_post(1:end-1, 3)];
            diff_inp  = cues_post(is_switch, :);
            
            % Correct responses (col 1 == 1) with RT in range (0 < RT < 2500)
            valid_set_rts = diff_inp(diff_inp(:, 1) == 1 & ...
                diff_inp(:, reactionTimeColumn) > 0 & ...
                diff_inp(:, reactionTimeColumn) < 2500, reactionTimeColumn);
            
            valid_rts_per_set{setn} = valid_set_rts;
            all_rtdiff_cor = [all_rtdiff_cor; valid_set_rts(:)];

            % 正答かつ 0 < RT < 2500 のスイッチ試行を抽出
            valid_mask = diff_inp(:, 1) == 1 & ...
                         diff_inp(:, reactionTimeColumn) > 0 & ...
                         diff_inp(:, reactionTimeColumn) < 2500;
            valid_diff_inp = diff_inp(valid_mask, :);
            valid_set_rts  = valid_diff_inp(:, reactionTimeColumn);
        end
        
        if length(all_rtdiff_cor) < 30
            continue;
        end
        
        % Frequency analysis (RT_TFM_v2)
        try
            [~,~,~,~,f_dbg,~,~,~,~,~,~,~,psdz_dbg, wavenow, ~, ~, peak_z, peakf_z, ~] = ...
                RT_TFM_v2(all_rtdiff_cor, niteration, lwin, timewidth, plotyn);
        catch ME
            fprintf('Error in RT_TFM_v2 for %s: %s\n', subj_name, ME.message);
            continue;
        end
        
        % ---- DEBUG PRINT (compare with A1_FreqAnalysis) ----
        if isempty(debugSubject) || contains(subj_name, debugSubject)
            fprintf('\n===== [A8 DEBUG] %s (non-successive, correct) =====\n', subj_name);
            fprintf('  n per set (set1/2/3)      : %d / %d / %d\n', ...
                numel(valid_rts_per_set{1}), numel(valid_rts_per_set{2}), numel(valid_rts_per_set{3}));
            fprintf('  length(all_rtdiff_cor)    : %d\n', numel(all_rtdiff_cor));
            fprintf('  n after rmoutliers        : %d\n', numel(rmoutliers(all_rtdiff_cor)));
            fprintf('  mean / median / sum RT    : %.3f / %.3f / %.3f ms\n', ...
                mean(all_rtdiff_cor), median(all_rtdiff_cor), sum(all_rtdiff_cor));
            fprintf('  first 5 RT                : %s\n', mat2str(all_rtdiff_cor(1:min(5,end))', 6));
            fprintf('  peak_z = %.3f at %.2f Hz\n', peak_z, peakf_z);
            fprintf('  %8s  %8s\n', 'f [Hz]', 'psdz');
            band_dbg = find(f_dbg >= 4 & f_dbg <= 13);
            for k_dbg = band_dbg(:)'
                fprintf('  %8.2f  %8.3f\n', f_dbg(k_dbg), psdz_dbg(k_dbg));
            end
        end

        % Significance threshold check
        if peak_z <= significantline
            fprintf('[Non-sig] %s: peak_z = %.2f\n', subj_name, peak_z);
            continue;
        end
        fprintf('[SIGNIFICANT] %s: peak_z = %.2f at %.2f Hz\n', subj_name, peak_z, peakf_z);
        
        % Extract phase via bandpass filter and Hilbert transform
        try
            wave2 = bp(wavenow, 1000, 2, peakf_z - 0.5, peakf_z + 0.5);
        catch
            [b, a] = butter(2, [(peakf_z - 0.5)/(1000/2), (peakf_z + 0.5)/(1000/2)], 'bandpass');
            wave2 = filtfilt(b, a, wavenow);
        end
        angl = angle(hilbert(wave2));

        % Fig 3f: phase of each reaction in the first / last 10 non-successive
        % correct trials of every set (phase 0 = peak of behavioral rhythm)
        early_phases_sbj = [];
        late_phases_sbj  = [];
        early_rts_sbj    = [];
        late_rts_sbj     = [];
        for setn = 1:3
            rts_set = valid_rts_per_set{setn};
            if allowOverlapEL
                minTrialsEL = nEarlyLate;       % first/last 10 may share trials
            else
                minTrialsEL = 2*nEarlyLate;     % need distinct first/last 10
            end
            if numel(rts_set) < minTrialsEL
                fprintf('  [Fig3def skip] %s set%d: only %d valid non-successive correct trials (< %d)\n', ...
                    subj_name, setn, numel(rts_set), minTrialsEL);
                continue;
            elseif numel(rts_set) < 2*nEarlyLate
                fprintf('  [Fig3def overlap] %s set%d: %d trials -> early/late share %d trials\n', ...
                    subj_name, setn, numel(rts_set), 2*nEarlyLate - numel(rts_set));
            end
            idx_early = min(max(floor(rts_set(1:nEarlyLate)), 1), length(angl));
            idx_late  = min(max(floor(rts_set(end-nEarlyLate+1:end)), 1), length(angl));
            early_phases_sbj = [early_phases_sbj; reshape(angl(idx_early), [], 1)];
            late_phases_sbj  = [late_phases_sbj;  reshape(angl(idx_late),  [], 1)];
            early_rts_sbj = [early_rts_sbj; reshape(rts_set(1:nEarlyLate), [], 1)];
            late_rts_sbj  = [late_rts_sbj;  reshape(rts_set(end-nEarlyLate+1:end), [], 1)];
        end
        
        % Sliding window analysis across sets
        v_array_sbj  = zeros(100, 1);
        RT_array_sbj = zeros(100, 1);
        valid_sets_count = 0;
        
        for setn = 1:3
            rtdiffnow = valid_rts_per_set{setn};
            if length(rtdiffnow) < 10
                continue;
            end
            
            loopn = 0;
            v_array  = [];
            rt_array = [];
            
            while true
                loopn = loopn + 1;
                try
                    rtsnow = rtdiffnow((0:9) + loopn);
                    
                    valid_idx = floor(rtsnow);
                    valid_idx(valid_idx < 1) = 1;
                    valid_idx(valid_idx > length(angl)) = length(angl);
                    
                    phasenow = angl(valid_idx);
                    [~, vnow] = circ_vtest(phasenow, 0);
                    
                    v_array  = [v_array; vnow];
                    rt_array = [rt_array; mean(rtsnow)];
                catch
                    break;
                end
            end
            
            if length(rt_array) < 2
                continue;
            end
            
            % Resample both to 100 normalized points
            pad_size = 10;
            padded_data_RT = [rt_array(1) * ones(pad_size, 1); rt_array; rt_array(end) * ones(pad_size, 1)];
            resampled_RT   = resample(padded_data_RT, 100 + 2*pad_size, length(rt_array) + 2*pad_size);
            final_data_RT  = resampled_RT(pad_size+1:end-pad_size);
            
            padded_data_A  = [v_array(1) * ones(pad_size, 1); v_array; v_array(end) * ones(pad_size, 1)];
            resampled_A    = resample(padded_data_A, 100 + 2*pad_size, length(v_array) + 2*pad_size);
            final_data_A   = resampled_A(pad_size+1:end-pad_size);
            
            RT_array_sbj   = RT_array_sbj + final_data_RT;
            v_array_sbj    = v_array_sbj  + final_data_A;
            valid_sets_count = valid_sets_count + 1;
        end
        
        if valid_sets_count > 0
            RT_array_sbj = RT_array_sbj ./ valid_sets_count;
            v_array_sbj  = v_array_sbj  ./ valid_sets_count;
            accuracy_array_sbj = accuracy_array_sbj ./ accuracy_sets_count;
            
            RT_array_complete = [RT_array_complete, RT_array_sbj];
            v_array_complete  = [v_array_complete,  v_array_sbj];
            accuracy_array_complete = [accuracy_array_complete, accuracy_array_sbj];
            includedParticipantNames{end+1} = subj_name;
            early_phases_all = [early_phases_all; early_phases_sbj(:)];
            late_phases_all  = [late_phases_all;  late_phases_sbj(:)];
            if ~isempty(early_phases_sbj)
                [~, vE] = circ_vtest(early_phases_sbj, 0);
                [~, vL] = circ_vtest(late_phases_sbj,  0);
                early_RT_sbj_all = [early_RT_sbj_all; mean(early_rts_sbj)];
                late_RT_sbj_all  = [late_RT_sbj_all;  mean(late_rts_sbj)];
                early_V_sbj_all  = [early_V_sbj_all;  vE];
                late_V_sbj_all   = [late_V_sbj_all;   vL];
            end
            fprintf('  --> Included %s (%d sets)\n', subj_name, valid_sets_count);
        end
    end
end

% -------------------------------------------------------------------------
% 3. Plotting
% -------------------------------------------------------------------------
if isempty(RT_array_complete)
    error('No subjects were included.');
end

fprintf('\nDone! Generating figures for %d significant subjects.\n', size(RT_array_complete, 2));

% -------------------------------------------------------------------------
% Fig 3f: Circular histogram of aggregated phases (early vs late 30 trials)
% -------------------------------------------------------------------------
if ~isempty(early_phases_all) && ~isempty(late_phases_all)
    fprintf('Fig3f Early: n = %d\n', numel(early_phases_all));
    fprintf('Fig3f Late : n = %d\n', numel(late_phases_all));
    if showStatsDEF
        [p_early, v_early] = circ_vtest(early_phases_all, 0);
        [p_late,  v_late ] = circ_vtest(late_phases_all,  0);
        fprintf('Fig3f Early: V = %.2f, p = %.4g\n', v_early, p_early);
        fprintf('Fig3f Late : V = %.2f, p = %.4g\n', v_late,  p_late);
        phaseP = [p_early, p_late];
    end

    phaseSets   = {early_phases_all, late_phases_all};
    phaseTitles = {'Early', 'Late'};
    phaseColors = {[16/255, 9/255, 100/255], [106/255, 0/255, 95/255]};
    nBins       = 12;   % 30 deg bins
    binEdges    = linspace(-pi, pi, nBins + 1);
    maxCount    = max([histcounts(early_phases_all, binEdges), ...
                       histcounts(late_phases_all,  binEdges)]);

    figure('Name', 'Fig 3f - Phase of reactions (Early vs Late 30 trials)');
    set(gcf, 'Position', [250, 150, 700, 350], 'Color', 'w');
    for k = 1:2
        pax = subplot(1, 2, k, polaraxes);
        polarhistogram(pax, phaseSets{k}, binEdges, ...
            'FaceColor', phaseColors{k}, 'FaceAlpha', 0.7, 'EdgeColor', 'k');
        pax.RLim = [0, ceil(maxCount / 10) * 10];
        pax.ThetaTick = [0 90 180 270];
        pax.FontName = 'arial';
        pax.FontSize = 12;
        if showStatsDEF
            starStr = starsFromP(phaseP(k));
        else
            starStr = '';
        end
        title(pax, sprintf('%s (n = %d)  %s', phaseTitles{k}, numel(phaseSets{k}), starStr), ...
            'Color', phaseColors{k}, 'FontWeight', 'normal');
    end

    % ---------------------------------------------------------------------
    % Fig 3d/e: per-participant mean RT and V-value (early vs late 30 trials)
    % ---------------------------------------------------------------------
    nSbjDE = numel(early_RT_sbj_all);
    fprintf('\nFig3d RT : Early %.1f +/- %.1f ms, Late %.1f +/- %.1f ms (N = %d)\n', ...
        mean(early_RT_sbj_all), std(early_RT_sbj_all), mean(late_RT_sbj_all), std(late_RT_sbj_all), nSbjDE);
    fprintf('Fig3e V  : Early %.2f +/- %.2f, Late %.2f +/- %.2f\n', ...
        mean(early_V_sbj_all), std(early_V_sbj_all), mean(late_V_sbj_all), std(late_V_sbj_all));
    if showStatsDEF
        % d: paired comparison of RT
        p_RT = signrank(early_RT_sbj_all, late_RT_sbj_all);
        % e: paired comparison of V, and each V vs 0 (one-tailed, V > 0)
        p_V      = signrank(early_V_sbj_all, late_V_sbj_all);
        p_V0_E   = signrank(early_V_sbj_all, 0, 'tail', 'right');
        p_V0_L   = signrank(late_V_sbj_all,  0, 'tail', 'right');
        fprintf('Fig3d RT : Early vs Late signrank p = %.4g\n', p_RT);
        fprintf('Fig3e V  : Early vs Late signrank p = %.4g\n', p_V);
        fprintf('Fig3e V>0: Early p = %.4g, Late p = %.4g (one-tailed signrank)\n', p_V0_E, p_V0_L);
        dePairP = [p_RT, p_V];
    end

    figure('Name', 'Fig 3d,e - Early vs Late 30 trials (per participant)');
    set(gcf, 'Position', [300, 200, 500, 400], 'Color', 'w');
    deData   = {[early_RT_sbj_all, late_RT_sbj_all], [early_V_sbj_all, late_V_sbj_all]};
    deYLabel = {'RT [ms]', 'V-value'};
    for k = 1:2
        subplot(1, 2, k);
        dat = deData{k};
        hold on;
        for c = 1:2
            bar(c, mean(dat(:, c)), 0.6, 'FaceColor', phaseColors{c}, ...
                'EdgeColor', 'none', 'FaceAlpha', 0.85);
        end
        % individual participants (connected)
        jit = (rand(nSbjDE, 1) - 0.5) * 0.15;
        plot([1 + jit, 2 + jit]', dat', '-', 'Color', [0.6 0.6 0.6 0.6], 'LineWidth', 0.8);
        for c = 1:2
            scatter(c + jit, dat(:, c), 25, phaseColors{c}, 'filled', ...
                'MarkerEdgeColor', 'w');
        end
        yl = ylim;
        yTop = max(dat(:)) + 0.08 * range(yl);
        if showStatsDEF
            plot([1 2], [yTop yTop], 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
            text(1.5, yTop, starsFromP(dePairP(k)), 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'bottom', 'Color', [0.5 0.5 0.5], 'FontSize', 12);
            if k == 2
                % V > 0 tests for each column
                text(1, yTop - 0.06 * range(yl), starsFromP(p_V0_E), 'HorizontalAlignment', 'center', ...
                    'Color', phaseColors{1}, 'FontSize', 11);
                text(2, yTop - 0.06 * range(yl), starsFromP(p_V0_L), 'HorizontalAlignment', 'center', ...
                    'Color', phaseColors{2}, 'FontSize', 11);
            end
        end
        if k == 2
            yline(0, 'k-', 'LineWidth', 1);
        end
        ylim([min(0, min(dat(:)) - 0.05 * range(yl)), yTop + 0.12 * range(yl)]);
        xlim([0.4 2.6]);
        set(gca, 'XTick', [1 2], 'XTickLabel', {'Early', 'Late'}, 'XTickLabelRotation', 45, ...
            'FontSize', 14, 'LineWidth', 2, 'TickDir', 'out', 'FontName', 'arial', 'Box', 'off');
        ylabel(deYLabel{k});
        hold off;
    end
    sgtitle(sprintf('N = %d', nSbjDE), 'FontSize', 12);
else
    warning('Fig 3f: no early/late phases collected (sets with < %d valid trials are skipped).', 2*nEarlyLate);
end

if ismember(selectedDataset, [8, selectedIndividualsDataset])
    if selectedDataset == selectedIndividualsDataset
        outputDirectory = 'LearningCurve_SelectedIndividuals';
    else
        outputDirectory = 'LearningCurve';
    end
    if ~isfolder(outputDirectory)
        mkdir(outputDirectory);
    end
    for participantIdx = 1:size(RT_array_complete, 2)
        participantFolderName = includedParticipantNames{participantIdx};
        fileParticipantName = regexprep(participantFolderName, '[^A-Za-z0-9_-]', '_');
        participantDisplayName = strrep(participantFolderName, '_', ' ');
        outputPath = fullfile(outputDirectory, ...
            sprintf('LearningCurve_%s.png', fileParticipantName));
        saveParticipantLearningCurve(outputPath, participantDisplayName, ...
            RT_array_complete(:, participantIdx), v_array_complete(:, participantIdx), ...
            accuracy_array_complete(:, participantIdx) * 100);
    end
    fprintf('Saved individual learning curves for %d participants in %s.\n', ...
        size(RT_array_complete, 2), outputDirectory);
    return;
end

RT_array_summed = mean(RT_array_complete, 2);
RT_array_std    = std(RT_array_complete, [], 2);
v_array_summed  = mean(v_array_complete, 2);
v_array_std     = std(v_array_complete, [], 2);
accuracy_array_summed = mean(accuracy_array_complete, 2) * 100;
accuracy_array_std    = std(accuracy_array_complete, [], 2) * 100;

x = 1:100;

% Figure 1: Standard Subplots
figure('Name', 'Learning Curves - Standard');
subplot(1, 3, 1);
upper_bound = v_array_summed + v_array_std;
lower_bound = v_array_summed - v_array_std;
fill([x, fliplr(x)], [upper_bound', fliplr(lower_bound')], [0.9 0.9 0.9], 'LineStyle', 'none');
hold on;
plot(x, v_array_summed, 'k', 'LineWidth', 2);
xlim([1 100]);
xlabel('Trial Progress, %');
ylabel('V-value');
title('Mean and SD of V-value');
grid on;
hold off;

subplot(1, 3, 2);
upper_bound = RT_array_summed + RT_array_std;
lower_bound = RT_array_summed - RT_array_std;
fill([x, fliplr(x)], [upper_bound', fliplr(lower_bound')], [0.9 0.9 0.9], 'LineStyle', 'none');
hold on;
plot(x, RT_array_summed, 'k', 'LineWidth', 2);
xlim([1 100]);
xlabel('Trial Progress, %');
ylabel('RT [ms]');
title('Mean and SD of RT');
grid on;
hold off;

subplot(1, 3, 3);
upper_bound = accuracy_array_summed + accuracy_array_std;
lower_bound = accuracy_array_summed - accuracy_array_std;
fill([x, fliplr(x)], [upper_bound', fliplr(lower_bound')], [0.9 0.9 0.9], 'LineStyle', 'none');
hold on;
plot(x, accuracy_array_summed, 'k', 'LineWidth', 2);
xlim([1 100]);
ylim([0 100]);
xlabel('Trial Progress, %');
ylabel('Accuracy [%]');
title('Mean and SD of Accuracy');
grid on;
hold off;

% Figure 2: Publication-Ready Gradient Plots
color_right = [106/255, 0/255, 95/255]; 
color_left  = [16/255, 9/255, 100/255];
n = 100;
colors = [linspace(color_left(1), color_right(1), n)', ...
          linspace(color_left(2), color_right(2), n)', ...
          linspace(color_left(3), color_right(3), n)'];

figure('Name', 'Learning Curves - Publication Style');
set(gcf, 'Position', [200, 100, 1000, 300]);

subplot(1, 3, 1);
upper_bound = RT_array_summed + RT_array_std;
lower_bound = RT_array_summed - RT_array_std;
for i = 1:n-1
    fill([x(i) x(i+1) x(i+1) x(i)], ...
         [upper_bound(i) upper_bound(i+1) lower_bound(i+1) lower_bound(i)], ...
         colors(i, :), 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    hold on;
end
for i = 1:n-1
    plot(x(i:i+1), RT_array_summed(i:i+1), 'Color', colors(i, :), 'LineWidth', 3);
end
ylim padded;
xlim([1 100]);
xlabel('Trial Progress, %');
ylabel('RT [ms]');
grid on;
hold off;
set(gca, 'FontSize', 14, 'LineWidth', 2, 'TickDir', 'out', 'FontName', 'arial', 'Box', 'off');

subplot(1, 3, 2);
upper_bound = v_array_summed + v_array_std;
lower_bound = v_array_summed - v_array_std;
for i = 1:n-1
    fill([x(i) x(i+1) x(i+1) x(i)], ...
         [upper_bound(i) upper_bound(i+1) lower_bound(i+1) lower_bound(i)], ...
         colors(i, :), 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    hold on;
end
for i = 1:n-1
    plot(x(i:i+1), v_array_summed(i:i+1), 'Color', colors(i, :), 'LineWidth', 3);
end
ylim padded;
xlim([1 100]);
xlabel('Trial Progress, %');
ylabel('V-value');
grid on;
hold off;
set(gca, 'FontSize', 14, 'LineWidth', 2, 'TickDir', 'out', 'FontName', 'arial', 'Box', 'off');

subplot(1, 3, 3);
upper_bound = accuracy_array_summed + accuracy_array_std;
lower_bound = accuracy_array_summed - accuracy_array_std;
for i = 1:n-1
    fill([x(i) x(i+1) x(i+1) x(i)], ...
         [upper_bound(i) upper_bound(i+1) lower_bound(i+1) lower_bound(i)], ...
         colors(i, :), 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    hold on;
end
for i = 1:n-1
    plot(x(i:i+1), accuracy_array_summed(i:i+1), 'Color', colors(i, :), 'LineWidth', 3);
end
xlim([1 100]);
ylim([0 100]);
xlabel('Trial Progress, %');
ylabel('Accuracy [%]');
grid on;
hold off;
set(gca, 'FontSize', 14, 'LineWidth', 2, 'TickDir', 'out', 'FontName', 'arial', 'Box', 'off');

if ~isfolder('LearningCurve')
    mkdir('LearningCurve');
end
% Ages of included participants (leading number of folder name)
includedAges = nan(1, numel(includedParticipantNames));
for ageIdx = 1:numel(includedParticipantNames)
    ageToken = regexp(includedParticipantNames{ageIdx}, '^(\d+)', 'tokens', 'once');
    if ~isempty(ageToken)
        includedAges(ageIdx) = str2double(ageToken{1});
    end
end
ageMean = mean(includedAges, 'omitnan');
ageSD   = std(includedAges, 'omitnan');
groupLabel = regexprep(datasetLabels{selectedDataset}, '[^A-Za-z0-9_-]+', '');
groupFileName = sprintf('%s_LearningCurve(N=%d_AgeMean=%.1f_AgeSD=%.1f).png', ...
    groupLabel, size(RT_array_complete, 2), ageMean, ageSD);
saveas(gcf, fullfile('LearningCurve', groupFileName));
fprintf('Saved %s\n', fullfile('LearningCurve', groupFileName));

function s = starsFromP(p)
if p < 0.001
    s = '***';
elseif p < 0.01
    s = '**';
elseif p < 0.05
    s = '*';
else
    s = 'n.s.';
end
end

function saveParticipantLearningCurve(outputPath, participantName, rtCurve, vCurve, accuracyCurve)
figureHandle = figure('Name', ['Learning Curve - ' participantName], 'Visible', 'off');
set(figureHandle, 'Position', [200, 100, 1000, 300]);
x = 1:100;

subplot(1, 3, 1);
plot(x, rtCurve, 'Color', [16/255, 9/255, 100/255], 'LineWidth', 3);
xlim([1 100]);
xlabel('Trial Progress, %');
ylabel('RT [ms]');
title('RT');
grid on;
set(gca, 'FontSize', 14, 'LineWidth', 2, 'TickDir', 'out', 'FontName', 'arial', 'Box', 'off');

subplot(1, 3, 2);
plot(x, vCurve, 'Color', [61/255, 4/255, 98/255], 'LineWidth', 3);
xlim([1 100]);
xlabel('Trial Progress, %');
ylabel('V-value');
title('V-value');
grid on;
set(gca, 'FontSize', 14, 'LineWidth', 2, 'TickDir', 'out', 'FontName', 'arial', 'Box', 'off');

subplot(1, 3, 3);
plot(x, accuracyCurve, 'Color', [106/255, 0/255, 95/255], 'LineWidth', 3);
xlim([1 100]);
ylim([0 100]);
xlabel('Trial Progress, %');
ylabel('Accuracy [%]');
title('Accuracy');
grid on;
set(gca, 'FontSize', 14, 'LineWidth', 2, 'TickDir', 'out', 'FontName', 'arial', 'Box', 'off');

saveas(figureHandle, outputPath);
close(figureHandle);
end