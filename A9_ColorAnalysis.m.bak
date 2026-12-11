% E07 - Behavioral learning curve analysis (RT and V-value)
wmload = 5;
%significantline = 1.96;
significantline = -5;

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
pair_number = 5;
window_length = 1;

v_array_complete  = [];
RT_array_complete = [];
accuracy_array_complete = [];
color_results = containers.Map('KeyType', 'char', 'ValueType', 'any');

datasetOptions = {
    {'Datas1', 'Datas2', 'Datas3', 'Datas4'}, ...
    {'DatasOld'}, ...
    {'DatasYoung'}, ...
    {'DatasYoungPrev'}, ...
    {'DatasYoungAfter'}, ...
    {'Datas1', 'Datas2', 'Datas3', 'Datas4'}
};
datasetLabels = {
    'Datas1, Datas2, Datas3, Datas4', ...
    'DatasOld', ...
    'DatasYoung', ...
    'DatasYoungPrev', ...
    'DatasYoungAfter', ...
    'Individual'
};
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
if selectedDataset == numel(datasetOptions)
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
        error('No participant directories found in Datas1, Datas2, Datas3, or Datas4.');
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
        
        % Store valid RT vectors for each set
        valid_rts_per_set = cell(1, 3);
        cues_post_per_set = cell(1, 3);
        all_rtdiff_cor    = [];
        accuracy_array_sbj = zeros(100, 1);
        accuracy_sets_count = 0;
        
        for setn = 1:3
            % Case-insensitive search for the selected pair and set.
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
                raw_table = readtable(matched_file, opts);
                raw = table2array(raw_table);
            catch
                raw = readmatrix(matched_file);
            end
            
            raw(any(isnan(raw(:, 1:3)), 2), :) = [];
            n_raw = size(raw, 1);
            if n_raw < 10, continue; end
            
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
            
            if completeidx == 0, continue; end
            cues_post = raw(completeidx:end, :);
            cues_post_per_set{setn} = cues_post;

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
            valid_set_rts = diff_inp(diff_inp(:, 1) == 1 & diff_inp(:, 2) > 0 & diff_inp(:, 2) < 2500, 2);
            
            valid_rts_per_set{setn} = valid_set_rts;
            all_rtdiff_cor = [all_rtdiff_cor; valid_set_rts(:)];
        end
        
        if length(all_rtdiff_cor) < 30
            continue;
        end
        
        % Frequency analysis (RT_TFM_v2)
        try
            [~,~,~,~,~,~,~,~,~,~,~,~,~, wavenow, ~, ~, peak_z, peakf_z, ~] = ...
                RT_TFM_v2(all_rtdiff_cor, niteration, lwin, timewidth, plotyn);
        catch ME
            fprintf('Error in RT_TFM_v2 for %s: %s\n', subj_name, ME.message);
            continue;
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
        
        % Sliding window analysis across sets
        v_array_sbj  = zeros(100, 1);
        RT_array_sbj = zeros(100, 1);
        valid_sets_count = 0;
        
        for setn = 1:3
            rtdiffnow = valid_rts_per_set{setn};
            if length(rtdiffnow) < window_length
                continue;
            end
            
            loopn = 0;
            v_array  = [];
            rt_array = [];
            
            while true
                loopn = loopn + 1;
                try
                    rtsnow = rtdiffnow((0:(window_length - 1)) + loopn);
                    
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

        for setn = 1:3
            cues_post = cues_post_per_set{setn};
            if isempty(cues_post)
                continue;
            end

            subject_color_indices = unique(cues_post(:, 3));
            for color_index = subject_color_indices'
                accuracy_array_color = zeros(100, 1);
                RT_array_color = zeros(100, 1);
                v_array_color = zeros(100, 1);

                color_cues = cues_post(cues_post(:, 3) == color_index, :);
                if isempty(color_cues)
                    continue;
                end

                trial_accuracy = double(color_cues(:, 1) == 1);
                trial_bins = min(ceil((1:numel(trial_accuracy))' * ...
                    100 / numel(trial_accuracy)), 100);
                accuracy_curve = accumarray(trial_bins, trial_accuracy, ...
                    [100, 1], @mean, NaN);
                observed_bins = find(~isnan(accuracy_curve));
                if numel(observed_bins) == 1
                    accuracy_curve(:) = accuracy_curve(observed_bins);
                else
                    accuracy_curve = interp1(observed_bins, ...
                        accuracy_curve(observed_bins), (1:100)', 'linear', 'extrap');
                end
                accuracy_array_color = accuracy_curve;
                raw_accuracy_progress = (1:numel(trial_accuracy))' * 100 / numel(trial_accuracy);
                raw_accuracy_valid = trial_accuracy == 1 & ...
                    color_cues(:, 2) > 0 & color_cues(:, 2) < 2500;

                is_switch = [true; cues_post(2:end, 3) ~= cues_post(1:end-1, 3)];
                diff_inp = cues_post(is_switch, :);
                color_switches = diff_inp(diff_inp(:, 3) == color_index, :);
                raw_rtdiff = color_switches(:, 2);
                raw_rt_valid = color_switches(:, 1) == 1 & ...
                    raw_rtdiff > 0 & raw_rtdiff < 2500;
                if ~isempty(raw_rtdiff)
                    raw_rt_progress = (1:numel(raw_rtdiff))' * 100 / numel(raw_rtdiff);
                else
                    raw_rt_progress = zeros(0, 1);
                end
                rtdiffnow = raw_rtdiff(raw_rt_valid);
                if numel(rtdiffnow) < window_length
                    rtdiffnow = [];
                end

                v_array = [];
                rt_array = [];
                if ~isempty(rtdiffnow)
                    for loopn = 1:numel(rtdiffnow)
                        rtsnow = rtdiffnow(loopn);
                        valid_idx = floor(rtsnow);
                        valid_idx(valid_idx < 1) = 1;
                        valid_idx(valid_idx > length(angl)) = length(angl);
                        [~, vnow] = circ_vtest(angl(valid_idx), 0);
                        v_array = [v_array; vnow];
                        rt_array = [rt_array; rtsnow];
                    end
                end
                RT_array_color = rt_array;
                v_array_color = v_array;

                result_key = sprintf('pair%d_set%d_color%g', ...
                    pair_number, setn, color_index);
                if isKey(color_results, result_key)
                    color_data = color_results(result_key);
                else
                    color_data = struct('Pair', pair_number, 'Set', setn, ...
                        'Color', color_index, 'RT', [], 'V', [], 'Accuracy', [], ...
                        'RawRT', [], 'RawRTProgress', [], 'RawRTValid', [], ...
                        'RawV', [], 'RawVProgress', [], 'RawAccuracy', [], ...
                        'RawAccuracyProgress', [], 'RawAccuracyValid', []);
                end
                if ~isempty(RT_array_color)
                    color_data.RT = [color_data.RT, RT_array_color];
                    color_data.V = [color_data.V, v_array_color];
                end
                color_data.Accuracy = [color_data.Accuracy, accuracy_array_color];
                color_data.RawRT = [color_data.RawRT; raw_rtdiff(:)];
                color_data.RawRTProgress = [color_data.RawRTProgress; raw_rt_progress(:)];
                color_data.RawRTValid = [color_data.RawRTValid; raw_rt_valid(:)];
                color_data.RawV = [color_data.RawV; v_array(:)];
                color_data.RawVProgress = [color_data.RawVProgress; raw_rt_progress(raw_rt_valid)];
                color_data.RawAccuracy = [color_data.RawAccuracy; trial_accuracy(:)];
                color_data.RawAccuracyProgress = [color_data.RawAccuracyProgress; raw_accuracy_progress(:)];
                color_data.RawAccuracyValid = [color_data.RawAccuracyValid; raw_accuracy_valid(:)];
                color_results(result_key) = color_data;
            end
        end
        
        if valid_sets_count > 0
            RT_array_sbj = RT_array_sbj ./ valid_sets_count;
            v_array_sbj  = v_array_sbj  ./ valid_sets_count;
            accuracy_array_sbj = accuracy_array_sbj ./ accuracy_sets_count;
            
            RT_array_complete = [RT_array_complete, RT_array_sbj];
            v_array_complete  = [v_array_complete,  v_array_sbj];
            accuracy_array_complete = [accuracy_array_complete, accuracy_array_sbj];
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

x = 1:100;
result_keys = color_results.keys;
if isempty(result_keys)
    error('No per-pair, per-set color data is available to plot.');
end

result_metadata = zeros(numel(result_keys), 3);
for result_idx = 1:numel(result_keys)
    color_data = color_results(result_keys{result_idx});
    result_metadata(result_idx, :) = ...
        [color_data.Pair, color_data.Set, color_data.Color];
end

scale_choice = questdlg( ...
    'How should the RT and V-value y-axes be scaled?', ...
    'Choose y-axis scaling', 'Adjusted', 'Fixed', 'Adjusted');
if isempty(scale_choice)
    error('Y-axis scaling selection was cancelled.');
end

fixed_y_limits = strcmp(scale_choice, 'Fixed');
if fixed_y_limits
    bounds = inputdlg( ...
        {'RT maximum (ms):', 'RT minimum (ms):', ...
         'V-value maximum:', 'V-value minimum:'}, ...
        'Set fixed y-axis limits', [1 35], ...
        {'2500', '0', '1', '-1'});
    if isempty(bounds)
        error('Fixed y-axis limit entry was cancelled.');
    end

    bounds = str2double(bounds);
    if any(~isfinite(bounds)) || bounds(2) >= bounds(1) || ...
            bounds(4) >= bounds(3)
        error(['Enter finite numeric limits, with each maximum greater ' ...
            'than its minimum.']);
    end
    rt_y_limits = [bounds(2), bounds(1)];
    v_y_limits = [bounds(4), bounds(3)];
end

[~, result_order] = sortrows(result_metadata, [1 2 3]);

for result_idx = result_order'
    color_data = color_results(result_keys{result_idx});
    color_index = color_data.Color;
    setn = color_data.Set;
    pair_number = color_data.Pair;
    if isempty(color_data.RT)
        RT_mean = nan(100, 1);
        RT_std = RT_mean;
    else
        RT_mean = mean(color_data.RT, 2);
        RT_std = std(color_data.RT, [], 2);
    end
    if isempty(color_data.V)
        v_mean = nan(100, 1);
        v_std = v_mean;
    else
        v_mean = mean(color_data.V, 2);
        v_std = std(color_data.V, [], 2);
    end
    accuracy_mean = mean(color_data.Accuracy, 2) * 100;
    accuracy_std = std(color_data.Accuracy, [], 2) * 100;

    figure('Name', sprintf('Pair %d - Set %d - Color %g', ...
        pair_number, setn, color_index), 'NumberTitle', 'off');
    set(gcf, 'Position', [200, 100, 1000, 350]);

    subplot(1, 3, 1);
    hold on;
    if isempty(color_data.RawRT)
        plot(NaN, NaN, '.k');
    else
        plot(color_data.RawRTProgress, color_data.RawRT, '.k', 'MarkerSize', 12);
        valid_idx = logical(color_data.RawRTValid);
        plot(color_data.RawRTProgress(valid_idx), color_data.RawRT(valid_idx), ...
            'o', 'MarkerEdgeColor', 'b', 'MarkerSize', 6);
        plot(color_data.RawRTProgress(~valid_idx), color_data.RawRT(~valid_idx), ...
            'x', 'MarkerEdgeColor', 'r', 'MarkerSize', 7);
    end
    xlim([1 100]);
    if fixed_y_limits
        ylim(rt_y_limits);
    end
    xlabel('Trial Progress, %');
    ylabel('RT [ms]');
    if isempty(color_data.RT)
        title(sprintf('Color %g: RT (insufficient data)', color_index));
    else
        title(sprintf('Color %g: RT', color_index));
    end
    grid on;
    hold off;

    subplot(1, 3, 2);
    hold on;
    yline(1.65, 'r-', 'LineWidth', 1.5);
    if isempty(color_data.RawV)
        plot(NaN, NaN, 'o', 'MarkerEdgeColor', 'b');
    else
        plot(color_data.RawVProgress, color_data.RawV, '.', 'Color', [0 0 0], 'MarkerSize', 12);
        plot(color_data.RawVProgress, color_data.RawV, 'o', ...
            'MarkerEdgeColor', 'b', 'MarkerSize', 6);
    end
    xlim([1 100]);
    if fixed_y_limits
        ylim(v_y_limits);
    end
    xlabel('Trial Progress, %');
    ylabel('V-value');
    if isempty(color_data.V)
        title(sprintf('Color %g: V-value (insufficient data)', color_index));
    else
        title(sprintf('Color %g: V-value', color_index));
    end
    grid on;
    hold off;

    subplot(1, 3, 3);
    hold on;
    if isempty(color_data.RawAccuracy)
        plot(NaN, NaN, '.k');
    else
        plot(color_data.RawAccuracyProgress, color_data.RawAccuracy * 100, ...
            '.k', 'MarkerSize', 12);
        valid_idx = logical(color_data.RawAccuracyValid);
        plot(color_data.RawAccuracyProgress(valid_idx), ...
            color_data.RawAccuracy(valid_idx) * 100, 'o', ...
            'MarkerEdgeColor', 'b', 'MarkerSize', 6);
        plot(color_data.RawAccuracyProgress(~valid_idx), ...
            color_data.RawAccuracy(~valid_idx) * 100, 'x', ...
            'MarkerEdgeColor', 'r', 'MarkerSize', 7);
    end
    xlim([1 100]);
    ylim([0 100]);
    xlabel('Trial Progress, %');
    ylabel('Accuracy [%]');
    title(sprintf('Color %g: Accuracy', color_index));
    grid on;
    hold off;

    annotation('textbox', [0.015 0.35 0.03 0.3], ...
        'String', sprintf('Set %d', setn), ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', 'FontWeight', 'bold', ...
        'FontSize', 12, 'Rotation', 90);

    saveas(gcf, fullfile('LearningCurve', ...
        sprintf('LearningCurve_Pair_%d_Set_%d_Color_%g.png', ...
        pair_number, setn, color_index)));
end

% --- 色ごとの有効トライアル数を表示 ---
            unique_colors = unique(valid_diff_inp(:, 3))';
            fprintf('--- %s | Set %d (全体有効数: %d) ---\n', subj_name, setn, length(valid_set_rts));
            for c_id = unique_colors
                c_count = sum(valid_diff_inp(:, 3) == c_id);
                fprintf('   Color %d: 有効トライアル数 = %2d 個 (窓長%dスライド回数 = %2d 回)\n', ...
                    c_id, c_count, window_length, max(0, c_count - window_length + 1));
            end