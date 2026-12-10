% E07 - Behavioral learning curve analysis (RT and V-value)
wmload = 5;
%significantline = 1.96;
significantline = -10;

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

datasetOptions = {
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5'}, ...
    {'DatasOld'}, ...
    {'DatasYoung'}, ...
    {'DatasYoungPrev'}, ...
    {'DatasYoungAfter'}, ...
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5'}, ...
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5'}, ...
    {'Datas1', 'Datas2', 'Datas3', 'Datas4', 'Datas5'}, ...
    {'SelectedIndividuals'}
};
datasetLabels = {
    'Datas1, Datas2, Datas3, Datas4, Datas5', ...
    'DatasOld', ...
    'DatasYoung', ...
    'DatasYoungPrev', ...
    'DatasYoungAfter', ...
    'Individual', ...
    'LaterIndividual', ...
    'Individual All', ...
    'SelectedIndividuals'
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
reactionTimeColumn = 2;
selectedIndividualsDataset = numel(datasetOptions);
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

saveas(gcf, fullfile('LearningCurve', 'LearningCurve.png'));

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