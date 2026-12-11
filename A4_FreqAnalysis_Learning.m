% ####################################################################
% ###################### 1. SETUP AND INITIALIZATION ###################
% ####################################################################
% Based on A1_FreqAnalysis.m. Adds a "Learning" option:
%   - uses the pair5 files (sets 1..3)
%   - analyzable trial = correct (col1==1) AND non-successive (color differs
%     from previous trial), 0 < RT < 2500 ms
%   - takes the first 10 and last 10 analyzable trials of each set
%   - Beginning group (3x10 = 30 trials) is plotted in the top row,
%     Ending group (3x10 = 30 trials) in the bottom row.

allsets = [nan, 8, 5, 4, 3, 3, 2, 2];
trialseach = [nan, 40, 60, 80 100 120 140 160];
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/exgfit.m'));
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/exgauss'));
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/functions'));
load('darktones.mat');
load('freqpositions.mat');
lw = 3;

% --- Learning condition parameters ---
learningPair      = 5;     % pair condition used for Learning
learningNSets     = 3;     % number of sets
learningNPerEnd   = 10;    % trials taken from beginning / ending of each set
learningTrimStart = true;  % true: drop trials before all colors appeared (same as other conditions)
minRowsColorCheck = 150;  % CSV の行数がこれ以上のときだけ「全色が出たか」をチェック（未満なら全色既出とみなし1試行目から解析）

% Determine data directory relative to this script so relative paths work
mf = mfilename('fullpath');
if isempty(mf)
    baseDir = fileparts(which(mfilename));
else
    baseDir = fileparts(mf);
end

defaultMyDatas = fullfile(baseDir, 'Datas4');
if exist(defaultMyDatas, 'dir')
    selectedDir = uigetdir(defaultMyDatas, 'Select participant folder containing CSV files');
    if selectedDir == 0
        error('No directory selected. Aborting.');
    end
    dataDir = selectedDir;
else
    error('MyDatas folder not found under %s', baseDir);
end

% Discover available CSV files and extract pair/set numbers
fileList = dir(fullfile(dataDir, '*.csv'));
pairNums = nan(length(fileList),1);
for k = 1:length(fileList)
    t = regexp(fileList(k).name, '_pair(\d+)_set(\d+)\.csv$', 'tokens', 'once');
    if ~isempty(t)
        pairNums(k) = str2double(t{1});
    end
end
availablePairs = unique(pairNums(~isnan(pairNums)))';
if isempty(availablePairs)
    error('No matching CSV files with pattern "_pairN_setM.csv" found in %s', dataDir);
end

% Options: pair3, pair4, pair5 (whatever exists) + "Learning"
pairOptions = arrayfun(@(p) sprintf('pair%d', p), availablePairs, 'UniformOutput', false);
condValues  = num2cell(availablePairs);
if ismember(learningPair, availablePairs)
    pairOptions{end+1} = 'Learning';
    condValues{end+1}  = 'Learning';
end
[sel, ok] = listdlg('PromptString', 'Select condition(s) to process', 'SelectionMode', 'multiple', ...
    'ListString', pairOptions, 'ListSize', [240 200]);
if ok == 0
    error('No condition selected. Aborting.');
end
chosenConds = condValues(sel);

% Derive age from the selected data directory name (e.g. '18_Tanaka')
[~, dataDirName] = fileparts(dataDir);
tkn = regexp(dataDirName, '^(\d+)', 'tokens', 'once');
if ~isempty(tkn), ageNum = tkn{1}; else, ageNum = 'XX'; end

% Loop over each selected condition, producing separate figures
for ci = 1:numel(chosenConds)
    isLearning = ischar(chosenConds{ci});
    if isLearning
        wmload   = learningPair;
        max_sets = learningNSets;
        condTag  = 'learning';
        topLabel = 'beginning';
        botLabel = 'ending';
    else
        wmload   = chosenConds{ci};
        max_sets = allsets(wmload);
        condTag  = sprintf('%dpair', wmload);
        topLabel = 'successive';
        botLabel = 'non-successive';
    end

    % Per-condition accumulators
    cues_all = []; cues_same = []; cues_diff = [];
    learn_begin = []; learn_end = [];   % rows of analyzable trials

% ####################################################################
% ######################## DATA LOADING & CLEANING #####################
% ####################################################################
for setn = 1:max_sets
    pattern = fullfile(dataDir, ['*_pair' num2str(wmload) '_set' num2str(setn) '.csv']);
    fl = dir(pattern);
    if isempty(fl)
        warning('Set %d file for pair %d not found in %s. Skipping.', setn, wmload, dataDir);
        continue;
    end
    cues = readmatrix(fullfile(dataDir, fl(1).name));
    if size(cues,1) < size(cues,2)
        cues = cues';
    end

    % --- AUTOMATIC RT UNIT CONVERSION ---
    rt_data = cues(:, 2);
    valid_rt = rt_data(~isnan(rt_data) & rt_data > 0);
    if ~isempty(valid_rt) && max(valid_rt) < 5
        cues(:, 2) = cues(:, 2) * 1000;
        disp(['Set ' num2str(setn) ': RT data converted from seconds to milliseconds.']);
    end

    if size(cues,1) >= minRowsColorCheck
        % Find the trial at which all WMload colors have appeared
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
        for i = 1:size(cues,1)
            if isKey(appeared_map, cues(i,3))
                appeared_map(cues(i,3)) = true;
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

    if isLearning
        % ---------------- LEARNING: first / last N analyzable trials ----------------
        if learningTrimStart
            cl = cues(completeidx:end,:);
        else
            cl = cues;
        end
        cl = cl(~any(isnan(cl(:,1:3)),2),:);
        is_nonsucc = [true; cl(2:end,3) ~= cl(1:end-1,3)];
        if ~learningTrimStart
            is_nonsucc(1) = false;   % very first trial has no predecessor
        end
        analyzable = cl(:,1)==1 & is_nonsucc & cl(:,2)>0 & cl(:,2)<2500;
        an_rows = cl(analyzable,:);
        nA = size(an_rows,1);
        if nA < 2*learningNPerEnd
            warning('Set %d has only %d analyzable trials (<%d); beginning/ending may overlap.', ...
                setn, nA, 2*learningNPerEnd);
        end
        nb = min(learningNPerEnd, nA);
        learn_begin = [learn_begin; an_rows(1:nb,:)];
        learn_end   = [learn_end;   an_rows(end-nb+1:end,:)];
        fprintf('Learning set %d: %d analyzable trials, took first %d / last %d.\n', setn, nA, nb, nb);
    else
        % ---------------- STANDARD: same / diff ----------------
        cues = cues(completeidx:end,:);
        same_inp = cues(logical([0;cues(2:end,3)==cues(1:end-1,3)]),:);
        diff_inp = cues(logical([1;cues(2:end,3)~=cues(1:end-1,3)]),:);
        cues_all  = [cues_all; cues];
        cues_same = [cues_same; same_inp];
        cues_diff = [cues_diff; diff_inp];
    end
end

% ####################################################################
% ################### BEHAVIORAL STATS CALCULATION ###################
% ####################################################################
if isLearning
    % Top row = Beginning, bottom row = Ending
    rtTop = learn_begin(:,2);
    rtBot = learn_end(:,2);
    fprintf('Learning: %d beginning trials, %d ending trials.\n', numel(rtTop), numel(rtBot));
    fprintf('  mean RT beginning = %.1f ms, ending = %.1f ms\n', mean(rtTop), mean(rtBot));
else
    cues_all  = rmmissing(cues_all);
    cues_same = rmmissing(cues_same);
    cues_diff = rmmissing(cues_diff);
    rtTop = cues_same(cues_same(:,1)==1 & cues_same(:,2)<2500,2);  % recent (same)
    rtBot = cues_diff(cues_diff(:,1)==1 & cues_diff(:,2)<2500,2);  % non-recent (diff)
end
rtTop = rtTop(:);
rtBot = rtBot(:);
if isempty(rtTop) || isempty(rtBot)
    warning('No RT data for condition %s. Skipping.', condTag);
    continue;
end

% ####################################################################
% ####################### 4. RT-TFM ANALYSIS SETUP ######################
% ####################################################################
niteration = 500;
lwin = 50;
timewidth = 1:2500;
plotyn = 0;
VarNames = {'zTFM', 'wtnow', 'iter_mean', 'iter_std', 'f', 'relThetaalpha', 'iter_relThetaalpha', 'relThetaalpha_peak', 'iter_relThetaalpha_peak', 'psdnow', 'iter_meanpsd', 'iter_stdpsd', 'psdz', 'wavenow', 'fitresults','z_thetaalpha','peak_z','peakf_z','coi'};
VarRecent = cell(1,numel(VarNames));
[VarRecent{:}] = RT_TFM_v2(rtTop, niteration, lwin, timewidth, plotyn);
VarNonrecent = cell(1,numel(VarNames));
[VarNonrecent{:}] = RT_TFM_v2(rtBot, niteration, lwin, timewidth, plotyn);
waveidx = find(strcmp(VarNames, 'wavenow'));

% ####################################################################
% ########################## 5. FIGURE PLOTTING ######################
% ####################################################################
fsize = 10;
dkt_nonrecent = 7;
dkt_recent = 1;

fig1name = sprintf('00_%sy_%s_freq', ageNum, condTag);
fig1 = figure('Name', fig1name); % Main figure (RT-TFM analysis)
set(fig1,'Position',[50,100,1600,350]);

% --- (5b) RAW RT STRIP PLOT (SEPARATE FIGURE) ---
fig2name = sprintf('00_%sy_%s_dist', ageNum, condTag);
figure('Name', fig2name);
set(gcf,'Position',[100, 100, 700, 500]);
dkt_nonrecent_rgb = darktones{dkt_nonrecent};
dkt_recent_rgb = darktones{dkt_recent};
alpha_val_fill = 0.3;
alpha_val_edge = 0.5;
hold on;

max_overall_density = max(max(VarRecent{waveidx}), max(VarNonrecent{waveidx}));
strip_plot_scaling = max_overall_density * 0.25;

if isLearning
    X_recent = rtTop;
    X_nonrecent = rtBot;
else
    rt_cutoff_filter = cues_all(:, 2) < 2500 & cues_all(:, 2) > 0;
    cues_all_is_same = logical([0; cues_all(2:end, 3) == cues_all(1:end-1, 3)]);
    X_recent = cues_all(cues_all_is_same & rt_cutoff_filter, 2);
    X_nonrecent = cues_all(~cues_all_is_same & rt_cutoff_filter, 2);
end

Y_recent_base = -strip_plot_scaling * 0.5;
Y_recent = Y_recent_base + (rand(size(X_recent)) - 0.5) * (strip_plot_scaling * 0.3);
hRecentStrip = scatter(X_recent, Y_recent, 15, ...
    'MarkerFaceColor', dkt_recent_rgb, 'MarkerEdgeColor', dkt_recent_rgb, ...
    'MarkerFaceAlpha', alpha_val_fill, 'MarkerEdgeAlpha', alpha_val_edge);

Y_nonrecent_base = -strip_plot_scaling * 1.5;
Y_nonrecent = Y_nonrecent_base + (rand(size(X_nonrecent)) - 0.5) * (strip_plot_scaling * 0.3);
hNonrecentStrip = scatter(X_nonrecent, Y_nonrecent, 15, ...
    'MarkerFaceColor', dkt_nonrecent_rgb, 'MarkerEdgeColor', dkt_nonrecent_rgb, ...
    'MarkerFaceAlpha', alpha_val_fill, 'MarkerEdgeAlpha', alpha_val_edge);

area(VarNonrecent{waveidx}, 'FaceColor', darktones{dkt_nonrecent}, 'FaceAlpha', 0.4, ...
    'LineWidth', 2, 'EdgeColor', darktones{dkt_nonrecent});
area(VarRecent{waveidx}, 'LineStyle', ':', 'FaceColor', darktones{dkt_recent}, 'FaceAlpha', 0.1, ...
    'LineWidth', 2, 'EdgeColor', darktones{dkt_recent}, 'EdgeAlpha', 0.5);

ax = gca;
ax.LineWidth = 2; ax.TickDir = 'out'; ax.FontName = 'arial'; ax.FontSize = fsize * 1.5;
ylim([strip_plot_scaling * -2.5, max_overall_density * 1.1]);
xlim([0 2500]);
xlabel('RT [ms]');
density_tick_max = ceil(max_overall_density * 100) / 100;
y_ticks_pos = linspace(0, density_tick_max, 3);
y_labels_pos = arrayfun(@(x) sprintf('%.2f', x), y_ticks_pos, 'UniformOutput', false);
set(ax, 'YTick', y_ticks_pos, 'YTickLabel', y_labels_pos);
ylabel('Density');
set(ax, 'box', 'off');
legend([hRecentStrip, hNonrecentStrip], {topLabel, botLabel}, 'Location', 'southeast');

% --- RETURN TO MAIN FIGURE ---
figure(fig1);

% ####################################################################
% ########################## FIGURE PLOTTING: Z-TFM ####################
% ####################################################################
zTFMidx = find(strcmp(VarNames, 'zTFM'));
coi = VarRecent{strcmp(VarNames, 'coi')};
spZ   = [2 8];
Vars  = {VarRecent, VarNonrecent};
rowLb = {topLabel, botLabel};
for r = 1:2
    subplot(2,6,spZ(r));
    imagesc(Vars{r}{zTFMidx});
    hold on;
    area(coi,'FaceColor','w','FaceAlpha',0.5,'LineWidth',2,'EdgeColor','none');
    axis xy
    yticks([pos4,pos8,pos16,pos32]);
    yticklabels([4,8,16,32]);
    ylim([pos3 35]);
    ax = gca;
    ax.LineWidth = 2; ax.TickDir = 'out'; ax.FontName = 'arial';
    set(ax,'box','off');
    xlabel('Time [ms]');
    ylabel('Frequency [Hz]');
    title(rowLb{r});
    set(gca,'FontSize',fsize);
    cb = colorbar;
    cb.Label.String = 'Z value';
    cb.Color = 'white';
    cb.Location = 'east';
    caxis([0 3]);
end

% ####################################################################
% ########################### FIGURE PLOTTING: PSD #####################
% ####################################################################
spPSD  = [4 10];
spPSDz = [3 9];
dkts   = [dkt_recent dkt_nonrecent];
for r = 1:2
    V = Vars{r};
    dkt = dkts(r);

    % Raw PSD vs. surrogate
    subplot(2,6,spPSD(r));
    psdnow       = V{strcmp(VarNames,'psdnow')};
    iter_meanpsd = V{strcmp(VarNames,'iter_meanpsd')};
    iter_stdpsd  = V{strcmp(VarNames,'iter_stdpsd')};
    hold on;
    plot(iter_meanpsd,':','LineWidth',5,'Color',darktones{dkt});
    ar = area([iter_meanpsd - iter_stdpsd, 2.*iter_stdpsd], 'LineWidth',1,'LineStyle',':', ...
        'FaceColor','k','FaceAlpha',0.1,'EdgeColor','k');
    set(ar(1),'FaceColor','none');
    plot(psdnow,'LineWidth',5,'Color',darktones{dkt});
    xticks([pos4,pos8,pos16,pos32]);
    xticklabels([4,8,16,32]);
    xlim([pos3 35]);
    ax = gca;
    ax.LineWidth = 2; ax.TickDir = 'out'; ax.FontName = 'arial';
    set(ax,'box','off');
    xlabel('Frequency [Hz]');
    ylabel('Amp. [a.u.]');
    set(gca,'FontSize',fsize);
    ylim padded;

    % Z-scored PSD
    subplot(2,6,spPSDz(r));
    psdz = V{strcmp(VarNames,'psdz')};
    hold on;
    plot(psdz,'LineWidth',5,'Color',darktones{dkt});
    yline(0);
    xticks([pos4,pos8,pos16,pos32]);
    xticklabels([4,8,16,32]);
    ylim([-2.5 4]);
    xlim([pos3 35]);
    ax = gca;
    ax.LineWidth = 2; ax.TickDir = 'out'; ax.FontName = 'arial';
    set(ax,'box','off');
    xlabel('Frequency [Hz]');
    ylabel('Z-Amp. [a.u.]');
    set(gca,'FontSize',fsize);
end

end % loop over chosenConds
