% Determine script base directory (works when run as function or script)
mf = mfilename('fullpath');
if isempty(mf)
    try
        editorFile = matlab.desktop.editor.getActiveFilename;
        baseDir = fileparts(editorFile);
    catch
        baseDir = pwd;
    end
else
    baseDir = fileparts(mf);
end

mydatasRoot = fullfile(baseDir, 'Datas4');
if ~isfolder(mydatasRoot)
    warning('Directory not found: %s', mydatasRoot);
    return;
end

csvFiles = dir(fullfile(mydatasRoot, '**', '*.csv'));
if isempty(csvFiles)
    warning('No CSV files under %s', mydatasRoot);
    return;
end

% Keep only files whose name contains pair3, pair4 or pair5 (case-insensitive)
mask = false(size(csvFiles));
for ii = 1:numel(csvFiles)
    if ~isempty(regexpi(csvFiles(ii).name, 'pair\s*[345]'))
        mask(ii) = true;
    end
end
csvFiles = csvFiles(mask);
if isempty(csvFiles)
    warning('No CSV files with pair3/pair4/pair5 under %s', mydatasRoot);
    return;
end

% Aggregate per-label RTs and collect per-file condition stats
statsMap = containers.Map();
fileStats = struct('filename',{}, 'condition',{}, 'corRTs',{}, 'wroRTs',{}, 'accuracy',{}, 'meanCorRT',{}, 'participant',{}, 'label',{});
for k = 1:numel(csvFiles)
    fn = csvFiles(k).name;
    % labels: first two tokens separated by '_' or space
    tokens = regexp(fn, '[_ ]+', 'split');
    if numel(tokens) >= 2
        label = strtrim([tokens{1} ' ' tokens{2}]);
    else
        label = tokens{1};
    end

    fullpath = fullfile(csvFiles(k).folder, fn);
    try
        data = readmatrix(fullpath);
    catch
        try
            data = table2array(readtable(fullpath));
        catch
            warning('Could not read %s — skipping.', fullpath);
            continue;
        end
    end

    if size(data,2) < 2
        continue;
    end

    % Normalize RT units (if RTs appear to be in seconds)
    rtcol = data(:,2);
    valid_rt = rtcol(~isnan(rtcol) & rtcol>0);
    if ~isempty(valid_rt) && max(valid_rt) < 5
        data(:,2) = data(:,2) * 1000;
    end

    cor_mask = data(:,1) == 1 & data(:,2) > 0 & data(:,2) < 2500;
    wro_mask = data(:,1) == 0 & data(:,2) > 0 & data(:,2) < 2500;
    corRTs = data(cor_mask, 2);
    wroRTs = data(wro_mask, 2);

    if isKey(statsMap, label)
        s = statsMap(label);
        s.cor = [s.cor; corRTs];
        s.wro = [s.wro; wroRTs];
        statsMap(label) = s;
    else
        s.cor = corRTs;
        s.wro = wroRTs;
        statsMap(label) = s;
    end

    % determine condition for this file (pair3/pair4/pair5)
    ctok = regexp(lower(fn), 'pair\s*([345])', 'tokens', 'once');
    if ~isempty(ctok)
        condition = ['pair' ctok{1}];
    else
        condition = 'other';
    end

    % per-file aggregate: accuracy and mean correct RT
    nc = numel(corRTs);
    nw = numel(wroRTs);
    total = nc + nw;
    if total > 0
        acc = nc / total;
    else
        acc = NaN;
    end
    if nc > 0
        mcor = mean(corRTs);
    else
        mcor = NaN;
    end

    fs.filename = fn;
    fs.condition = condition;
    fs.corRTs = corRTs;
    fs.wroRTs = wroRTs;
    fs.accuracy = acc;
    fs.meanCorRT = mcor;
    [~, participantBasename] = fileparts(csvFiles(k).folder);
    fs.participant = participantBasename;
    fs.label = label;
    fileStats(end+1) = fs;
end

labels = statsMap.keys;
labels = sort(labels); % sort labels for consistent ordering
n = numel(labels);
meanCor = nan(n,1); stdCor = nan(n,1);
meanWro = nan(n,1); stdWro = nan(n,1);
for i = 1:n
    s = statsMap(labels{i});
    if ~isempty(s.cor)
        meanCor(i) = mean(s.cor);
        stdCor(i) = std(s.cor);
    end
    if ~isempty(s.wro)
        meanWro(i) = mean(s.wro);
        stdWro(i) = std(s.wro);
    end
end

values = [meanCor, meanWro];
errors = [stdCor, stdWro];

% Plot grouped bar with error bars in a separate figure (won't touch other figs)
fig = figure('Name','Participant RT: Correct vs Wrong','NumberTitle','off');
set(fig,'Position',[200,200,1000,420]);
clf;

b = bar(values, 'grouped');
disp(values)
disp(b)
disp(size(b))
% define colormap array and apply
cmap = [0.2 0.6 0.8; 0.8 0.3 0.3];
colormap(cmap);

% A single data row is plotted as one Bar object with two categories.
if numel(b) == 1
    b.FaceColor = 'flat';
    b.CData = cmap;
else
    for bi = 1:min(numel(b), size(values,2))
        if isa(b(bi), 'matlab.graphics.chart.primitive.Bar')
            b(bi).FaceColor = 'flat';
            b(bi).CData = repmat(cmap(bi,:), n, 1);
        end
    end
end

hold on;
% Compute x positions and first plot individual jittered points for each group
[ngroups, nbars] = size(values);
groupwidth = min(0.8, nbars/(nbars+1.5));
for bi = 1:nbars
    for gi = 1:ngroups
        s = statsMap(labels{gi});
        if bi == 1
            pts = s.cor;
            col = cmap(1,:);
        else
            pts = s.wro;
            col = cmap(2,:);
        end
        if isempty(pts)
            continue;
        end
        xcenters = (1:ngroups) - groupwidth/2 + (2*bi-1) * groupwidth / (2*nbars);
        xcenter = xcenters(gi);
        jitter = (rand(size(pts)) - 0.5) * (groupwidth/(nbars)) * 0.3;
        xs = xcenter + jitter;
        scatter(xs, pts, 10, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'k', 'MarkerFaceAlpha', 0.85, 'MarkerEdgeAlpha', 0.5);
    end
end

% Draw I-shaped errorbars on top of the points/bars
for bi = 1:nbars
    x = (1:ngroups) - groupwidth/2 + (2*bi-1) * groupwidth / (2*nbars);
    hE = errorbar(x, values(:,bi), errors(:,bi), 'Color', 'k', 'linestyle', 'none', 'LineWidth', 1.5, 'CapSize', 8);
    try
        uistack(hE, 'top');
    catch
        % uistack may not apply to some MATLAB versions/objects; ignore if so
    end
end

% Build ordered participant list (first-seen order) and assign two-digit IDs
participantsOrdered = {};
for k = 1:numel(fileStats)
    p = fileStats(k).participant;
    if isempty(p), continue; end
    if ~any(strcmp(participantsOrdered, p))
        participantsOrdered{end+1} = p; %#ok<SAGROW>
    end
end

participantIdMap = containers.Map();
for pi = 1:numel(participantsOrdered)
    participantIdMap(participantsOrdered{pi}) = pi;
end

% Display label per participant: use first two chars of label as age token
displayLabels = cell(n,1);
for ii = 1:n
    lab = labels{ii}; if isstring(lab), lab = char(lab); end
    ageToken = lab(1:min(2,end));
    % find a fileStats entry with this label to determine participant
    idx = find(strcmp({fileStats.label}, labels{ii}), 1, 'first');
    if isempty(idx)
        pid = 0; pname = '';
    else
        pname = fileStats(idx).participant;
        if isKey(participantIdMap, pname)
            pid = participantIdMap(pname);
        else
            pid = 0;
        end
    end
    if pid==0
        displayLabels{ii} = sprintf('%sy', ageToken);
    else
        displayLabels{ii} = sprintf('%02d(%sy)', pid, ageToken);
    end
end

xticks(1:n);
xticklabels(displayLabels);
xtickangle(45);
ylabel('RT [ms]');
xlabel('Participant (first two filename tokens)');
legend({'Correct','Wrong'}, 'Location','southeast');
title('Mean RT per Participant (mean ± std)');
set(gca,'FontName','Arial','FontSize',10);
box off;
hold off;

% -------------------- Participant x Condition matrices ------------------
% Build matrices of accuracy and mean-correct-RT per participant x condition
conds = {'pair3','pair4','pair5'};
ncnd = numel(conds);
accMat = nan(n, ncnd);
accStd = nan(n, ncnd);
rtMat = nan(n, ncnd);
rtStd = nan(n, ncnd);
for i = 1:n
    lab = labels{i};
    for ci = 1:ncnd
        c = conds{ci};
        sel = strcmp({fileStats.label}, lab) & strcmp({fileStats.condition}, c);
        if any(sel)
            vals = [fileStats(sel).accuracy];
            accMat(i,ci) = mean(vals, 'omitnan');
            accStd(i,ci) = std(vals, 'omitnan');
            % concatenate all correct-trial RTs across matching files
            concatRT = [];
            idxs = find(sel);
            for jj = 1:numel(idxs)
                f = fileStats(idxs(jj));
                if ~isempty(f.corRTs)
                    concatRT = [concatRT; f.corRTs(:)];
                end
            end
            if ~isempty(concatRT)
                rtMat(i,ci) = mean(concatRT, 'omitnan');
                rtStd(i,ci) = std(concatRT, 'omitnan');
            else
                rtMat(i,ci) = NaN;
                rtStd(i,ci) = NaN;
            end
        end
    end
end

% Plot grouped bars per participant: Accuracy by condition
figAcc = figure('Name','Participant Accuracy by Condition','NumberTitle','off');
set(figAcc,'Position',[250,250,1000,420]);
clf;
barAcc = bar(accMat*100, 'grouped');
hold on;
colors = lines(ncnd);
for bi = 1:ncnd
    barAcc(bi).FaceColor = colors(bi,:);
end

% overlay individual file points (semi-transparent) per participant & condition
[ngroups, nbars] = size(accMat);
groupwidth = min(0.8, nbars/(nbars+1.5));
for bi = 1:nbars
    xcenters = (1:ngroups) - groupwidth/2 + (2*bi-1) * groupwidth / (2*nbars);
    for gi = 1:ngroups
        lab = labels{gi}; c = conds{bi};
        sel = strcmp({fileStats.label}, lab) & strcmp({fileStats.condition}, c);
        if any(sel)
            pts = [fileStats(sel).accuracy] * 100;
            jitter = (rand(size(pts)) - 0.5) * (groupwidth/(nbars)) * 0.6;
            xs = xcenters(gi) + jitter;
            scatter(xs, pts, 26, 'MarkerFaceColor', colors(bi,:), 'MarkerEdgeColor', 'k', 'MarkerFaceAlpha', 0.45, 'MarkerEdgeAlpha', 0.35);
        end
    end
end

% add errorbars per group and bring them to front
for bi = 1:nbars
    x = (1:ngroups) - groupwidth/2 + (2*bi-1) * groupwidth / (2*nbars);
    hE = errorbar(x, accMat(:,bi)*100, accStd(:,bi)*100, 'k', 'linestyle', 'none', 'LineWidth', 1, 'CapSize',6);
    try; uistack(hE, 'top'); end
end
xticks(1:n);
xticklabels(displayLabels);
xtickangle(45);
ylabel('Accuracy [%]');
xlabel('Participant');
title('Accuracy per Participant by Condition');
legend(conds, 'Location','southeast');
ylim([0 100]);
box off; set(gca,'FontName','Arial','FontSize',10);
hold off;

% Plot grouped bars per participant: Mean Correct RT by condition
figRT = figure('Name','Participant Mean Correct RT by Condition','NumberTitle','off');
set(figRT,'Position',[260,260,1000,420]);
clf;
barRT = bar(rtMat, 'grouped');
hold on;
for bi = 1:ncnd
    barRT(bi).FaceColor = colors(bi,:);
end
% overlay individual file points (semi-transparent) per participant & condition
[ngroups, nbars] = size(rtMat);
groupwidth = min(0.8, nbars/(nbars+1.5));
for bi = 1:nbars
    xcenters = (1:ngroups) - groupwidth/2 + (2*bi-1) * groupwidth / (2*nbars);
    for gi = 1:ngroups
        lab = labels{gi}; c = conds{bi};
        sel = strcmp({fileStats.label}, lab) & strcmp({fileStats.condition}, c);
        if any(sel)
            % collect all trial-level correct RTs across matching files
            concatRT = [];
            idxs = find(sel);
            for jj = 1:numel(idxs)
                f = fileStats(idxs(jj));
                if ~isempty(f.corRTs)
                    concatRT = [concatRT; f.corRTs(:)];
                end
            end
            pts = concatRT(~isnan(concatRT));
            if isempty(pts), continue; end
            jitter = (rand(size(pts)) - 0.5) * (groupwidth/(nbars)) * 0.6;
            xs = xcenters(gi) + jitter;
            scatter(xs, pts, 18, 'MarkerFaceColor', colors(bi,:), 'MarkerEdgeColor', 'k', 'MarkerFaceAlpha', 0.45, 'MarkerEdgeAlpha', 0.25);
        end
    end
end
% add errorbars per group and bring them to front
for bi = 1:nbars
    x = (1:ngroups) - groupwidth/2 + (2*bi-1) * groupwidth / (2*nbars);
    hE = errorbar(x, rtMat(:,bi), rtStd(:,bi), 'k', 'linestyle', 'none', 'LineWidth', 1, 'CapSize',6);
    try; uistack(hE, 'top'); end
end
xticks(1:n);
xticklabels(displayLabels);
xtickangle(45);
ylabel('RT [ms]');
xlabel('Participant');
title('Mean Correct RT per Participant by Condition');
legend(conds, 'Location','southeast');
box off; set(gca,'FontName','Arial','FontSize',10);
hold off;

% --------------------------- Condition-level summaries -----------------
% Compute mean accuracy and mean correct-RT per condition (pair3/pair4/pair5)
conds = {'pair3','pair4','pair5'};
ncnd = numel(conds);
condAccMean = nan(ncnd,1); condAccStd = nan(ncnd,1);
condRTMean = nan(ncnd,1); condRTStd = nan(ncnd,1);
for ci = 1:ncnd
    c = conds{ci};
    sel = strcmp({fileStats.condition}, c);
    if any(sel)
        accs = [fileStats(sel).accuracy];
        rts = [fileStats(sel).meanCorRT];
        condAccMean(ci) = mean(accs,'omitnan');
        condAccStd(ci) = std(accs, 'omitnan');
        condRTMean(ci) = mean(rts,'omitnan');
        condRTStd(ci) = std(rts, 'omitnan');
    end
end