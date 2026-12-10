% ####################################################################
% ################ B1: AGE DISTRIBUTION (joke slide) #################
% ####################################################################
% 研究発表用のネタ画像。A1_FreqAnalysis.m の分布図 (dist) と同じ見た目で、
% 参加者の年齢分布 (60-90歳 x 30人) + 23歳のデータポイント1つを描画する。
% ※ データはダミー (正確さは気にしない)
close all;
clear all;

addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-2ndTerm/functions'));
load('darktones.mat');

% Determine script directory (for saving)
mf = mfilename('fullpath');
if isempty(mf)
    baseDir = fileparts(which(mfilename));
else
    baseDir = fileparts(mf);
end

% ####################################################################
% ######################### DUMMY DATA ###############################
% ####################################################################
rng(23);                                   % 再現性のため固定 (23歳に因んで)
nElder   = 50;
ageElder = round(76 + 7 * randn(nElder, 1));   % 60-90歳くらい (平均76, SD7)
ageElder = min(max(ageElder, 60), 90);
ageYoung = 23;                             % 一人だけ若者
ageAll   = [ageElder; ageYoung];

% ####################################################################
% ##################### DENSITY (Gaussian KDE) #######################
% ####################################################################
xgrid = 0:0.1:100;
bw    = 4;                                 % bandwidth [years]
kde   = @(d) mean(exp(-0.5 * ((xgrid - d) ./ bw).^2), 1) ./ (bw * sqrt(2*pi));
densAll = kde(ageAll(:));                  % 全員 (23歳の小さなコブ込み)

% ####################################################################
% ########################## FIGURE PLOTTING #########################
% ####################################################################
fsize = 10;
figname = 'AgeDistribution';
figure('Name', figname);
set(gcf, 'Position', [100, 100, 700, 500]);

dkt_elder = 7;    % A1 の non-successive と同じ色
dkt_young = 1;    % A1 の successive と同じ色
elder_rgb = darktones{dkt_elder};
young_rgb = darktones{dkt_young};
alpha_val_fill = 0.3;
alpha_val_edge = 0.5;

hold on;

% 1. SCALING FACTOR for the Strip Plot
max_overall_density = max(densAll);
strip_plot_scaling  = max_overall_density * 0.25;

% 2. STRIP PLOT (below the x-axis)
Y_elder_base = -strip_plot_scaling * 1.0;
Y_elder = Y_elder_base + (rand(size(ageElder)) - 0.5) * (strip_plot_scaling * 0.6);
hElder = scatter(ageElder, Y_elder, 40, ...
    'MarkerFaceColor', elder_rgb, 'MarkerEdgeColor', elder_rgb, ...
    'MarkerFaceAlpha', alpha_val_fill, 'MarkerEdgeAlpha', alpha_val_edge);

hYoung = scatter(ageYoung, Y_elder_base, 120, ...
    'MarkerFaceColor', young_rgb, 'MarkerEdgeColor', 'k', ...
    'LineWidth', 1.5, 'MarkerFaceAlpha', 0.9);

% 3. DENSITY (area)
area(xgrid, densAll, ...
    'FaceColor', elder_rgb, ...
    'FaceAlpha', 0.4, ...
    'LineWidth', 2, ...
    'EdgeColor', elder_rgb);

% 4. ANNOTATION for the lone young participant
% text(ageYoung, Y_elder_base - strip_plot_scaling * 0.9, sprintf('%d y', ageYoung), ...
%     'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
%     'FontName', 'arial', 'FontSize', fsize * 1.3, 'FontWeight', 'bold', ...
%     'Color', young_rgb);

% 5. FINAL AXIS ADJUSTMENTS
ax = gca;
ax.LineWidth = 2;
ax.TickDir = 'out';
ax.FontName = 'arial';
ax.FontSize = fsize * 1.5;

ylim([strip_plot_scaling * -2.5, max_overall_density * 1.1]);
xlim([0 100]);
xticks(0:20:100);
xlabel('Age');

density_tick_max = ceil(max_overall_density * 100) / 100;
y_ticks_pos  = linspace(0, density_tick_max, 3);
y_labels_pos = arrayfun(@(x) sprintf('%.2f', x), y_ticks_pos, 'UniformOutput', false);
set(ax, 'YTick', y_ticks_pos, 'YTickLabel', y_labels_pos);
ylabel('Density');
set(ax, 'box', 'off');

legend([hElder, hYoung], {sprintf('参加者', nElder), '私'}, ...
    'Location', 'northwest');

% ####################################################################
% ############################## SAVE ################################
% ####################################################################
outputDir = uigetdir(baseDir, 'Select directory to save generated graph');
if ~isequal(outputDir, 0)
    saveas(gcf, fullfile(outputDir, [figname '.png']));
end
