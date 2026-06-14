% 20251020
% コード整理

% close all;

%<<<書きかえ>>>
wmload = 2; % 2,3,4,5...条件に応じて
%<<<書きかえend>>>

% 以下は条件ごとのセット数と試行数
allsets = [nan, 8, 5, 4, 3, 3, 2, 2]; % 1,2,3,4,5-pairに対応
trialseach = [nan, 40, 60, 80 100 120 140 160];

%<<<書きかえ>>>
addpath(genpath('/Users/kaiida/Documents/MATLAB/RetrievalRhythm-main/functions')); % これは以下のDropboxにある
% https://www.dropbox.com/work/Ideriha%20Takuya/%E7%89%9B%E5%B1%B1%E7%A0%94%E7%A9%B6%E4%BC%9A_%E5%85%B1%E6%9C%89/Codes/Ideriha
% 必要なものはdarktones.mat, freqpositions.mat, RT_TFM_v2.m, KernelDensity.mあたりだと思う。
load('darktones.mat');
load('freqpositions.mat');
%<<<書きかえend>>>

% 線の太さ
lw = 3;

% まずは各条件における行動の振動を解析
% cuesをsuccessive/non-successiveに分ける

%<<<書きかえ>>>
subjid = 01; % ここを設定する必要あり
%<<<書きかえend>>>

% 以下は行動データ（反応時間等）を格納するもの。
% 360試行にしているのは、余分に枠を取っておいて後で削除するため。
cues_all = nan(360,3); 
cues_same = nan(360,3); % sameは直前と同じ色が出た場合、diffはそれ以外。
cues_diff = nan(360,3);

rt1diff = [];
rt2diff = [];


%% データの整理
for setn = 1:allsets(wmload) % セット番号だけループ（L2条件では8回etc）
    
    %<<<書きかえ>>>
    % ここでデータロードのコードを書く。
    cues = readmatrix(['data_example/id01Kai/patterntask2_id01Kai_set' num2str(setn) '.csv'])';
    % ✅ 今loadで書いてるけど今回は.matではなく.csvのファイルをロードするから、readmatrixに書き換える必要があるかも。
    %<<<書きかえend>>>

    cues(:,2) = cues(:,2) .* 1000; % 反応時間の秒をミリ秒に変える。
    
    % 全てのアイテムが出揃うまでは解析に含めない（5ペア条件での1試行目とか2試行目とかは、もはや2ペア条件とかと変わらないので除外するという意図）
    switch wmload
        case 2
            appeared = [false,false];
            for i = 1:length(cues)
                switch cues(i,3)
                    case 1
                        appeared(1) = true;
                    case 2
                        appeared(2) = true;
                end
                if all(appeared)
                    completeidx = i;
                    break;
                end
            end
        case 3
            appeared = [false,false,false];
            for i = 1:length(cues)
                switch cues(i,3)
                    case 1
                        appeared(1) = true;
                    case 2
                        appeared(2) = true;
                    case 3
                        appeared(3) = true;
                end
                if all(appeared)
                    completeidx = i;
                    break;
                end
            end
        case 4
            appeared = [false,false,false,false];
            for i = 1:length(cues)
                switch cues(i,3)
                    case 1
                        appeared(1) = true;
                    case 2
                        appeared(2) = true;
                    case 3
                        appeared(3) = true;
                    case 4
                        appeared(4) = true;
                end
                if all(appeared)
                    completeidx = i;
                    break;
                end
            end
        case 5
            appeared = [false,false,false,false,false];
            for i = 1:length(cues)
                switch cues(i,3)
                    case 1
                        appeared(1) = true;
                    case 2
                        appeared(2) = true;
                    case 3
                        appeared(3) = true;
                    case 4
                        appeared(4) = true;
                    case 5
                        appeared(5) = true;
                end
                if all(appeared)
                    completeidx = i;
                    break;
                end
            end
        case 6
            appeared = [false,false,false,false,false,false];
            for i = 1:length(cues)
                switch cues(i,3)
                    case 1
                        appeared(1) = true;
                    case 2
                        appeared(2) = true;
                    case 3
                        appeared(3) = true;
                    case 4
                        appeared(4) = true;
                    case 5
                        appeared(5) = true;
                    case 6
                        appeared(6) = true;
                end
                if all(appeared)
                    completeidx = i;
                    break;
                end
            end
        case 7
            appeared = [false,false,false,false,false,false,false];
            for i = 1:length(cues)
                switch cues(i,3)
                    case 1
                        appeared(1) = true;
                    case 2
                        appeared(2) = true;
                    case 3
                        appeared(3) = true;
                    case 4
                        appeared(4) = true;
                    case 5
                        appeared(5) = true;
                    case 6
                        appeared(6) = true;
                    case 7
                        appeared(7) = true;
                end
                if all(appeared)
                    completeidx = i;
                    break;
                end
            end
        case 8
            appeared = [false,false,false,false,false,false,false,false];
            for i = 1:length(cues)
                switch cues(i,3)
                    case 1
                        appeared(1) = true;
                    case 2
                        appeared(2) = true;
                    case 3
                        appeared(3) = true;
                    case 4
                        appeared(4) = true;
                    case 5
                        appeared(5) = true;
                    case 6
                        appeared(6) = true;
                    case 7
                        appeared(7) = true;
                    case 8
                        appeared(8) = true;
                end
                if all(appeared)
                    completeidx = i;
                    break;
                end
            end
    end
    
    % 出揃って以降のみを対象にする
    cues = cues(completeidx:end,:);
    
    % 以下でセット間の行動データを統合している。same_inpなどはこのセットのみ→cues_sameなどはセット間で統合。
    same_inp = cues(logical([0;cues(2:end,3)==cues(1:end-1,3)]),:);
    diff_inp = cues(logical([1;cues(2:end,3)~=cues(1:end-1,3)]),:);
    cues_all(1+(setn-1)*length(cues(:,1)):length(cues(:,1))+(setn-1)*length(cues(:,1)),:) = cues;
    cues_same(1+(setn-1)*trialseach(wmload):(setn-1)*trialseach(wmload)+length(same_inp),:) = same_inp;
    cues_diff(1+(setn-1)*trialseach(wmload):(setn-1)*trialseach(wmload)+length(diff_inp),:) = diff_inp;
    

    % 以下使ってるか？
    rtnow = cues(cues(:,1)==1 & cues(:,2)<1500,2);
    rtdiffnow = diff_inp(diff_inp(:,1)==1 & diff_inp(:,2)<1500 ,2);
    lenrtdiff = length(rtdiffnow);
    
end

% 以下はすでにアイテムが出揃った後のものとなっている
cues_all = rmmissing(cues_all); % rmmissingはnanをカットしてるだけ。
cues_same = rmmissing(cues_same);
cues_diff = rmmissing(cues_diff);

% 以下は正答率の算出。
aveHRsame = mean(cues_same(:,1));
aveHRdiff = mean(cues_diff(:,1));

% これは反応時間のみを抽出してる。かつ、1500ms以内のものにしているのは、1500msの瞬間に回答のアルファベットが出るから、それ以降のものを無視する意味合い。
rtsame_cor = cues_same(cues_same(:,1)==1 & cues_same(:,2)<1500,2);
rtdiff_cor = cues_diff(cues_diff(:,1)==1 & cues_diff(:,2)<1500,2);
rtdiff_wro = cues_diff(cues_diff(:,1)==0 & cues_diff(:,2)<1500,2);
% sameでwroを出してないのは、多分解析してないからというだけ。

% 反応時間の平均および中央値を算出
aveRTsame = mean(rtsame_cor);
aveRTdiff = mean(rtdiff_cor);
medianRTsame = median(rtsame_cor);
medianRTdiff = median(rtdiff_cor);


%% 周波数関連の解析
% 以下は複雑なものもあるので詳しくは聞いてください
niteration = 500; % これは統計に用いるパラメータ
lwin = 50; % これは波形抽出の滑らかさに当たるもの（移動平均の窓の長さ）
timewidth = 1:1500; % 解析対象とする区間（今回は1500msで回答が出るのでそこまでとしている）
plotyn = 0; % RT_TFM_v2関数でplotまでするかどうか。1にするとプロットする。

% 以下はRT_TFM_v2.mの関数で解析してるので、そちらも参照。

% まずはRecentから（Recentはsameと同じ意味）
[zTFM,wtnow,iter_mean,iter_std,f,relThetaalpha,iter_relThetaalpha,relThetaalpha_peak,iter_relThetaalpha_peak,psdnow,iter_meanpsd,iter_stdpsd,psdz,wavenow,Fitresults,z_thetaalpha,peak_z,peakf_z,coi] = RT_TFM_v2(rtsame_cor, niteration, lwin, timewidth, plotyn);
VarRecent = {zTFM,wtnow,iter_mean,iter_std,f,relThetaalpha,iter_relThetaalpha,relThetaalpha_peak,iter_relThetaalpha_peak,psdnow,iter_meanpsd,iter_stdpsd,psdz,wavenow,Fitresults,z_thetaalpha,peak_z,peakf_z,coi};
VarNames = {'zTFM', 'wtnow', 'iter_mean', 'iter_std', 'f', 'relThetaalpha', 'iter_relThetaalpha', 'relThetaalpha_peak', 'iter_relThetaalpha_peak', 'psdnow', 'iter_meanpsd', 'iter_stdpsd', 'psdz', 'wavenow', 'fitresults','z_thetaalpha','peak_z','peakf_z','coi'};

%<<<書きかえ>>>
if isempty(rtsame_cor)
    warning('rtsame_cor is empty. Skipping RT_TFM_v2 for Recent.');
    VarRecent = cell(1,19);
else
    [zTFM,wtnow,iter_mean,iter_std,f,relThetaalpha,iter_relThetaalpha,...
     relThetaalpha_peak,iter_relThetaalpha_peak,psdnow,iter_meanpsd,...
     iter_stdpsd,psdz,wavenow,Fitresults,z_thetaalpha,peak_z,peakf_z,coi] ...
     = RT_TFM_v2(rtsame_cor, niteration, lwin, timewidth, plotyn);
    VarRecent = {zTFM,wtnow,iter_mean,iter_std,f,relThetaalpha,...
        iter_relThetaalpha,relThetaalpha_peak,iter_relThetaalpha_peak,...
        psdnow,iter_meanpsd,iter_stdpsd,psdz,wavenow,Fitresults,...
        z_thetaalpha,peak_z,peakf_z,coi};
end

% Non-recent（Non-recentはdiffと同じ意味）
% [zTFM,wtnow,iter_mean,iter_std,f,relThetaalpha,iter_relThetaalpha,relThetaalpha_peak,iter_relThetaalpha_peak,psdnow,iter_meanpsd,iter_stdpsd,psdz,wavenow,Fitresults,z_thetaalpha,peak_z,peakf_z,coi] = RT_TFM_v2(rtdiff_cor, niteration, lwin, timewidth, plotyn);
% VarNonrecent = {zTFM,wtnow,iter_mean,iter_std,f,relThetaalpha,iter_relThetaalpha,relThetaalpha_peak,iter_relThetaalpha_peak,psdnow,iter_meanpsd,iter_stdpsd,psdz,wavenow,Fitresults,z_thetaalpha,peak_z,peakf_z,coi};

%<<<書きかえend>>>

waveidx = find(strcmp(VarNames, 'wavenow'));

%% 左右軸RT分布
% 以下はプロットしてくだけ

figure;
set(gcf,'Position',[50,100,1600,350]);

subplot(2,6,1);
yyaxis left
dkt1 = 1;
area(VarRecent{waveidx},'LineStyle',':','FaceColor',darktones{dkt1},'FaceAlpha',0.1,'LineWidth',2,'EdgeColor',darktones{dkt1},'EdgeAlpha',1);
hold on;

%<<<書きかえ>>>
ymax = max(VarRecent{waveidx}, [], 'omitnan'); % NaNを無視して最大値を取る
if isempty(ymax) || isnan(ymax) || ymax <= 0
    warning('VarRecent{%d} is empty or NaN. Skipping ylim setting.', waveidx);
else
    ylim([0 ymax*1.1]);
end
%ylim([0 max(VarRecent{waveidx})*1.1]);

%<<<書きかえend>>>

xlim([0 1500]);
set(gca,'FontSize',16);
ax = gca;
ax.LineWidth = 2;
ax.TickDir = 'out';
ax.FontName = 'arial';
xlabel('RT [ms]');
ylabel('Density');

yyaxis right
dkt = 7;

%<<<書きかえ>>>
% area(VarNonrecent{waveidx},'FaceColor',darktones{dkt},'FaceAlpha',0.5,'LineWidth',2,'EdgeColor',darktones{dkt});
% ylim([0 max(VarNonrecent{waveidx})*1.1]);
% Non-recent（diff条件）
if isempty(rtdiff_cor)
    warning('rtdiff_cor is empty. Skipping RT_TFM_v2 for Non-recent.');
    VarNonrecent = cell(1,19);
else
    [zTFM,wtnow,iter_mean,iter_std,f,relThetaalpha,iter_relThetaalpha,...
     relThetaalpha_peak,iter_relThetaalpha_peak,psdnow,iter_meanpsd,...
     iter_stdpsd,psdz,wavenow,Fitresults,z_thetaalpha,peak_z,peakf_z,coi] ...
     = RT_TFM_v2(rtdiff_cor, niteration, lwin, timewidth, plotyn);
    VarNonrecent = {zTFM,wtnow,iter_mean,iter_std,f,relThetaalpha,...
        iter_relThetaalpha,relThetaalpha_peak,iter_relThetaalpha_peak,...
        psdnow,iter_meanpsd,iter_stdpsd,psdz,wavenow,Fitresults,...
        z_thetaalpha,peak_z,peakf_z,coi};
end
%<<<書きかえend>>>

ax = gca;
ax.YAxis(1).Color = darktones{dkt1};
ax.YAxis(2).Color = darktones{dkt};


%% Z-TFM

zTFMidx = find(strcmp(VarNames, 'zTFM'));
coiidx = find(strcmp(VarNames, 'coi'));
coi = VarRecent{coiidx};

fsize = 14;

% figure;
% set(gcf,'Position',[100,100,280,370]);
% subplot(2,1,1);
subplot(2,6,2);
imagesc(VarRecent{zTFMidx});
    hold on;
    area(coi,'FaceColor','w','FaceAlpha',0.5,'LineWidth',2,'EdgeColor','none');
    axis xy
    % xticks([0 500 1000 1500]);
    yticks([pos4,pos8,pos16,pos32]);
    yticklabels([4,8,16,32]);
    % ylim([pos4 40]);
    % ylim([pos4 35]);
    ylim([pos3 35]);
    set(gca,'FontSize',fsize);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    % ytickformat('%.1f');
    set(ax,'box','off');
    xlabel('Time [ms]');
    ylabel('Frequency [Hz]');
    set(gca,'FontSize',fsize);
    % caxis([0 2.7]);
    % caxis([0 3.3]);
    cb = colorbar;
    cb.Label.String = 'Z value';
    % cb.Label.Color = 'white';
    cb.Color = 'white';
    cb.Location = 'east';
    set(gca,'FontSize',fsize);
    caxis([0 3]);
    
% subplot(2,1,2);
subplot(2,6,8);
imagesc(VarNonrecent{zTFMidx});
    hold on;
    area(coi,'FaceColor','w','FaceAlpha',0.5,'LineWidth',2,'EdgeColor','none');
    axis xy
    % xticks([0 500 1000 1500]);
    yticks([pos4,pos8,pos16,pos32]);
    yticklabels([4,8,16,32]);
    % ylim([pos4 40]);
    % ylim([pos4 35]);
    ylim([pos3 35]);
    set(gca,'FontSize',fsize);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    % ytickformat('%.1f');
    set(ax,'box','off');
    xlabel('Time [ms]');
    ylabel('Frequency [Hz]');
    set(gca,'FontSize',fsize);
    % caxis([0 2.7]);
    % caxis([0 3.3]);
    cb = colorbar;
    cb.Label.String = 'Z value';
    cb.Color = 'white';
    cb.Location = 'east';
    set(gca,'FontSize',fsize);
    caxis([0 3]);
    
    
%% PSD図
% figure;
% set(gcf,'Position',[100,100,420,390]);

% 上段にRecent、下段にNon-recent
% 左に普通のやつで、右側にZ-PSDを出す？

% subplot(2,2,1); % 左上, Recent, 普通のやつ
subplot(2,6,3);
psdnow = VarRecent{find(strcmp(VarNames,'psdnow'))};
iter_meanpsd = VarRecent{find(strcmp(VarNames,'iter_meanpsd'))};
iter_stdpsd = VarRecent{find(strcmp(VarNames,'iter_stdpsd'))};
dkt = 1;
hold on;
    plot(iter_meanpsd,':','LineWidth',5,'Color',darktones{dkt});
    ar = area([iter_meanpsd - iter_stdpsd, 2.*iter_stdpsd], 'LineWidth',1,'LineStyle',':','FaceColor','k','FaceAlpha',0.1,'EdgeColor','k');
    set(ar(1),'FaceColor','none');
    plot(psdnow,'LineWidth',5,'Color',darktones{dkt});
    xticks([pos4,pos8,pos16,pos32]);
    xticklabels([4,8,16,32]);
    % ylim([pos4 40]);
    % ylim([pos4 35]);
    xlim([pos3 35]);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    % ytickformat('%.1f');
    set(ax,'box','off');
    xlabel('Frequency [Hz]');
    ylabel('Amp. [a.u.]');
    set(gca,'FontSize',16);
ylim padded;


% subplot(2,2,3); % 左下, Non-Recent, 普通のやつ
subplot(2,6,9);
psdnow = VarNonrecent{find(strcmp(VarNames,'psdnow'))};
iter_meanpsd = VarNonrecent{find(strcmp(VarNames,'iter_meanpsd'))};
iter_stdpsd = VarNonrecent{find(strcmp(VarNames,'iter_stdpsd'))};
dkt = 7;
hold on;
    plot(iter_meanpsd,':','LineWidth',5,'Color',darktones{dkt});
    ar = area([iter_meanpsd - iter_stdpsd, 2.*iter_stdpsd], 'LineWidth',1,'LineStyle',':','FaceColor','k','FaceAlpha',0.1,'EdgeColor','k');
    set(ar(1),'FaceColor','none');
    plot(psdnow,'LineWidth',5,'Color',darktones{dkt});
    xticks([pos4,pos8,pos16,pos32]);
    xticklabels([4,8,16,32]);
    % ylim([pos4 40]);
    % ylim([pos4 35]);
    xlim([pos3 35]);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    % ytickformat('%.1f');
    set(ax,'box','off');
    xlabel('Frequency [Hz]');
    ylabel('Amp. [a.u.]');
    set(gca,'FontSize',16);
ylim padded;



% subplot(2,2,2); % 右上, Recent, Z-PSD
subplot(2,6,4);
psdz = VarRecent{find(strcmp(VarNames,'psdz'))};
dkt = 1;
hold on;
    % plot(iter_meanpsd,':','LineWidth',5,'Color',darktones{dkt});
    % ar = area([iter_meanpsd - iter_stdpsd, 2.*iter_stdpsd], 'LineWidth',1,'LineStyle',':','FaceColor','k','FaceAlpha',0.1,'EdgeColor','k');
    % set(ar(1),'FaceColor','none');
    plot(psdz,'LineWidth',5,'Color',darktones{dkt});
    yline(0);
    xticks([pos4,pos8,pos16,pos32]);
    xticklabels([4,8,16,32]);
    % ylim([pos4 40]);
    % ylim([pos4 35]);
    ylim([-2.5 2.5]);
    xlim([pos3 35]);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    % ytickformat('%.1f');
    set(ax,'box','off');
    xlabel('Frequency [Hz]');
    ylabel('Z-Amp. [a.u.]');
    set(gca,'FontSize',16);
% ylim padded;

%<<<書きかえ>>>
% subplot(2,2,4); % 右下, Non-Recent, Z-PSD
subplot(2,6,10);
psdz = VarNonrecent{find(strcmp(VarNames,'psdz'))};
dkt = 7;
hold on;
    % plot(iter_meanpsd,':','LineWidth',5,'Color',darktones{dkt});
    % ar = area([iter_meanpsd - iter_stdpsd, 2.*iter_stdpsd], 'LineWidth',1,'LineStyle',':','FaceColor','k','FaceAlpha',0.1,'EdgeColor','k');
    % set(ar(1),'FaceColor','none');
    plot(psdz,'LineWidth',5,'Color',darktones{dkt});
    yline(0);
    xticks([pos4,pos8,pos16,pos32]);
    xticklabels([4,8,16,32]);
    % ylim([pos4 40]);
    % ylim([pos4 35]);
    xlim([pos3 35]);
    ylim([-2.5 2.5]);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    % ytickformat('%.1f');
    set(ax,'box','off');
    xlabel('Frequency [Hz]');
    ylabel('Z-Amp. [a.u.]');
    set(gca,'FontSize',16);
% ylim padded;
%<<<書きかえend>>>

% subplot(2,2,4); % 右下, Non-Recent, Z-PSD
subplot(2,6,10);
psdz = VarNonrecent{find(strcmp(VarNames,'psdz'))};
dkt = 7;
hold on;
    % Non-recent条件のZ-PSDをプロット
    plot(psdz,'LineWidth',5,'Color',darktones{dkt});
    yline(0);
    xticks([pos4,pos8,pos16,pos32]);
    xticklabels([4,8,16,32]);
    ylim([-2.5 2.5]);
    xlim([pos3 35]);
    ax = gca;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontName = 'arial';
    set(ax,'box','off');
    xlabel('Frequency [Hz]');
    ylabel('Z-Amp. [a.u.]');
    set(gca,'FontSize',16);
% ylim padded;


