sa% E07
% 元の振動における0度位相に対して、それぞれの30トライアルがロックしているか（V-value）
% ->学習曲線を抽出していく

% A01_Whole...のフォルダから該当idをロード
% peak_zの値が1.96以上の人を抽出
% 有意だった人に対して以下を実施
% 基本となる周波数の波形を抽出
% それに対して最初30トライアルのV-value(とRT)を計算
% 1トライアルスライドしながら最後まで実施

wmload = 5;

significantline = 1.96;

addpath(genpath('/Users/ideriha_mbp/Documents/MATLAB/ideriha_toolbox'));
load('darktones.mat');
load('freqpositions.mat');
addpath(genpath('datafolder_Exp1'));
addpath(genpath('datafolder_Exp2'));
addpath(genpath('EEGfolder'));

v_array_complete  = [];
RT_array_complete = [];

for expidx = 1:2
    switch expidx
        case 1
            subjlist = 1:15;
        case 2
            subjlist = 1:25;
    end

    for subjid = subjlist

        load(['A01_WholeBehavioralAnalyses_240104/Expidx' num2str(expidx) '/id' num2str(subjid) '/wml5.mat']);

        sigyn = VarNonrecent{strcmp(VarNames,'peak_z')}>significantline;



        if sigyn
            % figure;
            v_array_sbj  = zeros(100,1);
            RT_array_sbj = zeros(100,1);

            % もしsigynが1なら
            peakf_z = VarNonrecent{strcmp(VarNames,'peakf_z')};
            wavenow = VarNonrecent{strcmp(VarNames,'wavenow')};
            wave2 = bp(wavenow,1000,2,peakf_z-0.5,peakf_z+0.5);
            hilb = hilbert(wave2);
            angl = angle(hilb);
            % これで基本振動を抽出できた

            % 以下while文とかでスライドしながらV-valueと平均RTを算出していく

            % まずid1のset1について実施
            % 次にid1のset2について実施
            % ...



            for setn = 1:3

                switch expidx
                    case 1
                        load(['datafolder_Exp1/id' num2str(subjid) '/wml' num2str(wmload) '/set' num2str(setn) '.mat']);
                    case 2
                        load(['datafolder_Exp2/id' num2str(subjid) '/wml' num2str(wmload) '/set' num2str(setn) '.mat']);
                end

                cues(:,2) = cues(:,2) .* 1000;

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

                % 出揃って以降のみを対象にする
                cues = cues(completeidx:end,:);

                same_inp = cues(logical([0;cues(2:end,3)==cues(1:end-1,3)]),:);
                diff_inp = cues(logical([1;cues(2:end,3)~=cues(1:end-1,3)]),:);
                cues_all(1+(setn-1)*length(cues(:,1)):length(cues(:,1))+(setn-1)*length(cues(:,1)),:) = cues;
                % cues_same(1+(setn-1)*trialseach(wmload):(setn-1)*trialseach(wmload)+length(same_inp),:) = same_inp;
                % cues_diff(1+(setn-1)*trialseach(wmload):(setn-1)*trialseach(wmload)+length(diff_inp),:) = diff_inp;

                rtnow = cues(cues(:,1)==1 & cues(:,2)<1500,2);

                rtdiffnow = diff_inp(diff_inp(:,1)==1 & diff_inp(:,2)<1500 ,2);
                % これに対してaveRTとV-testをしていく？

                loopn = 0;
                p_array = [];
                v_array = [];
                r_array = [];
                rt_array = [];
                while 1
                    loopn = loopn + 1;
                    try
                        rtsnow = rtdiffnow([0:9]+loopn);
                        phasenow = angl(floor(rtsnow));
                        [pnow,vnow] = circ_vtest(phasenow, 0);
                        

                        p_array = [p_array; pnow];
                        v_array = [v_array; vnow];
                        
                        rt_array = [rt_array; mean(rtsnow)];
                    catch
                        break;
                    end
                end


                % データパディング
                pad_size = 10;  % パディングサイズ
                padded_data_A  = [v_array(1)*ones(pad_size, 1); v_array; v_array(end)*ones(pad_size, 1)];
                padded_data_RT = [rt_array(1)*ones(pad_size, 1); rt_array; rt_array(end)*ones(pad_size, 1)];

                % リサンプリング
                resampled_A  = resample(padded_data_A, 100+2*pad_size, length(v_array)+2*pad_size);
                resampled_RT = resample(padded_data_RT, 100+2*pad_size, length(rt_array)+2*pad_size);

                % パディング部分の削除
                final_data_A  = resampled_A(pad_size+1:end-pad_size);
                final_data_RT = resampled_RT(pad_size+1:end-pad_size);

                v_array_sbj  = v_array_sbj + final_data_A./3;
                RT_array_sbj = RT_array_sbj + final_data_RT./3;

                % v_array_resampled = resample(v_array, 100, length(v_array));
                % v_array_sbj = v_array_sbj + v_array_resampled./3;

                % hold on;
                % plot(v_array_resampled);
                

                % phase1 = angl(floor(rt1diff));
                % phase2 = angl(floor(rt2diff));

            end
            v_array_complete  = [v_array_complete, v_array_sbj];
            RT_array_complete = [RT_array_complete, RT_array_sbj];
        else
            disp('The subj showed non-significant oscillation');
        end
        
        

    end
end

v_array_summed = mean(v_array_complete,2);
v_array_std = std(v_array_complete,[],2);

RT_array_summed = mean(RT_array_complete,2);
RT_array_std = std(RT_array_complete,[],2);

%%
figure;
subplot(1,2,1);
% plot(v_array_summed);
% プロット範囲を計算
x = 1:100;  % x軸データ
upper_bound = v_array_summed + v_array_std;
lower_bound = v_array_summed - v_array_std;

% エリアプロットで標準偏差を示す
fill([x fliplr(x)], [upper_bound' fliplr(lower_bound')], [0.9 0.9 0.9], 'LineStyle', 'none');
hold on;

% 平均値を実線でプロット
plot(x, v_array_summed, 'k', 'LineWidth', 2);  % 'k' は黒色
xlim([1 100]);

% 見た目を整える
xlabel('Trial Progress, %');
ylabel('V-value');
title('Mean and SD of V-value');
% legend('STD range', 'Mean value');
grid on;
hold off;


subplot(1,2,2);
% プロット範囲を計算
x = 1:100;  % x軸データ
upper_bound = RT_array_summed + RT_array_std;
lower_bound = RT_array_summed - RT_array_std;

% エリアプロットで標準偏差を示す
fill([x fliplr(x)], [upper_bound' fliplr(lower_bound')], [0.9 0.9 0.9], 'LineStyle', 'none');
hold on;

% 平均値を実線でプロット
plot(x, RT_array_summed, 'k', 'LineWidth', 2);  % 'k' は黒色
xlim([1 100]);

% 見た目を整える
xlabel('Trial Progress, %');
ylabel('RT [ms]');
title('Mean and SD of RT');
% legend('SD range', 'Mean RT');
grid on;
hold off;


%%
% 変数の初期化
% v_array_summed = rand(100, 1) * 10;
% v_array_std = rand(100, 1);

% カラーグラデーションの作成
%color_right = [0, 73/255, 134/255];   % #004986
%color_left = [0, 117/255, 169/255]; % #0075A9
color_right = [106/255, 0/255, 95/255];   % #004986
color_left = [16/255, 9/255, 100/255]; % #0075A9
n = 100;
colors = [linspace(color_left(1), color_right(1), n)', ...
          linspace(color_left(2), color_right(2), n)', ...
          linspace(color_left(3), color_right(3), n)'];

% プロット
figure;
set(gcf,'Position',[300,100,450,250]);
%set(0, 'DefaultFigureRenderer', 'painters');
%set(gcf, 'Renderer', 'zbuffer'); % Other options include 'opengl' and 'zbuffer'

subplot(1, 2, 1);
x = 1:100;  % x軸データ
upper_bound = RT_array_summed + RT_array_std;
lower_bound = RT_array_summed - RT_array_std;

% エリアプロットで標準偏差を示す
for i = 1:n-1
    fill([x(i) x(i+1) x(i+1) x(i)], [upper_bound(i) upper_bound(i+1) lower_bound(i+1) lower_bound(i)], ...
        colors(i, :), 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    hold on;
end

% 平均値を実線でプロット
for i = 1:n-1
    plot(x(i:i+1), RT_array_summed(i:i+1), 'Color', colors(i, :), 'LineWidth', 3);
end

% 見た目を整える
ylim padded;
xlim([1 100]);
yticks([600 700 800 900]);
xlabel('Trial Progress, %');
ylabel('RT [ms]');
%title('Mean and SD of RT');
grid on;
hold off;

set(gca,'FontSize',16);
ax = gca;
ax.LineWidth = 2;
ax.TickDir = 'out';
ax.FontName = 'arial';
ax.Box = 'off';






subplot(1, 2, 2);
x = 1:100;  % x軸データ
upper_bound = v_array_summed + v_array_std;
lower_bound = v_array_summed - v_array_std;

% エリアプロットで標準偏差を示す
for i = 1:n-1
    fill([x(i) x(i+1) x(i+1) x(i)], [upper_bound(i) upper_bound(i+1) lower_bound(i+1) lower_bound(i)], ...
        colors(i, :), 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    hold on;
end

% 平均値を実線でプロット
for i = 1:n-1
    plot(x(i:i+1), v_array_summed(i:i+1), 'Color', colors(i, :), 'LineWidth', 3);
end

% 見た目を整える
ylim padded;
xlim([1 100]);

yticks([0 1 2 3])
%yticks([0 0.5 1 1.5 2 2.5 3]);
%yticklabels({'0', '', '1', '', '2', '', '3'});

xlabel('Trial Progress, %');
ylabel('V-value');
%title('Mean and SD of V-value');
grid on;
hold off;

set(gca,'FontSize',16);
ax = gca;
ax.LineWidth = 2;
ax.TickDir = 'out';
ax.FontName = 'arial';
ax.Box = 'off';

%saveas(gcf,['fig_240404/LearningCurve.png']);
% saveas(gcf,['fig_240404/LearningCurve_v2.png']);
saveas(gcf,['fig_250503/LearningCurve_v2.png']);
