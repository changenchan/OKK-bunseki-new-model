%% plot_CR_all.m
% GA の結果（全 λ・複数のセンサ数）を 1 枚の C–R 図にまとめる
%   横軸 C（0〜1），縦軸 R，色 = λ，記号 = センサ数
% 入力：Results/GA/<手法>_<方向>_N<N>.csv（GA_placement.m の出力）
% 出力：Results/check/CR_<手法>_<方向>.png

clear; clc; close all;

%% 設定（変えるのはここだけ）
method        = 'A';                 % 'A' または 'B'
selected_axis = 'z';                 % 'x', 'y', 'z'
sensorCounts  = [10 20 40 80 120 160 200 300];

%% 読み込みと描画
scriptDir = fileparts(mfilename('fullpath'));
gaDir  = fullfile(scriptDir, 'Results', 'GA');
outDir = fullfile(scriptDir, 'Results', 'check');
if ~exist(outDir, 'dir'), mkdir(outDir); end

markers = {'o', '^', 's', 'd', 'v', 'p', 'h', '>', '<', '*'};
f = figure('Position', [100 100 800 650]); hold on;
hLeg = []; legTxt = {};

for i = 1:numel(sensorCounts)
    N = sensorCounts(i);
    file = fullfile(gaDir, sprintf('%s_%s_N%d.csv', upper(method), lower(selected_axis), N));
    if ~isfile(file)
        warning('見つからないので飛ばします：%s', file);
        continue;
    end
    GA = readmatrix(file);
    lambda = GA(:, 1); C = GA(:, 2); R = GA(:, 4);
    mk = markers{mod(i - 1, numel(markers)) + 1};
    scatter(C, R, 60, lambda, mk, 'filled', 'MarkerEdgeColor', 'k');
    hLeg(end + 1) = plot(NaN, NaN, mk, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', [0.8 0.8 0.8]); %#ok<SAGROW>
    legTxt{end + 1} = sprintf('N = %d', N); %#ok<SAGROW>
end

hold off; grid on; box on;
xlim([0 1]);
xlabel('C'); ylabel('R');
colormap(parula); caxis([0 1]);
cb = colorbar; ylabel(cb, '\lambda');
legend(hLeg, legTxt, 'Location', 'southwest');
title(sprintf('手法 %s，%s：C–R（色 = \\lambda，記号 = センサ数）', upper(method), upper(selected_axis)));

outFile = fullfile(outDir, sprintf('CR_%s_%s.png', upper(method), lower(selected_axis)));
print(f, outFile, '-dpng', '-r150');
fprintf('保存：%s\n', outFile);