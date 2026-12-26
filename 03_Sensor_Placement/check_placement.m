%% check_placement.m
% ================================================================
% GA で探索したセンサ配置を確認する（このファイル 1 つで完結）
%
% 方向 × センサ数ごとに、GA の結果 CSV にある λ の 21 通りすべてについて
%   1. センサ配置の 3D 図（温度影響度 Sd の分布の上に、選んだセンサを表示）
%   2. 推定の時系列（選んだセンサ・398 点すべて・実測の 3 本）
% を保存し、全 λ のまとめ図（λ と C・R、λ と RMSE、C–R 図とひざ）と
% summary.csv を保存する。
%
% 推定の方法：
%   各 FEM 節点を、選んだセンサのうち一番近いもの（distance_rank の順）に割り当て、
%   センサごとに Sd を合計した重み w_k を作る。
%   D(t) = Σ_k w_k ΔT_k(t)   （ΔT は 1 行目を基準にした温度変化）
%   「398 点すべて」は 398 個のセンサ全部を選んだときの推定。
%   推定は、探索した方向（GA の結果 CSV の方向）だけ行う。
%
% RMSE：
%   RMSE_vsAll398 … 選んだセンサの推定と、398 点すべての推定との差（主）
%   RMSE_vsMeas   … 選んだセンサの推定と、実測との差（参考）
%
% C・R・J は GA の結果 CSV に書かれている値をそのまま使う（計算し直さない）。
%
% ひざの λ：
%   C・R をそれぞれ 0〜1 に正規化し、パレート曲線に乗る点（C と R の両方で
%   他の点に負けていない点）のうち、両端（R が最大の点と C が最大の点）を
%   結ぶ直線から一番遠い点。
%
% 入力：
%   ../00_Core_Data/ModelInfo.mat
%   ../00_Core_Data/distance_rank_3d_from_ModelInfo.csv
%   ../00_FEM_Export/ttt_mm.csv（SensorID, X, Y, Z [mm]）
%   ../00_Core_Data/Experimental_Data/<実測データ>.csv
%       必要な列：time [s]、x_lower・y_lower・z（大文字小文字は区別しない）、T1〜T398
%   Results/GA/<手法>_<方向>_N<N>.csv（同じフォルダの GA_placement.m の出力）
%       各行：λ, C, 1−λ, R, J, センサ番号（N 個）
%
% 出力：
%   Results/check/<手法>_<方向>_N<センサ数>/
%       summary.csv
%       summary.png
%       placement3d/placement3d_lambda0.00.png 〜 lambda1.00.png（21 枚）
%       timeseries/timeseries_lambda0.00.png 〜 lambda1.00.png（21 枚）
% ================================================================

clear; clc; close all;

scriptDir   = fileparts(mfilename('fullpath'));
projectRoot = fileparts(scriptDir);

%% ================================================================
% 設定（変えるのはここだけ）
% ================================================================

% 確認する手法（'A'，'B'）と方向
methodList = {'A'};
axesList = {'z'};

% 確認するセンサ数
sensorCounts = [80 120 160 200];

% 実測データ（00_Core_Data/Experimental_Data/ の中）と、図・CSV での呼び名
datasets   = {'01_heating_merged_data.csv', ...
              '04_heating_merged_data.csv', ...
              'merged_displacement_temperature.csv'};
dataLabels = {'01', '04', 'merged'};

% 実測の変位の列（ModelInfo.mat は lower の Sd なので lower と比べる）
measCol.x = 'x_lower';
measCol.y = 'y_lower';
measCol.z = 'z';

% 図を画面に出すか（'off' なら保存だけ）
figVisible = 'off';

%% ================================================================
% 入出力のパス
% ================================================================

coreDir   = fullfile(projectRoot, '00_Core_Data');
modelFile = fullfile(coreDir, 'ModelInfo.mat');
rankFile  = fullfile(coreDir, 'distance_rank_3d_from_ModelInfo.csv');
tttFile   = fullfile(projectRoot, '00_FEM_Export', 'ttt_mm.csv');
expDir    = fullfile(coreDir, 'Experimental_Data');
gaDir     = fullfile(scriptDir, 'Results', 'GA');
outRoot   = fullfile(scriptDir, 'Results', 'check');

Ns = 398;   % センサの候補点の数

%% ================================================================
% 入力ファイルがそろっているか、先に確認する
% ================================================================

need = {modelFile, rankFile, tttFile};
for d = 1:numel(datasets)
    need{end+1} = fullfile(expDir, datasets{d}); %#ok<SAGROW>
end
for mm = 1:numel(methodList)
    for a = 1:numel(axesList)
        for n = sensorCounts
            need{end+1} = gaFileName(gaDir, methodList{mm}, axesList{a}, n); %#ok<SAGROW>
        end
    end
end
for i = 1:numel(need)
    assert(isfile(need{i}), '入力ファイルが見つかりません：\n%s', need{i});
end

%% ================================================================
% 共通の入力を読み込む
% ================================================================

fprintf('入力を読み込み中...\n');

% --- ModelInfo（節点座標と Sd）
S  = load(modelFile, 'ModelInfo');
MI = S.ModelInfo;
xyz   = double(MI.XYZ_TE);
Nnode = size(xyz, 1);
fprintf('  ModelInfo：節点 %d 個\n', Nnode);

% --- distance_rank（各節点から近い順のセンサ番号）
drank = readmatrix(rankFile);
drank = drank(:, 1:Ns);
assert(size(drank, 1) == Nnode, 'distance_rank の行数 (%d) が節点数 (%d) と違います', size(drank, 1), Nnode);
assert(all(isfinite(drank(:))) && all(drank(:) >= 1 & drank(:) <= Ns), 'distance_rank に 1〜398 以外の値があります');

% --- センサ座標
[tttNames, tttData] = readCsvWithHeader(tttFile);
iID = findCol(tttNames, 'SensorID');
iX  = findCol(tttNames, 'X');
iY  = findCol(tttNames, 'Y');
iZ  = findCol(tttNames, 'Z');
sensorXYZ = NaN(Ns, 3);
sensorXYZ(tttData(:, iID), :) = tttData(:, [iX iY iZ]);
assert(all(isfinite(sensorXYZ(:))), 'ttt_mm.csv に座標のないセンサがあります');

% --- 実測データ
nD = numel(datasets);
ex = struct('label', {}, 'tHour', {}, 'dT', {}, 'meas', {});
for d = 1:nD
    [names, M] = readCsvWithHeader(fullfile(expDir, datasets{d}));
    t = M(:, findCol(names, 'time'));
    Tcols = zeros(1, Ns);
    for k = 1:Ns
        Tcols(k) = findCol(names, sprintf('T%d', k));
    end
    T = M(:, Tcols);
    assert(all(isfinite(T(:))), '%s の温度に NaN があります', datasets{d});
    ex(d).label = dataLabels{d};
    ex(d).tHour = (t - t(1)) / 3600;
    ex(d).dT    = T - T(1, :);
    for ax = 'xyz'
        v = M(:, findCol(names, measCol.(ax)));
        ex(d).meas.(ax) = v - v(1);
    end
    fprintf('  実測 %s：%d 行\n', dataLabels{d}, size(T, 1));
end

%% ================================================================
% 方向 × センサ数ごとに確認する
% ================================================================

for mm = 1:numel(methodList)
mth = upper(methodList{mm});
for a = 1:numel(axesList)

    ax = lower(axesList{a});
    Sd = double(MI.Sd_rel_row.(ax)(:));
    assert(numel(Sd) == Nnode, 'Sd_rel_row.%s の数が節点数と違います', ax);

    % 398 点すべての重みと推定
    wAll = accumarray(drank(:, 1), Sd, [Ns 1]);
    Dall = cell(1, nD);
    for d = 1:nD
        Dall{d} = ex(d).dT * wAll;
    end

    for n = sensorCounts

        gaFile = gaFileName(gaDir, mth, ax, n);
        GA = readmatrix(gaFile);
        GA = GA(all(isfinite(GA(:, 1:5)), 2), :);
        assert(size(GA, 2) >= 5 + n, '%s の列数が足りません', gaFile);

        outDir = fullfile(outRoot, sprintf('%s_%s_N%d', mth, ax, n));
        dir3d  = fullfile(outDir, 'placement3d');
        dirTs  = fullfile(outDir, 'timeseries');
        ensureDir(dir3d);
        ensureDir(dirTs);

        nCase  = size(GA, 1);
        lambda = GA(:, 1);
        C      = GA(:, 2);
        R      = GA(:, 4);
        J      = GA(:, 5);
        ids    = GA(:, 6:5 + n);

        rmseAll  = NaN(nCase, nD);
        rmseMeas = NaN(nCase, nD);

        fprintf('\n=== 手法 %s，%s，センサ %d 点：%s ===\n', mth, upper(ax), n, gaFile);

        for k = 1:nCase

            idk = ids(k, :);
            assert(numel(unique(idk)) == n && all(idk >= 1 & idk <= Ns), ...
                'λ = %.2f のセンサ番号に重複か範囲外があります', lambda(k));

            % 選んだセンサへの割り当て（各節点で、選んだセンサのうち一番近いもの）
            sel = false(Ns, 1);
            sel(idk) = true;
            hit = sel(drank);
            [~, pos] = max(hit, [], 2);
            assigned = drank(sub2ind(size(drank), (1:Nnode)', pos));
            w = accumarray(assigned, Sd, [Ns 1]);

            % 推定と RMSE
            Dsel = cell(1, nD);
            for d = 1:nD
                Dsel{d} = ex(d).dT * w;
                rmseAll(k, d)  = sqrt(mean((Dsel{d} - Dall{d}).^2));
                rmseMeas(k, d) = sqrt(mean((Dsel{d} - ex(d).meas.(ax)).^2));
            end

            % 図 1：センサ配置の 3D 図
            f = figure('Visible', figVisible, 'Position', [100 100 900 700]);
            plotPlacement3d(xyz, Sd, sensorXYZ, idk);
            title(sprintf('手法 %s, %s, N = %d, \\lambda = %.2f   (C = %.3f, R = %.3f)', ...
                mth, upper(ax), n, lambda(k), C(k), R(k)));
            savePng(f, fullfile(dir3d, sprintf('placement3d_lambda%.2f.png', lambda(k))));

            % 図 2：推定の時系列
            f = figure('Visible', figVisible, 'Position', [100 100 900 250 * nD]);
            for d = 1:nD
                subplot(nD, 1, d);
                plot(ex(d).tHour, ex(d).meas.(ax), 'k-', 'LineWidth', 1.5); hold on;
                plot(ex(d).tHour, Dall{d}, 'b-', 'LineWidth', 1.2);
                plot(ex(d).tHour, Dsel{d}, 'r-', 'LineWidth', 1.2);
                plot(ex(d).tHour([1 end]), [0 0], '-', 'Color', [0.6 0.6 0.6]);
                hold off; grid on;
                ylabel(sprintf('%s [\\mum]', upper(ax)));
                title(sprintf('%s   RMSE：398 点との差 %.2f \\mum ／ 実測との差 %.2f \\mum', ...
                    ex(d).label, rmseAll(k, d), rmseMeas(k, d)));
                if d == 1
                    legend({'実測', '398 点すべて', sprintf('選んだ %d 点', n)}, 'Location', 'best');
                end
                if d == nD
                    xlabel('時間 [h]');
                end
            end
            savePng(f, fullfile(dirTs, sprintf('timeseries_lambda%.2f.png', lambda(k))));

            tmp = [dataLabels; num2cell(rmseAll(k, :))];
            fprintf('  λ = %.2f  C = %.3f  R = %.3f  RMSE(398 点との差) %s\n', lambda(k), C(k), R(k), ...
                sprintf('%s %.2f  ', tmp{:}));
        end

        % ひざの λ
        [isPareto, iKnee] = findKnee(C, R);
        fprintf('  ひざ：λ = %.2f（C = %.3f, R = %.3f）\n', lambda(iKnee), C(iKnee), R(iKnee));

        % まとめの図
        f = figure('Visible', figVisible, 'Position', [100 100 1500 450]);
        plotSummary(lambda, C, R, rmseAll, dataLabels, isPareto, iKnee);
        savePng(f, fullfile(outDir, 'summary.png'));

        % summary.csv
        writeSummary(fullfile(outDir, 'summary.csv'), lambda, C, R, J, ...
            rmseAll, rmseMeas, dataLabels, isPareto, iKnee, ids);

        fprintf('  保存先：%s\n', outDir);
    end
end
end

fprintf('\n完了\n');

%% ================================================================
% ローカル関数
% ================================================================

function f = gaFileName(gaDir, method, ax, n)
f = fullfile(gaDir, sprintf('%s_%s_N%d.csv', upper(method), lower(ax), n));
end

function ensureDir(d)
if ~isfolder(d)
    mkdir(d);
end
end

function [names, data] = readCsvWithHeader(file)
% 1 行目の列名と、2 行目以降の数値を読む（文字の列は NaN）
fid = fopen(file, 'r', 'n', 'UTF-8');
hdr = fgetl(fid);
fclose(fid);
if ~isempty(hdr) && hdr(1) == char(65279)   % BOM を除く
    hdr = hdr(2:end);
end
names = strtrim(strsplit(hdr, ','));
data = readmatrix(file, 'NumHeaderLines', 1);
end

function i = findCol(names, name)
i = find(strcmpi(names, name), 1);
assert(~isempty(i), '列 %s が見つかりません', name);
end

function plotPlacement3d(xyz, Sd, sensorXYZ, ids)
% Sd の分布（色）＋候補点（灰）＋選んだセンサ（黒の縁の大きな点）
s = sort(abs(Sd));
lim = s(ceil(0.99 * numel(s)));   % 絶対値の 99 パーセンタイル
scatter3(xyz(:, 1), xyz(:, 2), xyz(:, 3), 4, Sd, 'filled'); hold on;
plot3(sensorXYZ(:, 1), sensorXYZ(:, 2), sensorXYZ(:, 3), '.', 'Color', [0.55 0.55 0.55], 'MarkerSize', 6);
scatter3(sensorXYZ(ids, 1), sensorXYZ(ids, 2), sensorXYZ(ids, 3), 70, [1 0.85 0], 'filled', ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1);
hold off;
colormap(blueWhiteRed(256));
caxis([-lim lim]);
cb = colorbar;
ylabel(cb, 'Sd [\mum/K]');
axis equal; grid on;
xlabel('X [mm]'); ylabel('Y [mm]'); zlabel('Z [mm]');
view(-50, 20);
end

function cmap = blueWhiteRed(m)
% 負＝青、0＝白、正＝赤
h = floor(m / 2);
up = linspace(0, 1, h)';
cmap = [[up; ones(m - h, 1)], [up; flipud(linspace(0, 1, m - h)')], [ones(h, 1); flipud(linspace(0, 1, m - h)')]];
end

function [isPareto, iKnee] = findKnee(C, R)
% パレート曲線に乗る点と、ひざの点
n = numel(C);
isPareto = true(n, 1);
for i = 1:n
    beaten = (C >= C(i)) & (R >= R(i)) & ((C > C(i)) | (R > R(i)));
    isPareto(i) = ~any(beaten);
end
c = (C - min(C)) / (max(C) - min(C));
r = (R - min(R)) / (max(R) - min(R));
[~, i0] = max(R);
[~, i1] = max(C);
p0 = [c(i0) r(i0)];
v  = [c(i1) r(i1)] - p0;
v  = v / norm(v);
dist = abs(v(1) * (r - p0(2)) - v(2) * (c - p0(1)));
dist(~isPareto) = -Inf;
[~, iKnee] = max(dist);
end

function plotSummary(lambda, C, R, rmseAll, dataLabels, isPareto, iKnee)
% 左：λ と C・R　中：λ と RMSE（398 点との差）　右：C–R 図
subplot(1, 3, 1);
plot(lambda, C, 'o-', 'LineWidth', 1.2); hold on;
plot(lambda, R, 's-', 'LineWidth', 1.2);
plot(lambda(iKnee) * [1 1], [min([C; R]) max([C; R])], 'k--');
hold off; grid on;
xlabel('\lambda'); ylabel('C, R');
legend({'C', 'R', sprintf('ひざ \\lambda = %.2f', lambda(iKnee))}, 'Location', 'best');
title('\lambda と C・R');

subplot(1, 3, 2);
plot(lambda, rmseAll, 'o-', 'LineWidth', 1.2); hold on;
yl = ylim;
plot(lambda(iKnee) * [1 1], yl, 'k--');
hold off; grid on;
xlabel('\lambda'); ylabel('RMSE [\mum]');
legend([dataLabels, {'ひざ'}], 'Location', 'best');
title('\lambda と RMSE（398 点すべての推定との差）');

subplot(1, 3, 3);
plot(C(isPareto), R(isPareto), 'bo', 'MarkerFaceColor', 'b'); hold on;
plot(C(~isPareto), R(~isPareto), 'o', 'Color', [0.6 0.6 0.6]);
[~, ord] = sort(C(isPareto));
cp = C(isPareto); rp = R(isPareto);
plot(cp(ord), rp(ord), 'b-');
plot(C(iKnee), R(iKnee), 'rp', 'MarkerSize', 16, 'MarkerFaceColor', 'r');
for i = 1:numel(lambda)
    text(C(i), R(i), sprintf('  %.2f', lambda(i)), 'FontSize', 8);
end
hold off; grid on;
xlabel('C'); ylabel('R');
legend({'パレート曲線に乗る点', '乗らない点', '', sprintf('ひざ（\\lambda = %.2f）', lambda(iKnee))}, 'Location', 'best');
title('C–R 図（数字は \lambda）');
end

function writeSummary(file, lambda, C, R, J, rmseAll, rmseMeas, dataLabels, isPareto, iKnee, ids)
fid = fopen(file, 'w', 'n', 'UTF-8');
hdr = {'Lambda', 'C', 'R', 'J'};
for d = 1:numel(dataLabels)
    hdr{end+1} = ['RMSE_vsAll398_' dataLabels{d}]; %#ok<AGROW>
end
for d = 1:numel(dataLabels)
    hdr{end+1} = ['RMSE_vsMeas_' dataLabels{d}]; %#ok<AGROW>
end
hdr = [hdr, {'IsPareto', 'IsKnee', 'SensorIDs'}];
fprintf(fid, '%s\n', strjoin(hdr, ','));
for k = 1:numel(lambda)
    fprintf(fid, '%.2f,%.6f,%.6f,%.6f', lambda(k), C(k), R(k), J(k));
    fprintf(fid, ',%.4f', rmseAll(k, :));
    fprintf(fid, ',%.4f', rmseMeas(k, :));
    fprintf(fid, ',%d,%d,"%s"\n', isPareto(k), k == iKnee, strjoin(arrayfun(@num2str, ids(k, :), 'UniformOutput', false), ' '));
end
fclose(fid);
end

function savePng(f, file)
print(f, file, '-dpng', '-r130');
close(f);
end