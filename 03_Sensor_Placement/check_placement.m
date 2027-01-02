%% check_placement.m
% ================================================================
% GA で探索したセンサ配置を確認する（このファイル 1 つで完結．実行 1 回ですべて作る）
%   置き場所：03_Sensor_Placement（GA_placement.m・make_proposed.m と同じ所）
%
% 対象：Results/GA の中の次の結果すべて（jobs で選ぶ）
%   従来手法  A_<方向>_N<N>.csv                 方向 = x, y, z, xyz
%   提案手法  P<k>_R<ρ>_<方向>_N<N>.csv         ヒータ 4 枚（H1, H6, H9, H10）
%             M<k>_R<ρ>_xyz_N<N>.csv           モータ 4 個（Zfeed, Spindle, Xfeed, Yfeed）
%   各行：λ, C, 1−λ, R, J, センサ番号（N 個）．提案手法は後ろの k 個が追加した点
%
% 1 つの結果ファイルごとに，λ の 21 通りすべてについて
%   1. センサ配置の 3D 図（温度影響度 Sd の分布の上に，選んだセンサを表示）
%        xyz のときは Sd_x・Sd_y・Sd_z の 3 枚を横に並べる
%        黄：GA で選んだ点，赤：追加した点（提案手法のみ），紫の星：熱源の代表点，灰：候補点
%   2. 推定の時系列（選んだセンサ・398 点すべて・実測の 3 本）
%        xyz のときは x・y・z の 3 列
% を保存し，全 λ のまとめ図と summary.csv を保存する．
% 最後に，全部の結果を 1 つにまとめた Results/check/all_summary.csv を保存する．
%
% 推定の方法：
%   各 FEM 節点を，選んだセンサのうち一番近いもの（distance_rank の順）に割り当て，
%   センサごとに Sd を合計した重み w_k を作る．
%   D(t) = Σ_k w_k ΔT_k(t)   （ΔT は 1 行目を基準にした温度変化）
%   「398 点すべて」は 398 個のセンサ全部を選んだときの推定．
%
% RMSE：
%   RMSE_vsAll398 … 選んだセンサの推定と，398 点すべての推定との差（主）
%   RMSE_vsMeas   … 選んだセンサの推定と，実測との差（参考）
%
% C・R・J は GA の結果 CSV に書かれている値をそのまま使う（計算し直さない）．
%
% ひざの λ：
%   C・R をそれぞれ 0〜1 に正規化し，パレート曲線に乗る点（C と R の両方で
%   他の点に負けていない点）のうち，両端（R が最大の点と C が最大の点）を
%   結ぶ直線から一番遠い点．
%
% 熱源の指標（提案手法のみ．比べる相手は同じ方向・同じ N の従来手法）：
%   nWithinRho … 熱源の代表点ごとの，ρ 以内にある選んだセンサの数
%   MaxShare   … 熱源領域（どれかの代表点から ρ 以内の節点）の Σ_a w_a |Sd_a| を
%                センサごとに合計した負担 B_i について，最大の B_i ÷ B_i の合計
%                （heater_split.m の負担と同じ定義．単軸は w = 1，xyz は w = 1/3 ずつ）
%
% 入力：
%   ../00_Core_Data/ModelInfo.mat
%   ../00_Core_Data/distance_rank_3d_from_ModelInfo.csv
%   ../00_FEM_Export/ttt_mm.csv（SensorID, X, Y, Z [mm]）
%   ../00_Core_Data/Experimental_Data/<実測データ>.csv
%       必要な列：time [s]，x_lower・y_lower・z（大文字小文字は区別しない），T1〜T398
%   Results/GA/*.csv
%
% 出力：
%   Results/check/<結果ファイル名（.csv なし）>/
%       summary.csv
%       summary.png
%       placement3d/placement3d_lambda0.00.png 〜 lambda1.00.png（21 枚）
%       timeseries/timeseries_lambda0.00.png 〜 lambda1.00.png（21 枚）
%   Results/check/all_summary.csv
%
% 途中で止まったとき：
%   もう一度そのまま実行すればよい．summary.csv と図がそろっていて，
%   どれも GA の結果ファイルより新しいフォルダは飛ばす（古い結果から作った図は作り直す）．
% ================================================================

clear; clc; close all;

scriptDir   = fileparts(mfilename('fullpath'));
projectRoot = fileparts(scriptDir);

%% ================================================================
% 設定（変えるのはここだけ）
% ================================================================

% 確認する結果の頭と方向（'A' = 従来手法，'P' = ヒータ，'M' = モータ）
jobs = {'A', 'z'; 'A', 'x'; 'A', 'y'; 'A', 'xyz'; ...
        'P', 'z'; 'P', 'x'; 'P', 'y'; 'P', 'xyz'; ...
        'M', 'xyz'};

% 確認するセンサ数（[] ならあるものすべて）
sensorCounts = [20 40 80 120 160 200];

% 作るもの
makePlacement  = true;     % 配置の 3D 図
makeTimeseries = true;     % 推定の時系列の図

% そろっているフォルダを飛ばすか（途中で止まったときの再開用）
skipExisting = true;

% 実測データ（00_Core_Data/Experimental_Data/ の中）と，図・CSV での呼び名
datasets   = {'01_heating_merged_data.csv', ...
              '04_heating_merged_data.csv', ...
              'merged_displacement_temperature.csv'};
dataLabels = {'01', '04', 'merged'};

% 実測の変位の列（ModelInfo.mat は lower の Sd なので lower と比べる）
measCol.x = 'x_lower';
measCol.y = 'y_lower';
measCol.z = 'z';

% 熱源の代表点 [mm]（make_proposed.m と同じ値）
src.P.names = {'H1', 'H6', 'H9', 'H10'};
src.P.xyz   = [384   1050  850;
               635   1295  1085;
               118.8 1170  325;
               671.2 1170  325];
src.M.names = {'Zfeed', 'Spindle', 'Xfeed', 'Yfeed'};
src.M.xyz   = [395   1090    1955;
               395    400.03 1900;
               858    285.03  700;
               395    120.03  510];

% 従来手法の配置図に目安として描く熱源（単軸はヒータ，xyz はヒータ）
srcForA.single = 'P';
srcForA.xyz    = 'P';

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
% 入力ファイルがそろっているか，先に確認する
% ================================================================

need = {modelFile, rankFile, tttFile};
for d = 1:numel(datasets)
    need{end+1} = fullfile(expDir, datasets{d}); %#ok<SAGROW>
end
for i = 1:numel(need)
    assert(isfile(need{i}), '入力ファイルが見つかりません：\n%s', need{i});
end
assert(isfolder(gaDir), 'Results/GA がありません：\n%s', gaDir);
ensureDir(outRoot);

%% ================================================================
% 対象の結果ファイルを集める
% ================================================================

list = collectJobs(gaDir, jobs, sensorCounts);
assert(~isempty(list), 'Results/GA に対象の結果がありません');
% 提案手法で使う従来手法の結果があるか
for L = 1:numel(list)
    if ~strcmp(list(L).pre, 'A')
        fA = fullfile(gaDir, sprintf('A_%s_N%d.csv', list(L).ax, list(L).N));
        assert(isfile(fA), '比べる従来手法の結果がありません：\n%s', fA);
    end
end
fprintf('対象：%d 個の結果ファイル（従来手法 %d，提案手法 %d）\n', numel(list), ...
    sum(strcmp({list.pre}, 'A')), sum(~strcmp({list.pre}, 'A')));

%% ================================================================
% 共通の入力を読み込む
% ================================================================

fprintf('入力を読み込み中...\n');

% --- ModelInfo（節点座標と Sd）
S  = load(modelFile, 'ModelInfo');
MI = S.ModelInfo;
xyz = double(MI.XYZ_TE);
if size(xyz, 2) ~= 3 && size(xyz, 1) == 3, xyz = xyz.'; end
Nnode = size(xyz, 1);
SdAll = struct();
for a = 'xyz'
    SdAll.(a) = double(MI.Sd_rel_row.(a)(:));
    assert(numel(SdAll.(a)) == Nnode, 'Sd_rel_row.%s の数が節点数と違います', a);
end
fprintf('  ModelInfo：節点 %d 個\n', Nnode);

% --- distance_rank（各節点から近い順のセンサ番号）
drank = readmatrix(rankFile);
drank = drank(:, 1:Ns);
assert(size(drank, 1) == Nnode, 'distance_rank の行数 (%d) が節点数 (%d) と違います', size(drank, 1), Nnode);
assert(all(isfinite(drank(:))) && all(drank(:) >= 1 & drank(:) <= Ns), 'distance_rank に 1〜398 以外の値があります');

% --- センサ座標
[tttNames, tttData] = readCsvWithHeader(tttFile);
sensorXYZ = NaN(Ns, 3);
sensorXYZ(tttData(:, findCol(tttNames, 'SensorID')), :) = ...
    tttData(:, [findCol(tttNames, 'X') findCol(tttNames, 'Y') findCol(tttNames, 'Z')]);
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
        for a = 'xyz'
            v = M(:, findCol(names, measCol.(a)));
            ex(d).meas.(a) = v - v(1);
        end
        fprintf('  実測 %s：%d 行\n', dataLabels{d}, size(T, 1));
end

% --- 398 点すべての推定（方向ごと）
wAll = struct(); Dall = struct();
for a = 'xyz'
    wAll.(a) = accumarray(drank(:, 1), SdAll.(a), [Ns 1]);
    for d = 1:nD
        Dall.(a){d} = ex(d).dT * wAll.(a);
    end
end

%% ================================================================
% 結果ファイルごとに確認する
% ================================================================

allRows = {};
allHdr  = {};
tStart = tic;
nDone = 0;

for L = 1:numel(list)
    it  = list(L);
    tag = it.file(1:end-4);
    gaFile = fullfile(gaDir, it.file);
    outDir = fullfile(outRoot, tag);
    dir3d  = fullfile(outDir, 'placement3d');
    dirTs  = fullfile(outDir, 'timeseries');
    isA = strcmp(it.pre, 'A');

    % 方向と重み
    if strcmp(it.ax, 'xyz')
        axList = {'x', 'y', 'z'};
    else
        axList = {it.ax};
    end
    nA = numel(axList);
    wAx = ones(1, nA) / nA;
    Sd = zeros(Nnode, nA);
    for a = 1:nA
        Sd(:, a) = SdAll.(axList{a});
    end
    absSd = abs(Sd) * wAx';

    % 熱源
    if isA
        if nA == 3, H = src.(srcForA.xyz); else, H = src.(srcForA.single); end
    else
        H = src.(it.pre);
    end
    nH = size(H.xyz, 1);

    % 結果
    GA = readmatrix(gaFile);
    GA = GA(all(isfinite(GA(:, 1:5)), 2), :);
    assert(size(GA, 2) >= 5 + it.N, '%s の列数が足りません', it.file);
    nCase  = size(GA, 1);
    lambda = GA(:, 1);
    C      = GA(:, 2);
    R      = GA(:, 4);
    J      = GA(:, 5);
    ids    = GA(:, 6:5 + it.N);
    nGA    = it.N - it.k;      % GA で選んだ点の数（従来手法は N）

    % 飛ばすか
    if skipExisting && isUpToDate(outDir, dir3d, dirTs, gaFile, nCase, makePlacement, makeTimeseries)
        [row, hdr] = readBackRows(fullfile(outDir, 'summary.csv'), it, nH);
        allRows = [allRows; row]; %#ok<AGROW>
        if isempty(allHdr), allHdr = hdr; end
        nDone = nDone + 1;
        fprintf('%d/%d  %s：そろっているので飛ばしました\n', L, numel(list), tag);
        continue;
    end

    ensureDir(outDir);
    if makePlacement,  ensureDir(dir3d); end
    if makeTimeseries, ensureDir(dirTs); end

    % 熱源の指標（提案手法のみ）
    if ~isA
        GAA = readmatrix(fullfile(gaDir, sprintf('A_%s_N%d.csv', it.ax, it.N)));
        GAA = GAA(all(isfinite(GAA(:, 1:5)), 2), :);
        dNode = zeros(Nnode, nH); dSens = zeros(Ns, nH);
        for h = 1:nH
            dNode(:, h) = sqrt(sum((xyz - H.xyz(h, :)).^2, 2));
            dSens(:, h) = sqrt(sum((sensorXYZ - H.xyz(h, :)).^2, 2));
        end
        inH = any(dNode < it.rho, 2);
        nCand = sum(dSens < it.rho, 1);
        nConv = NaN(nCase, nH); nProp = NaN(nCase, nH);
        shConv = NaN(nCase, 1); shProp = NaN(nCase, 1);
        for c = 1:nCase
            ia = find(abs(GAA(:, 1) - lambda(c)) < 1e-9, 1);
            idA = GAA(ia, 6:5 + it.N);
            nConv(c, :) = sum(dSens(idA, :) < it.rho, 1);
            nProp(c, :) = sum(dSens(ids(c, :), :) < it.rho, 1);
            shConv(c) = maxShare(idA, drank, absSd, inH, Ns);
            shProp(c) = maxShare(ids(c, :), drank, absSd, inH, Ns);
        end
        CA = GAA(:, 2); RA = GAA(:, 4);
    end

    % λ ごと
    rmseAll  = NaN(nCase, nD, nA);
    rmseMeas = NaN(nCase, nD, nA);
    fprintf('\n=== %d/%d  %s ===\n', L, numel(list), tag);
    for c = 1:nCase
        idk = ids(c, :);
        assert(numel(unique(idk)) == it.N && all(idk >= 1 & idk <= Ns), ...
            '%s：λ = %.2f のセンサ番号に重複か範囲外があります', tag, lambda(c));

        % 割り当て（各節点で，選んだセンサのうち一番近いもの）
        sel = false(Ns, 1);
        sel(idk) = true;
        hit = sel(drank);
        [~, pos] = max(hit, [], 2);
        assigned = drank(sub2ind(size(drank), (1:Nnode)', pos));

        % 推定と RMSE
        Dsel = cell(nD, nA);
        for a = 1:nA
            ax = axList{a};
            w = accumarray(assigned, SdAll.(ax), [Ns 1]);
            for d = 1:nD
                Dsel{d, a} = ex(d).dT * w;
                rmseAll(c, d, a)  = sqrt(mean((Dsel{d, a} - Dall.(ax){d}).^2));
                rmseMeas(c, d, a) = sqrt(mean((Dsel{d, a} - ex(d).meas.(ax)).^2));
            end
        end

        % 図 1：センサ配置の 3D 図
        if makePlacement
            f = figure('Visible', figVisible, 'Position', [100 100 700 * nA + 100 700]);
            for a = 1:nA
                subplot(1, nA, a);
                plotPlacement3d(xyz, Sd(:, a), sensorXYZ, idk(1:nGA), idk(nGA+1:end), H);
                title(sprintf('Sd_%s', axList{a}));
            end
            if isA
                ttl = sprintf('%s,  \\lambda = %.2f   (C = %.3f, R = %.3f)   黄：GA %d 点', ...
                    strrep(tag, '_', '\_'), lambda(c), C(c), R(c), nGA);
            else
                ttl = sprintf('%s,  \\lambda = %.2f   (C = %.3f, R = %.3f)   黄：GA %d 点，赤：追加 %d 点', ...
                    strrep(tag, '_', '\_'), lambda(c), C(c), R(c), nGA, it.k);
            end
            sgtitle(ttl);
            savePng(f, fullfile(dir3d, sprintf('placement3d_lambda%.2f.png', lambda(c))));
        end

        % 図 2：推定の時系列
        if makeTimeseries
            f = figure('Visible', figVisible, 'Position', [100 100 800 * nA + 100 250 * nD]);
            for d = 1:nD
                for a = 1:nA
                    ax = axList{a};
                    subplot(nD, nA, (d - 1) * nA + a);
                    plot(ex(d).tHour, ex(d).meas.(ax), 'k-', 'LineWidth', 1.5); hold on;
                    plot(ex(d).tHour, Dall.(ax){d}, 'b-', 'LineWidth', 1.2);
                    plot(ex(d).tHour, Dsel{d, a}, 'r-', 'LineWidth', 1.2);
                    plot(ex(d).tHour([1 end]), [0 0], '-', 'Color', [0.6 0.6 0.6]);
                    hold off; grid on;
                    ylabel(sprintf('%s [\\mum]', upper(ax)));
                    title(sprintf('%s %s   RMSE：398 点との差 %.2f \\mum ／ 実測との差 %.2f \\mum', ...
                        ex(d).label, upper(ax), rmseAll(c, d, a), rmseMeas(c, d, a)));
                    if d == 1 && a == 1
                        legend({'実測', '398 点すべて', sprintf('選んだ %d 点', it.N)}, 'Location', 'best');
                    end
                    if d == nD
                        xlabel('時間 [h]');
                    end
                end
            end
            sgtitle(sprintf('%s,  \\lambda = %.2f', strrep(tag, '_', '\_'), lambda(c)));
            savePng(f, fullfile(dirTs, sprintf('timeseries_lambda%.2f.png', lambda(c))));
        end
    end

    % ひざの λ
    [isPareto, iKnee] = findKnee(C, R);
    fprintf('  ひざ：λ = %.2f（C = %.3f, R = %.3f）\n', lambda(iKnee), C(iKnee), R(iKnee));

    % まとめの図
    if isA
        f = figure('Visible', figVisible, 'Position', [100 100 1500 450]);
        plotSummaryA(lambda, C, R, rmseAll, dataLabels, axList, isPareto, iKnee);
    else
        f = figure('Visible', figVisible, 'Position', [100 100 2000 450]);
        plotSummaryP(lambda, C, R, rmseAll, dataLabels, axList, isPareto, iKnee, CA, RA, shConv, shProp);
    end
    savePng(f, fullfile(outDir, 'summary.png'));

    % summary.csv
    hdr = {'Lambda', 'C', 'R', 'J'};
    M = [lambda C R J];
    for a = 1:nA
        for d = 1:nD
            hdr{end+1} = sprintf('RMSE_vsAll398_%s_%s', dataLabels{d}, axList{a}); %#ok<SAGROW>
            M(:, end+1) = rmseAll(:, d, a); %#ok<SAGROW>
        end
    end
    for a = 1:nA
        for d = 1:nD
            hdr{end+1} = sprintf('RMSE_vsMeas_%s_%s', dataLabels{d}, axList{a}); %#ok<SAGROW>
            M(:, end+1) = rmseMeas(:, d, a); %#ok<SAGROW>
        end
    end
    hdr = [hdr, {'IsPareto', 'IsKnee'}];
    M = [M double(isPareto) double((1:nCase)' == iKnee)];
    if ~isA
        hdr = [hdr, strcat('nWithinRho_conv_', H.names), strcat('nWithinRho_prop_', H.names), ...
               strcat('nCandWithinRho_', H.names), {'MaxShare_conv', 'MaxShare_prop'}];
        M = [M nConv nProp repmat(nCand, nCase, 1) shConv shProp];
    end
    addedTxt = cell(nCase, 1); idsTxt = cell(nCase, 1);
    for c = 1:nCase
        addedTxt{c} = strjoin(arrayfun(@num2str, ids(c, nGA+1:end), 'UniformOutput', false), ' ');
        idsTxt{c}   = strjoin(arrayfun(@num2str, ids(c, :), 'UniformOutput', false), ' ');
    end
    writeSummary(fullfile(outDir, 'summary.csv'), hdr, M, addedTxt, idsTxt);

    % 全体のまとめに足す
    [row, hdr2] = readBackRows(fullfile(outDir, 'summary.csv'), it, nH);
    allRows = [allRows; row]; %#ok<AGROW>
    if isempty(allHdr), allHdr = hdr2; end

    nDone = nDone + 1;
    el = toc(tStart);
    fprintf('  保存先：%s\n', outDir);
    fprintf('  %d/%d 個  経過 %.1f 分，残り約 %.1f 分\n', L, numel(list), el / 60, el / L * (numel(list) - L) / 60);
end

%% ================================================================
% 全体のまとめ（all_summary.csv）
% ================================================================

writeAll(fullfile(outRoot, 'all_summary.csv'), allHdr, allRows);
fprintf('\n完了：%s\n', outRoot);
fprintf('all_summary.csv の熱源の列 src1〜src4：P は H1, H6, H9, H10，M は Zfeed, Spindle, Xfeed, Yfeed\n');

%% ================================================================
% ローカル関数
% ================================================================

function list = collectJobs(gaDir, jobs, sensorCounts)
% Results/GA から対象の結果ファイルを集めて，頭 → 方向 → N → k → ρ の順に並べる
list = struct('file', {}, 'pre', {}, 'k', {}, 'rho', {}, 'ax', {}, 'N', {});
d = dir(fullfile(gaDir, '*.csv'));
for i = 1:numel(d)
    nm = d(i).name;
    tok = regexp(nm, '^([PM])(\d+)_R(\d+)_(xyz|x|y|z)_N(\d+)\.csv$', 'tokens', 'once');
    if isempty(tok)
        t2 = regexp(nm, '^(A)_(xyz|x|y|z)_N(\d+)\.csv$', 'tokens', 'once');
        if isempty(t2), continue; end
        tok = {t2{1}, '0', '0', t2{2}, t2{3}};
    end
    N = str2double(tok{5});
    if ~any(strcmp(jobs(:, 1), tok{1}) & strcmp(jobs(:, 2), tok{4})), continue; end
    if ~isempty(sensorCounts) && ~any(sensorCounts == N), continue; end
    list(end+1) = struct('file', nm, 'pre', tok{1}, 'k', str2double(tok{2}), ...
        'rho', str2double(tok{3}), 'ax', tok{4}, 'N', N); %#ok<AGROW>
end
if isempty(list), return; end
preOrd = cellfun(@(p) find(strcmp({'A', 'P', 'M'}, p)), {list.pre});
axOrd  = cellfun(@(a) find(strcmp({'z', 'x', 'y', 'xyz'}, a)), {list.ax});
[~, o] = sortrows([preOrd' axOrd' [list.N]' [list.k]' [list.rho]']);
list = list(o);
end

function ok = isUpToDate(outDir, dir3d, dirTs, gaFile, nCase, makePlacement, makeTimeseries)
% summary.csv と図がそろっていて，どれも GA の結果ファイルより新しいか
g = dir(gaFile);
s = dir(fullfile(outDir, 'summary.csv'));
ok = ~isempty(s) && s.datenum >= g.datenum;
% 古い check_placement.m の summary.csv（列名が違う）は作り直す
if ok
    fid = fopen(fullfile(outDir, 'summary.csv'), 'r', 'n', 'UTF-8');
    h = fgetl(fid); fclose(fid);
    ok = ischar(h) && ~isempty(strfind(h, 'RMSE_vsAll398_')) && ~isempty(strfind(h, 'AddedIDs'));
end
if ok && makePlacement
    p = dir(fullfile(dir3d, 'placement3d_lambda*.png'));
    ok = numel(p) >= nCase && all([p.datenum] >= g.datenum);
end
if ok && makeTimeseries
    p = dir(fullfile(dirTs, 'timeseries_lambda*.png'));
    ok = numel(p) >= nCase && all([p.datenum] >= g.datenum);
end
end

function [rows, hdr] = readBackRows(file, it, nH)
% summary.csv を読み戻して，all_summary.csv の行にする
% 列：Prefix, Axis, N, k, m, rho, Lambda, C, R, J, IsKnee, KneeLambda,
%     RMSE_vsAll398 の平均（全データ・全方向）, MaxShare_conv, MaxShare_prop,
%     nWithinRho_conv_src1〜4, nWithinRho_prop_src1〜4, AddedIDs
fid = fopen(file, 'r', 'n', 'UTF-8');
h = fgetl(fid);
names = strsplit(h, ',');
nNum = numel(names) - 2;                 % 後ろ 2 列（AddedIDs, SensorIDs）は文字
V = zeros(0, nNum); added = {};
while true
    ln = fgetl(fid);
    if ~ischar(ln), break; end
    q = strfind(ln, '"');
    V(end+1, :) = str2double(strsplit(ln(1:q(1) - 2), ',')); %#ok<AGROW>
    added{end+1, 1} = ln(q(1) + 1:q(2) - 1); %#ok<AGROW>
end
fclose(fid);
col = @(nm) V(:, strcmp(names(1:nNum), nm));
pick = @(pre) V(:, strncmp(names(1:nNum), pre, numel(pre)));
n = size(V, 1);
rm = mean(pick('RMSE_vsAll398_'), 2);
lam = col('Lambda'); isK = col('IsKnee');
kneeLam = lam(find(isK == 1, 1));
if it.k > 0
    m = it.k / nH;
    shc = col('MaxShare_conv'); shp = col('MaxShare_prop');
    cc = pick('nWithinRho_conv_'); pp = pick('nWithinRho_prop_');
else
    m = 0;
    shc = NaN(n, 1); shp = NaN(n, 1);
    cc = NaN(n, 4); pp = NaN(n, 4);
    added = repmat({''}, n, 1);
end
C = col('C'); R = col('R'); J = col('J');
rows = cell(n, 24);
for i = 1:n
    rows(i, :) = [{it.pre, it.ax, it.N, it.k, m, it.rho, lam(i), C(i), R(i), J(i), ...
        isK(i), kneeLam, rm(i), shc(i), shp(i)}, num2cell(cc(i, :)), num2cell(pp(i, :)), added(i)];
end
hdr = [{'Prefix', 'Axis', 'N', 'k', 'm', 'rho', 'Lambda', 'C', 'R', 'J', 'IsKnee', 'KneeLambda', ...
        'RMSE_vsAll398_mean', 'MaxShare_conv', 'MaxShare_prop'}, ...
        strcat('nWithinRho_conv_src', {'1', '2', '3', '4'}), ...
        strcat('nWithinRho_prop_src', {'1', '2', '3', '4'}), {'AddedIDs'}];
end

function writeAll(file, hdr, rows)
fid = fopen(file, 'w', 'n', 'UTF-8');
fprintf(fid, '%s\n', strjoin(hdr, ','));
for i = 1:size(rows, 1)
    parts = cell(1, size(rows, 2));
    for j = 1:size(rows, 2)
        x = rows{i, j};
        if ischar(x) || isstring(x)
            if any(char(x) == ' '), parts{j} = ['"' char(x) '"']; else, parts{j} = char(x); end
        elseif isnan(x)
            parts{j} = '';
        elseif x == round(x)
            parts{j} = sprintf('%d', x);
        else
            parts{j} = sprintf('%.6g', x);
        end
    end
    fprintf(fid, '%s\n', strjoin(parts, ','));
end
fclose(fid);
end

function sh = maxShare(ids, drank, absSd, inH, Ns)
sel = false(1, Ns); sel(ids) = true;
hit = sel(drank);
[~, pos] = max(hit, [], 2);
owner = drank(sub2ind(size(drank), (1:size(drank, 1))', pos));
B = accumarray(owner(inH), absSd(inH), [Ns 1]);
sh = max(B) / sum(B);
end

function ensureDir(d)
if ~isfolder(d)
    mkdir(d);
end
end

function [names, data] = readCsvWithHeader(file)
% 1 行目の列名と，2 行目以降の数値を読む（文字の列は NaN）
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

function plotPlacement3d(xyz, Sd, sensorXYZ, idsGA, idsAdd, H)
% Sd の分布（色）＋候補点（灰）＋GA で選んだ点（黄）＋追加した点（赤）＋熱源（紫の星）
s = sort(abs(Sd));
lim = s(ceil(0.99 * numel(s)));   % 絶対値の 99 パーセンタイル
scatter3(xyz(:, 1), xyz(:, 2), xyz(:, 3), 4, Sd, 'filled'); hold on;
plot3(sensorXYZ(:, 1), sensorXYZ(:, 2), sensorXYZ(:, 3), '.', 'Color', [0.55 0.55 0.55], 'MarkerSize', 6);
scatter3(sensorXYZ(idsGA, 1), sensorXYZ(idsGA, 2), sensorXYZ(idsGA, 3), 70, [1 0.85 0], 'filled', ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1);
if ~isempty(idsAdd)
    scatter3(sensorXYZ(idsAdd, 1), sensorXYZ(idsAdd, 2), sensorXYZ(idsAdd, 3), 90, [0.9 0 0], 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1);
end
plot3(H.xyz(:, 1), H.xyz(:, 2), H.xyz(:, 3), 'p', 'MarkerSize', 16, ...
    'MarkerFaceColor', [0.8 0 0.8], 'MarkerEdgeColor', 'k');
for h = 1:size(H.xyz, 1)
    text(H.xyz(h, 1), H.xyz(h, 2), H.xyz(h, 3) + 80, H.names{h}, 'Color', [0.6 0 0.6], ...
        'FontWeight', 'bold', 'FontSize', 10);
end
hold off;
colormap(gca, blueWhiteRed(256));
caxis([-lim lim]);
cb = colorbar;
ylabel(cb, 'Sd [\mum/K]');
axis equal; grid on;
xlabel('X [mm]'); ylabel('Y [mm]'); zlabel('Z [mm]');
view(-50, 20);
end

function cmap = blueWhiteRed(m)
% 負＝青，0＝白，正＝赤
h = floor(m / 2);
up = linspace(0, 1, h)';
cmap = [[up; ones(m - h, 1)], [up; flipud(linspace(0, 1, m - h)')], [ones(h, 1); flipud(linspace(0, 1, m - h)')]];
end

function [isPareto, iKnee] = findKnee(C, R)
% パレート曲線に乗る点と，ひざの点
n = numel(C);
isPareto = true(n, 1);
for i = 1:n
    beaten = (C >= C(i)) & (R >= R(i)) & ((C > C(i)) | (R > R(i)));
    isPareto(i) = ~any(beaten);
end
if max(C) == min(C) && max(R) == min(R)
    iKnee = 1;
    return;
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

function plotLambdaCR(lambda, C, R, iKnee)
plot(lambda, C, 'o-', 'LineWidth', 1.2); hold on;
plot(lambda, R, 's-', 'LineWidth', 1.2);
plot(lambda(iKnee) * [1 1], [min([C; R]) max([C; R])], 'k--');
hold off; grid on;
xlabel('\lambda'); ylabel('C, R');
legend({'C', 'R', sprintf('ひざ \\lambda = %.2f', lambda(iKnee))}, 'Location', 'best');
title('\lambda と C・R');
end

function plotLambdaRmse(lambda, rmseAll, dataLabels, axList, iKnee)
nD = numel(dataLabels); nA = numel(axList);
lg = {};
hold on;
for a = 1:nA
    for d = 1:nD
        plot(lambda, rmseAll(:, d, a), 'o-', 'LineWidth', 1.2);
        lg{end+1} = sprintf('%s %s', dataLabels{d}, upper(axList{a})); %#ok<AGROW>
    end
end
yl = ylim;
plot(lambda(iKnee) * [1 1], yl, 'k--');
hold off; grid on;
xlabel('\lambda'); ylabel('RMSE [\mum]');
legend([lg, {'ひざ'}], 'Location', 'best');
title('\lambda と RMSE（398 点すべての推定との差）');
end

function plotCR(lambda, C, R, isPareto, iKnee, CA, RA)
hold on;
lg = {};
if ~isempty(CA)
    plot(CA, RA, 's', 'Color', [0.6 0.6 0.6]);
    lg{end+1} = '従来手法';
end
plot(C(isPareto), R(isPareto), 'bo', 'MarkerFaceColor', 'b');
plot(C(~isPareto), R(~isPareto), 'bo');
[~, ord] = sort(C(isPareto));
cp = C(isPareto); rp = R(isPareto);
plot(cp(ord), rp(ord), 'b-');
plot(C(iKnee), R(iKnee), 'rp', 'MarkerSize', 16, 'MarkerFaceColor', 'r');
for i = 1:numel(lambda)
    text(C(i), R(i), sprintf('  %.2f', lambda(i)), 'FontSize', 8);
end
hold off; grid on;
xlabel('C'); ylabel('R');
legend([lg, {'パレート曲線に乗る点', '乗らない点', '', sprintf('ひざ（\\lambda = %.2f）', lambda(iKnee))}], 'Location', 'best');
title('C–R 図（数字は \lambda）');
end

function plotSummaryA(lambda, C, R, rmseAll, dataLabels, axList, isPareto, iKnee)
% 左：λ と C・R　中：λ と RMSE　右：C–R 図
subplot(1, 3, 1); plotLambdaCR(lambda, C, R, iKnee);
subplot(1, 3, 2); plotLambdaRmse(lambda, rmseAll, dataLabels, axList, iKnee);
subplot(1, 3, 3); plotCR(lambda, C, R, isPareto, iKnee, [], []);
end

function plotSummaryP(lambda, C, R, rmseAll, dataLabels, axList, isPareto, iKnee, CA, RA, shConv, shProp)
% 左から：λ と C・R，λ と RMSE，C–R 図（灰＝従来手法），λ と最大の負担の割合
subplot(1, 4, 1); plotLambdaCR(lambda, C, R, iKnee);
subplot(1, 4, 2); plotLambdaRmse(lambda, rmseAll, dataLabels, axList, iKnee);
subplot(1, 4, 3); plotCR(lambda, C, R, isPareto, iKnee, CA, RA);
subplot(1, 4, 4);
plot(lambda, shConv, 's-', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2); hold on;
plot(lambda, shProp, 'o-', 'Color', 'b', 'LineWidth', 1.2);
hold off; grid on; ylim([0 1]);
xlabel('\lambda'); ylabel('最大の負担 ÷ 負担の合計');
legend({'従来手法', '提案手法'}, 'Location', 'best');
title('最大の負担の割合');
end

function writeSummary(file, hdr, M, addedTxt, idsTxt)
fid = fopen(file, 'w', 'n', 'UTF-8');
fprintf(fid, '%s\n', strjoin([hdr, {'AddedIDs', 'SensorIDs'}], ','));
for i = 1:size(M, 1)
    fprintf(fid, '%.2f,%.6f,%.6f,%.6f', M(i, 1:4));
    fprintf(fid, ',%.6g', M(i, 5:end));
    fprintf(fid, ',"%s","%s"\n', addedTxt{i}, idsTxt{i});
end
fclose(fid);
end

function savePng(f, file)
print(f, file, '-dpng', '-r130');
close(f);
end