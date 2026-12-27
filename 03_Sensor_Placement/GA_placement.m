%% GA_placement.m
% ================================================================
% GA による温度センサ配置の探索（手法 A・手法 B）
%
%   手法 A：398 個の候補点から N 個を自由に選ぶ
%   手法 B：熱源の近くの候補点（fixedIDs，k 個）を先に固定し，
%           残りの N−k 個を GA で選ぶ（N は固定点を含めた総数）
%
% 目的関数（選んだ N 個すべてで計算する）:
%   J = λ·C + (1−λ)·R      λ = 0, 0.05, …, 1（21 通り）
%   Γmin = |S_sum| / √N（N：選んだセンサの総数．安藤 式(2.22)）
%
% 入力:
%   ../00_Core_Data/ModelInfo.mat
%   ../00_Core_Data/distance_rank_3d_from_ModelInfo.csv
%
% 出力:
%   Results/GA/<runLabel>_<方向>_N<センサ数>.csv   例：A_z_N20.csv，B04_z_N40.csv
%       各行：λ, C, 1−λ, R, J, センサ番号（N 個．手法 B は固定点が先頭）
%   Results/GA/<runLabel>_<方向>_N<センサ数>_fixed.txt（手法 B のみ．固定点の番号）
%   runLabel が空 '' のときは <手法>（A または B）になる
%
% GA の設定（個体数 120，世代数 100，エリート 6，交叉率 0.7，乱数シード 42，
% 交叉・突然変異の方式）は GA_weighted_objective.m と同じ．
% 手法 A では，GA_weighted_objective.m と同じ計算になる．
% ================================================================

clear; clc;

%% ================================================================
% 設定（変えるのはここだけ）
% ================================================================

% method        = 'B';        % 'A'（固定なし） または 'B'（熱源の近くを固定）
% selected_axis = 'z';        % 'x', 'y', 'z'
% sensor_numbers = [20 40 80 120 160 200]; % センサの総数 N（手法 B では固定点を含む）
% sensor_numbers = [40 80 120];
% sensor_numbers = [20 160 200];

method         = 'A';
selected_axis  = 'z';
sensor_numbers = [12 32 72 112 152 192];
runLabel       = 'A';
fixedIDs       = [];

% 出力ファイル名の頭（空 '' なら method と同じ）。固定点を変えたときに上書きしないため
runLabel = 'B04';           % 例：'B04' → Results/GA/B04_z_N40.csv

% % 手法 B の固定点（センサ候補点の番号 1〜398）と，その根拠
% fixedIDs    = [253 341 108 107 43 42 124 125];
%               % 実験04で加熱するヒータのみ：H1:253,341 H6:108,107 H9:43,42 H10:124,125
% fixedSource = 'heat04_2pts: 実験04で加熱するヒータ H1,H6,H9,H10 の取付位置（推定）から近い順に 2 点';

lambda_patterns = linspace(0, 1, 21);
seed = 42;

%% ================================================================
% 設定の確認
% ================================================================

method = upper(char(method));
if isempty(runLabel), runLabel = method; end
runLabel = char(runLabel);
selected_axis = lower(char(selected_axis));
assert(ismember(method, {'A', 'B'}), 'method は ''A'' か ''B'' です');
assert(ismember(selected_axis, {'x', 'y', 'z'}), 'selected_axis は x, y, z のいずれかです');

N_sensor = 398;
fixedIDs = unique(round(fixedIDs(:)'), 'stable');

if strcmp(method, 'A')
    assert(isempty(fixedIDs), '手法 A では fixedIDs を空 [] にしてください');
else
    assert(~isempty(fixedIDs), '手法 B では fixedIDs を指定してください');
    assert(all(fixedIDs >= 1 & fixedIDs <= N_sensor), 'fixedIDs は 1〜398 の番号にしてください');
    assert(all(sensor_numbers > numel(fixedIDs)), ...
        'センサ数 N は固定点の数（%d）より大きくしてください', numel(fixedIDs));
end

% GA が選ぶ候補点（手法 A：398 個すべて，手法 B：固定点を除いた残り）
pool  = setdiff(1:N_sensor, fixedIDs);
nPool = numel(pool);
k     = numel(fixedIDs);

%% ================================================================
% 入出力
% ================================================================

scriptDir    = fileparts(mfilename('fullpath'));
projectDir   = fileparts(scriptDir);
coreDataDir  = fullfile(projectDir, '00_Core_Data');
modelFile    = fullfile(coreDataDir, 'ModelInfo.mat');
distanceFile = fullfile(coreDataDir, 'distance_rank_3d_from_ModelInfo.csv');
outputDir    = fullfile(scriptDir, 'Results', 'GA');

assert(isfile(modelFile), 'ModelInfo.mat が見つかりません: %s', modelFile);
assert(isfile(distanceFile), '距離順位 CSV が見つかりません: %s', distanceFile);
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

S = load(modelFile, 'ModelInfo');
ModelInfo = S.ModelInfo;
Sd_rel = pickSdRel(ModelInfo, selected_axis);
EX = double(Sd_rel(:));

distance_rank = readmatrix(distanceFile);
distance_rank = distance_rank(:, 1:N_sensor);

% 節点数は ModelInfo から取る（メッシュを変えても書き換え不要）
assert(size(distance_rank, 1) == numel(EX), ...
    '距離順位の行数 (%d) と Sd の節点数 (%d) が一致しません', size(distance_rank, 1), numel(EX));
assert(all(isfinite(distance_rank(:))) && all(distance_rank(:) == round(distance_rank(:))) && ...
    all(distance_rank(:) >= 1 & distance_rank(:) <= N_sensor), 'distance_rank に不正な番号があります');

fprintf('\n========================================\n');
fprintf('GA_placement：手法 %s，方向 %s，節点 %d\n', method, upper(selected_axis), numel(EX));
if strcmp(method, 'B')
    fprintf('固定点 %d 個：%s\n', k, mat2str(fixedIDs));
end
fprintf('========================================\n');

%% ================================================================
% GA
% ================================================================
% 個体の表し方：[λ, 1−λ, GA が選ぶ N−k 個]
%   GA が選ぶ部分は pool の中の「何番目か」（1〜nPool）で表し，
%   評価のときにセンサ番号 pool(…) に直して，固定点と合わせて N 個にする．
%   手法 A では pool = 1:398 なので，番号がそのままセンサ番号になる．

rng(seed, 'twister');

func = @(x) -calcCRJ(x, fixedIDs, pool, EX, distance_rank);
mutFcn = @(parents, options, nvars, fitnessFcn, state, thisScore, thisPopulation) ...
    customMutation(parents, options, nvars, fitnessFcn, state, thisScore, thisPopulation, nPool);
crossFcn = @(parents, options, nvars, problem, scores, population) ...
    customCrossover(parents, options, nvars, problem, scores, population, nPool);

for N = sensor_numbers

    nFree = N - k;                 % GA が選ぶ個数
    n = nFree + 2;

    nMin = [0 0, ones(1, nFree)];
    nMax = [1 1, nPool * ones(1, nFree)];
    intcon = 3:n;
    Aeq = [eye(2), zeros(2, nFree)];

    numIndividuals = 120;
    datas = [];

    fprintf('\n==== 手法 %s，%s，N = %d（固定 %d＋GA %d）：λ %d 通り ====\n', ...
        method, upper(selected_axis), N, k, nFree, numel(lambda_patterns));

    for iw = 1:numel(lambda_patterns)

        t_loop = tic;
        lambda = lambda_patterns(iw);
        beq = [lambda, 1 - lambda];

        % N = 固定点の数のときは GA が選ぶ点がないので，固定点だけで C・R・J を計算する
        if nFree == 0
            [J, C, R, ids] = calcCRJ(beq, fixedIDs, pool, EX, distance_rank);
            datas = [datas; lambda, C, 1 - lambda, R, J, ids]; %#ok<AGROW>
            fprintf('手法 %s | N = %d | λ = %.2f（%2d/%2d）：固定点のみ，C = %.4f，R = %.4f，J = %.4f\n', ...
                method, N, lambda, iw, numel(lambda_patterns), C, R, J);
            continue;
        end

        initialPopulation = zeros(numIndividuals, n);
        for m = 1:numIndividuals
            initialPopulation(m, 1:2) = beq;
            initialPopulation(m, 3:end) = randperm(nPool, nFree);
        end

        options = optimoptions('ga', ...
            'Display', 'iter', ...
            'MaxGenerations', 100, ...
            'PopulationSize', numIndividuals, ...
            'InitialPopulationMatrix', initialPopulation, ...
            'EliteCount', 6, ...
            'CrossoverFraction', 0.7, ...
            'CrossoverFcn', crossFcn, ...
            'MutationFcn', mutFcn, ...
            'StallGenLimit', 25, ...
            'FunctionTolerance', 1e-5);

        result = ga(func, n, [], [], Aeq, beq, nMin, nMax, [], intcon, options);

        [J, C, R, ids] = calcCRJ(result, fixedIDs, pool, EX, distance_rank);
        datas = [datas; lambda, C, 1 - lambda, R, J, ids]; %#ok<AGROW>

        fprintf('手法 %s | N = %d | λ = %.2f（%2d/%2d）：C = %.4f，R = %.4f，J = %.4f，%.1f 分\n', ...
            method, N, lambda, iw, numel(lambda_patterns), C, R, J, toc(t_loop) / 60);
    end

    outBase = sprintf('%s_%s_N%d', runLabel, selected_axis, N);
    writematrix(datas, fullfile(outputDir, [outBase '.csv']));
    if strcmp(method, 'B')
        fid = fopen(fullfile(outputDir, [outBase '_fixed.txt']), 'w', 'n', 'UTF-8');
        fprintf(fid, '固定点（%d 個）：%s\n根拠：%s\n', k, mat2str(fixedIDs), fixedSource);
        fclose(fid);
    end
    fprintf('\n==== 保存：%s ====\n', fullfile(outputDir, [outBase '.csv']));
end

%% ================================================================
% ローカル関数
% ================================================================

function [J, C, R, ids] = calcCRJ(x, fixedIDs, pool, EX, distance_rank)
% 個体 x から，固定点と合わせた N 個のセンサ番号 ids と，C・R・J を求める
lambda = x(1);
free = round(x(3:end));
if numel(unique(free)) < numel(free)
    J = -10000; C = NaN; R = NaN; ids = [fixedIDs, pool(max(free, 1))];
    return;
end
ids = [fixedIDs, pool(free)];

s_a = sum(EX);
s_a_abs = sum(abs(EX));
[gamma, sigma] = compute_gamma_sigma(ids, EX, distance_rank, size(distance_rank, 2));

N_select = numel(ids);
C = (sigma - abs(s_a)) / ((s_a_abs - abs(s_a)) + eps);
R = (sqrt((s_a^2 + s_a_abs^2) / 2) - gamma) / ...
    ((sqrt((s_a^2 + s_a_abs^2) / 2) - abs(s_a) / sqrt(N_select)) + eps);
J = lambda * C + (1 - lambda) * R;
end

function [gamma, sigma] = compute_gamma_sigma(sensor_num, EX, distance_rank, N_sensor)
% 各節点を，選んだセンサのうち一番近いものに割り当て，センサごとに Sd を合計する
sensitivity = zeros(1, numel(sensor_num));
sensor_flag = zeros(1, N_sensor);
for kk = 1:numel(sensor_num)
    sensor_flag(sensor_num(kk)) = kk;
end
for inode = 1:numel(EX)
    for j = 1:N_sensor
        a = sensor_flag(distance_rank(inode, j));
        if a ~= 0
            sensitivity(a) = sensitivity(a) + EX(inode);
            break;
        end
    end
end
gamma = sqrt(sum(sensitivity.^2));
sigma = sum(abs(sensitivity));
end

function mutant = customMutation(parents, options, nvars, fitnessFcn, state, thisScore, thisPopulation, nPool) %#ok<INUSL>
% GA が選ぶ部分のうち 1 個を，まだ選ばれていない候補に入れ替える
mutant = thisPopulation(parents, :);
for i = 1:size(mutant, 1)
    current = mutant(i, 3:end);
    available = setdiff(1:nPool, current);
    if ~isempty(available)
        randIdx = randi(length(current));
        mutant(i, randIdx + 2) = available(randi(length(available)));
    end
end
end

function children = customCrossover(parents, options, nvars, problem, scores, population, nPool) %#ok<INUSL>
% 順位に比例した確率で親を選び，一様交叉する（scores は −J なので小さいほど良い）
numParents = length(parents);
numChildren = floor(numParents / 2);
children = zeros(numChildren, nvars);

fitnessValues = scores(parents);
fitnessValues = fitnessValues(:).';
[~, order] = sort(fitnessValues, 'ascend');
rankWeight = zeros(1, numParents);
rankWeight(order) = numParents:-1:1;
cumulativeProb = cumsum(rankWeight / sum(rankWeight));

startPoint = rand(1) / numParents;
selectedParents = zeros(1, numParents);
for i = 1:numParents
    selectPoint = startPoint + (i - 1) / numParents;
    selectedParents(i) = find(cumulativeProb >= selectPoint, 1, 'first');
end

for i = 1:numChildren
    parent1 = population(parents(selectedParents(2 * i - 1)), :);
    parent2 = population(parents(selectedParents(2 * i)), :);
    child = parent1;
    crossoverMask = randi([0, 1], 1, nvars - 2);
    child(3:end) = parent1(3:end) .* crossoverMask + parent2(3:end) .* (1 - crossoverMask);
    child(3:end) = fixDuplicates(child(3:end), nPool);
    children(i, :) = child;
end
end

function fixedSensors = fixDuplicates(sensors, nPool)
% 重複した番号を，まだ選ばれていない候補に置き換える
uniqueSensors = unique(sensors, 'stable');
counts = histcounts(sensors, 0.5:1:(nPool + 0.5));
duplicateNumbers = find(counts > 1);
available = setdiff(1:nPool, uniqueSensors);
fixedSensors = sensors;
for i = 1:length(duplicateNumbers)
    dupIdx = find(fixedSensors == duplicateNumbers(i));
    for j = 2:length(dupIdx)
        if isempty(available)
            break;
        end
        randIdx = randi(length(available));
        fixedSensors(dupIdx(j)) = available(randIdx);
        available(randIdx) = [];
    end
end
end

function Sd_rel = pickSdRel(ModelInfo, axis_label)
if isfield(ModelInfo, 'Sd_rel_row') && isstruct(ModelInfo.Sd_rel_row) && isfield(ModelInfo.Sd_rel_row, axis_label)
    Sd_rel = ModelInfo.Sd_rel_row.(axis_label);
else
    error('ModelInfo に axis=%s の Sd_rel_row がありません', axis_label);
end
end