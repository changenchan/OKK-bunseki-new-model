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
%   3 軸同時（selected_axis = 'xyz'）のときは，方向ごとの C_a・R_a を
%   重み w_a で足し合わせる（第 2 章）：C = Σ w_a C_a，R = Σ w_a R_a
%   単軸（'x'，'y'，'z'）のときは，これまでと全く同じ計算になる．
%
% 入力:
%   ../00_Core_Data/ModelInfo.mat
%   ../00_Core_Data/distance_rank_3d_from_ModelInfo.csv
%
% 出力:
%   Results/GA/<runLabel>_<方向>_N<センサ数>.csv   例：A_z_N20.csv，A_xyz_N40.csv
%       各行：λ, C, 1−λ, R, J, センサ番号（N 個．手法 B は固定点が先頭）
%   Results/GA/<runLabel>_<方向>_N<センサ数>_fixed.txt（手法 B のみ．固定点の番号）
%   runLabel が空 '' のときは <手法>（A または B）になる
%
% 複数の PC で分担して回すときは，設定の machine を変えるだけでよい（jobs に割り当て済み）．
% 乱数は (方向, N) ごとにシード 42 で初期化するので，分け方や順番によらず結果は同じ．
%
% GA の設定（個体数 120，世代数 100，エリート 6，交叉率 0.7，乱数シード 42，
% 交叉・突然変異の方式）は GA_weighted_objective.m と同じ．
% 手法 A では，GA_weighted_objective.m と同じ計算になる．
% ================================================================

clear; clc;

%% ================================================================
% 設定（変えるのはここだけ）
% ================================================================

machine = 'windows';      % 'online'（MATLAB Online） / 'windows' / 'manual'

% 分担（1 行 = {方向, センサ数 N の並び}．上の行から順に回す）
%   'xyz' は 3 軸同時，'x'・'y'・'z' は単軸
%   N の並び：従来手法の 6 個 → m=2 → m=1 → m=3 → m=4 の N−k の順（途中で止めても大事な方が先に終わる）
N_all = [20 40 80 120 160 200, ...   % 従来手法
         12 32 72 112 152 192, ...   % N−k，k = 8（m = 2）
         16 36 76 116 156 196, ...   % N−k，k = 4（m = 1）
         28 68 108 148 188, ...      % N−k，k = 12（m = 3．N = 20 は除く）
         24 64 104 144 184];         % N−k，k = 16（m = 4．N = 20 は除く）
switch machine
    case 'online'     % 速い方：3 軸同時の全部と，x の約 2/3
        jobs = {'xyz', N_all;
                'x',   [20 200 12 32 112 192 28 36 76 80 104 116 144 148 156 160 188 64 68]};
    case 'windows'    % 遅い方（約 1.4 倍）：y の全部と，x の残り
        jobs = {'y',   N_all;
                'x',   [40 120 72 152 16 196 108 24 184]};
    case 'manual'     % 手で指定するとき
        jobs = {'z',   [20 40 80 120 160 200]};
    otherwise
        error('machine は online，windows，manual のどれかです');
end

method         = 'A';          % 'A'（固定なし） または 'B'（熱源の近くを固定）
weights        = struct('x', 1/3, 'y', 1/3, 'z', 1/3);   % 'xyz' のときの重み w_a
runLabel       = 'A';          % 出力ファイル名の頭（例：A → Results/GA/A_xyz_N40.csv）
fixedIDs       = [];           % 手法 A では空
fixedSource    = '';

% すでに同じ名前の結果があるときは飛ばす（途中で止まっても，もう一度回せば続きから）
skipExisting   = true;

lambda_patterns = linspace(0, 1, 21);
seed = 42;

%% ================================================================
% 設定の確認
% ================================================================

method = upper(char(method));
if isempty(runLabel), runLabel = method; end
runLabel = char(runLabel);
assert(ismember(method, {'A', 'B'}), 'method は ''A'' か ''B'' です');
for ij = 1:size(jobs, 1)
    assert(ismember(lower(char(jobs{ij, 1})), {'x', 'y', 'z', 'xyz'}), '方向は x, y, z, xyz のいずれかです');
end
w3 = [weights.x, weights.y, weights.z];
assert(abs(sum(w3) - 1) < 1e-12, '重み weights の和は 1 にしてください');

N_sensor = 398;
fixedIDs = unique(round(fixedIDs(:)'), 'stable');

if strcmp(method, 'A')
    assert(isempty(fixedIDs), '手法 A では fixedIDs を空 [] にしてください');
else
    assert(~isempty(fixedIDs), '手法 B では fixedIDs を指定してください');
    assert(all(fixedIDs >= 1 & fixedIDs <= N_sensor), 'fixedIDs は 1〜398 の番号にしてください');
    for ij = 1:size(jobs, 1)
        assert(all(jobs{ij, 2} > numel(fixedIDs)), ...
            'センサ数 N は固定点の数（%d）より大きくしてください', numel(fixedIDs));
    end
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

distance_rank = readmatrix(distanceFile);
distance_rank = distance_rank(:, 1:N_sensor);
assert(all(isfinite(distance_rank(:))) && all(distance_rank(:) == round(distance_rank(:))) && ...
    all(distance_rank(:) >= 1 & distance_rank(:) <= N_sensor), 'distance_rank に不正な番号があります');

mutFcn = @(parents, options, nvars, fitnessFcn, state, thisScore, thisPopulation) ...
    customMutation(parents, options, nvars, fitnessFcn, state, thisScore, thisPopulation, nPool);
crossFcn = @(parents, options, nvars, problem, scores, population) ...
    customCrossover(parents, options, nvars, problem, scores, population, nPool);

fprintf('\n########## machine = %s：%d 件のジョブ ##########\n', machine, size(jobs, 1));
for ij = 1:size(jobs, 1)
    fprintf('  %d）方向 %-3s：N = %s\n', ij, jobs{ij, 1}, mat2str(jobs{ij, 2}));
end

%% ================================================================
% ジョブごとに GA
% ================================================================
% 個体の表し方：[λ, 1−λ, GA が選ぶ N−k 個]
%   GA が選ぶ部分は pool の中の「何番目か」（1〜nPool）で表し，
%   評価のときにセンサ番号 pool(…) に直して，固定点と合わせて N 個にする．
%   手法 A では pool = 1:398 なので，番号がそのままセンサ番号になる．

for ij = 1:size(jobs, 1)

    selected_axis  = lower(char(jobs{ij, 1}));
    sensor_numbers = jobs{ij, 2};

    if strcmp(selected_axis, 'xyz')
        axisList = {'x', 'y', 'z'};
        w = w3;
    else
        axisList = {selected_axis};
        w = 1;
    end

    % EX：節点 × 方向（単軸なら 1 列，3 軸同時なら x・y・z の 3 列）
    EX = zeros(numel(pickSdRel(ModelInfo, axisList{1})), numel(axisList));
    for ia = 1:numel(axisList)
        Sd_rel = pickSdRel(ModelInfo, axisList{ia});
        EX(:, ia) = double(Sd_rel(:));
    end
    assert(size(distance_rank, 1) == size(EX, 1), ...
        '距離順位の行数 (%d) と Sd の節点数 (%d) が一致しません', size(distance_rank, 1), size(EX, 1));

    fprintf('\n========================================\n');
    fprintf('ジョブ %d/%d：手法 %s，方向 %s，節点 %d\n', ij, size(jobs, 1), method, upper(selected_axis), size(EX, 1));
    if strcmp(selected_axis, 'xyz')
        fprintf('重み w_x = %.4f，w_y = %.4f，w_z = %.4f\n', w(1), w(2), w(3));
    end
    if strcmp(method, 'B')
        fprintf('固定点 %d 個：%s\n', k, mat2str(fixedIDs));
    end
    fprintf('========================================\n');

    func = @(x) -calcCRJ(x, fixedIDs, pool, EX, w, distance_rank);

    for N = sensor_numbers

        outBase = sprintf('%s_%s_N%d', runLabel, selected_axis, N);
        if skipExisting && isfile(fullfile(outputDir, [outBase '.csv']))
            fprintf('\n==== 飛ばす（結果あり）：%s ====\n', [outBase '.csv']);
            continue;
        end

        rng(seed, 'twister');          % N ごとに乱数を初期化（分け方や順番によらず同じ結果）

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
                [J, C, R, ids] = calcCRJ(beq, fixedIDs, pool, EX, w, distance_rank);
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

            [J, C, R, ids] = calcCRJ(result, fixedIDs, pool, EX, w, distance_rank);
            datas = [datas; lambda, C, 1 - lambda, R, J, ids]; %#ok<AGROW>

            fprintf('手法 %s | N = %d | λ = %.2f（%2d/%2d）：C = %.4f，R = %.4f，J = %.4f，%.1f 分\n', ...
                method, N, lambda, iw, numel(lambda_patterns), C, R, J, toc(t_loop) / 60);
        end

        writematrix(datas, fullfile(outputDir, [outBase '.csv']));
        if strcmp(method, 'B')
            fid = fopen(fullfile(outputDir, [outBase '_fixed.txt']), 'w', 'n', 'UTF-8');
            fprintf(fid, '固定点（%d 個）：%s\n根拠：%s\n', k, mat2str(fixedIDs), fixedSource);
            fclose(fid);
        end
        fprintf('\n==== 保存：%s ====\n', fullfile(outputDir, [outBase '.csv']));
    end

end

fprintf('\n########## machine = %s：すべてのジョブが終わりました ##########\n', machine);

%% ================================================================
% ローカル関数
% ================================================================

function [J, C, R, ids] = calcCRJ(x, fixedIDs, pool, EX, w, distance_rank)
% 個体 x から，固定点と合わせた N 個のセンサ番号 ids と，C・R・J を求める
%   EX の列 = 方向（単軸なら 1 列）．C・R は方向ごとに求めて重み w で足す
lambda = x(1);
free = round(x(3:end));
if numel(unique(free)) < numel(free)
    J = -10000; C = NaN; R = NaN; ids = [fixedIDs, pool(max(free, 1))];
    return;
end
ids = [fixedIDs, pool(free)];

N_select = numel(ids);
[gamma, sigma] = compute_gamma_sigma(ids, EX, distance_rank, size(distance_rank, 2));

C = 0; R = 0;
for ia = 1:size(EX, 2)
    s_a = sum(EX(:, ia));
    s_a_abs = sum(abs(EX(:, ia)));
    C_a = (sigma(ia) - abs(s_a)) / ((s_a_abs - abs(s_a)) + eps);
    R_a = (sqrt((s_a^2 + s_a_abs^2) / 2) - gamma(ia)) / ...
        ((sqrt((s_a^2 + s_a_abs^2) / 2) - abs(s_a) / sqrt(N_select)) + eps);
    C = C + w(ia) * C_a;
    R = R + w(ia) * R_a;
end
J = lambda * C + (1 - lambda) * R;
end

function [gamma, sigma] = compute_gamma_sigma(sensor_num, EX, distance_rank, N_sensor)
% 各節点を，選んだセンサのうち一番近いものに割り当て，センサごと・方向ごとに Sd を合計する
%   gamma，sigma は方向ごとの値（1 × 方向の数）
sensitivity = zeros(numel(sensor_num), size(EX, 2));
sensor_flag = zeros(1, N_sensor);
for kk = 1:numel(sensor_num)
    sensor_flag(sensor_num(kk)) = kk;
end
for inode = 1:size(EX, 1)
    for j = 1:N_sensor
        a = sensor_flag(distance_rank(inode, j));
        if a ~= 0
            sensitivity(a, :) = sensitivity(a, :) + EX(inode, :);
            break;
        end
    end
end
gamma = sqrt(sum(sensitivity.^2, 1));
sigma = sum(abs(sensitivity), 1);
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