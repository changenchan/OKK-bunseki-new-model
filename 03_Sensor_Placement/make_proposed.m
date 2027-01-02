%% make_proposed.m
% ================================================================
% 提案手法：手法 A（GA）で N−k 点を選んだあと，熱源を含む領域を
% heater_split で分割して k 点を追加し，合計 N 点にする
%
%   k = m × 熱源の数（熱源 1 つにつき m 点を追加）
%
% jobs の 1 行 = {方向, 熱源の組}．上の行から順に回す
%   方向   ：'x'，'y'，'z'（単軸） または 'xyz'（3 軸同時．重み weights）
%   熱源の組：'heater'（実験 04 で加熱したヒータ 4 枚．出力の頭 P）
%            'motor' （OKK の 4 つのモータ．出力の頭 M）
%
% 入力:
%   Results/GA/A_<方向>_N<N−k>.csv（GA_placement.m の手法 A の結果）
%   ../00_Core_Data/ModelInfo.mat
%   ../00_Core_Data/distance_rank_3d_from_ModelInfo.csv
%   ../00_FEM_Export/ttt_mm.csv
%
% 出力（GA_placement.m と同じ形式．check_placement.m でそのまま読める）:
%   Results/GA/<頭><k>_R<r>_<方向>_N<N>.csv   例：P8_R200_xyz_N40.csv，M8_R200_xyz_N40.csv
%       （placeRule = 'centroid' のときは …_R<r>C_… ）
%       各行：λ, C, 1−λ, R, J, センサ番号（N 個．GA の N−k 個の後ろに追加の k 個）
%   Results/GA/<同じ名前>_added.txt（λ ごとに追加した k 個の番号）
%
% A の結果（N−k）がない組は飛ばす（例：N = 20 で m = 3・4）．
% 出力（CSV と _added.txt の両方）がすでにある組も飛ばす（skipExisting）．
%   → 途中で止まっても，もう一度実行すれば続きから始まる．
%   CSV だけあって _added.txt がない組（書き込みの途中で止まった組）は作り直す．
% 単軸・ヒータのときは，これまでの make_proposed.m と同じ計算になる（出力名も同じ）．
% ================================================================

clear; clc;

%% ================================================================
% 設定（変えるのはここだけ）
% ================================================================
jobs = {'x',   'heater';
        'y',   'heater';
        'xyz', 'heater';
        'xyz', 'motor'};

sensorCounts = [20 40 80 120 160 200];    % 最終的なセンサ数 N
mList        = [1 2 3 4];                 % 熱源 1 つにつき追加する点数 m
rList        = [100 200 300];             % 熱源領域の半径 ρ [mm]
weights      = struct('x', 1/3, 'y', 1/3, 'z', 1/3);   % 'xyz' のときの重み w_a

% 熱源の代表点 [mm]（FEM の全体座標）
src.heater.prefix = 'P';
src.heater.names  = {'H1', 'H6', 'H9', 'H10'};          % 実験 04 で加熱したヒータ（取付位置の推定）
src.heater.xyz    = [384   1050  850;
                     635   1295  1085;
                     118.8 1170  325;
                     671.2 1170  325];
src.motor.prefix  = 'M';
src.motor.names   = {'Zfeed', 'Spindle', 'Xfeed', 'Yfeed'};
src.motor.xyz     = [395   1090    1955;    % Z 送りモータ：Z ボールねじの上端（モータ側）
                     395    400.03 1900;    % 主軸の駆動系：主軸の軸と主軸頭の上面の交点
                     858    285.03  700;    % X 送りモータ：X ボールねじの右端（モータ側）
                     395    120.03  510];   % Y 送りモータ：Y ボールねじの前端（モータ側）

% 追加する点の選び方：'J'（J が最大の候補点．提案手法）または 'centroid'（|Sd| 重心に一番近い候補点）
placeRule = 'J';

skipExisting = true;

%% ================================================================
% 入出力（共通）
% ================================================================
scriptDir   = fileparts(mfilename('fullpath'));
projectDir  = fileparts(scriptDir);
coreDir     = fullfile(projectDir, '00_Core_Data');
modelFile   = fullfile(coreDir, 'ModelInfo.mat');
rankFile    = fullfile(coreDir, 'distance_rank_3d_from_ModelInfo.csv');
tttFile     = fullfile(projectDir, '00_FEM_Export', 'ttt_mm.csv');
gaDir       = fullfile(scriptDir, 'Results', 'GA');

Ns = 398;

S  = load(modelFile, 'ModelInfo');
MI = S.ModelInfo;
nodeXYZ = double(MI.XYZ_TE);

drank = readmatrix(rankFile);
drank = drank(:, 1:Ns);
assert(size(drank, 1) == size(nodeXYZ, 1), 'distance_rank の行数が節点数と違います');

% drank の逆引き pos(n, s)：節点 n から見て候補点 s が何番目に近いか（heater_split で使う）
pos = zeros(size(drank), 'uint16');
for j = 1:Ns
    pos(sub2ind(size(drank), (1:size(drank, 1))', drank(:, j))) = j;
end

[tttNames, tttData] = readCsvWithHeader(tttFile);
sensorXYZ = NaN(Ns, 3);
sensorXYZ(tttData(:, findCol(tttNames, 'SensorID')), :) = ...
    tttData(:, [findCol(tttNames, 'X') findCol(tttNames, 'Y') findCol(tttNames, 'Z')]);
assert(all(isfinite(sensorXYZ(:))), 'ttt_mm.csv に座標のないセンサがあります');

tag = '';
if strcmpi(placeRule, 'centroid'), tag = 'C'; end

% 進み具合の表示用：全体の組の数（元の A の結果がある組．予定どおりなら 264）
nTotal = 0;
for ij = 1:size(jobs, 1)
    nHj = size(src.(char(jobs{ij, 2})).xyz, 1);
    for m = mList
        for N = sensorCounts
            if N - m * nHj >= 1 && isfile(fullfile(gaDir, sprintf('A_%s_N%d.csv', lower(char(jobs{ij, 1})), N - m * nHj)))
                nTotal = nTotal + numel(rList);
            end
        end
    end
end
fprintf('作る組：全 %d 組（すでにある組は飛ばす）\n', nTotal);
nDone = 0;
tStart = tic;

%% ================================================================
% ジョブごとに分割して保存
% ================================================================
for ij = 1:size(jobs, 1)
    selected_axis = lower(char(jobs{ij, 1}));
    srcName       = char(jobs{ij, 2});
    assert(ismember(selected_axis, {'x', 'y', 'z', 'xyz'}), '方向は x, y, z, xyz のいずれかです');
    assert(isfield(src, srcName), '熱源の組は heater か motor です');
    heaterNames = src.(srcName).names;
    heaterXYZ   = src.(srcName).xyz;
    prefix      = src.(srcName).prefix;
    nH = size(heaterXYZ, 1);

    if strcmp(selected_axis, 'xyz')
        axisList = {'x', 'y', 'z'};
        w = [weights.x, weights.y, weights.z];
        assert(abs(sum(w) - 1) < 1e-12, '重み weights の和は 1 にしてください');
    else
        axisList = {selected_axis};
        w = 1;
    end
    EX = zeros(size(nodeXYZ, 1), numel(axisList));
    for ia = 1:numel(axisList)
        v = double(MI.Sd_rel_row.(axisList{ia}));
        EX(:, ia) = v(:);
    end

    fprintf('\n==== ジョブ %d/%d：方向 %s，熱源 %s（%s），ρ = %s mm，m = %s，placeRule = %s ====\n', ...
        ij, size(jobs, 1), upper(selected_axis), srcName, strjoin(heaterNames, ', '), ...
        mat2str(rList), mat2str(mList), placeRule);

    for r = rList
    for m = mList
        k = m * nH;
        for N = sensorCounts
            base   = sprintf('%s%d_R%d%s_%s_N%d', prefix, k, round(r), tag, selected_axis, N);
            inName = sprintf('A_%s_N%d.csv', selected_axis, N - k);
            inFile = fullfile(gaDir, inName);
            if N - k < 1
                continue;
            end
            if skipExisting && isfile(fullfile(gaDir, [base '.csv'])) && isfile(fullfile(gaDir, [base '_added.txt']))
                nDone = nDone + 1;
                fprintf('  飛ばす（結果あり）：%s\n', [base '.csv']);
                continue;
            end
            if ~isfile(inFile)
                fprintf('  飛ばす（%s がない）：%s\n', inName, [base '.csv']);
                continue;
            end
            tFile = tic;
            A = readmatrix(inFile);
            assert(size(A, 2) == 5 + (N - k), '%s の列数が N−k = %d と合いません', inFile, N - k);

            out = zeros(size(A, 1), 5 + N);
            addLog = zeros(size(A, 1), k);
            fbLog  = zeros(size(A, 1), 1);
            for i = 1:size(A, 1)
                lambda = A(i, 1);
                ids0 = A(i, 6:end);
                [ids, added, nFb] = heater_split(ids0, k, lambda, heaterXYZ, r, nodeXYZ, EX, ...
                                                 sensorXYZ, drank, placeRule, pos, w);
                assert(numel(unique(ids)) == N, '重複があります（N = %d，λ = %.2f）', N, lambda);
                [J, C, R] = calcCRJ(ids, lambda, EX, drank, Ns, w);
                out(i, :) = [lambda, C, 1 - lambda, R, J, ids];
                addLog(i, :) = added;
                fbLog(i) = nFb;
            end

            writematrix(out, fullfile(gaDir, [base '.csv']));
            fid = fopen(fullfile(gaDir, [base '_added.txt']), 'w', 'n', 'UTF-8');
            fprintf(fid, '元：%s（N−k = %d），k = %d（m = %d × 熱源 %s），r = %g mm，placeRule = %s\n', ...
                inName, N - k, k, m, strjoin(heaterNames, ','), r, placeRule);
            fprintf(fid, '熱源の代表点 [mm]：%s\n', mat2str(heaterXYZ));
            for i = 1:size(A, 1)
                fprintf(fid, 'λ = %.2f：追加 %s（うち総当たり %d 個）\n', A(i, 1), mat2str(addLog(i, :)), fbLog(i));
            end
            fclose(fid);
            nDone = nDone + 1;
            fprintf('  保存：%s（k = %d，ρ = %g mm，総当たり %d 個 / 全 %d 個）  %d/%d 組，%.1f 分（経過 %.0f 分）\n', ...
                [base '.csv'], k, r, sum(fbLog), k * size(A, 1), nDone, nTotal, toc(tFile) / 60, toc(tStart) / 60);
        end
    end
    end
end
fprintf('\n完了\n');

%% ================================================================
% ローカル関数
% ================================================================
function [J, C, R] = calcCRJ(ids, lambda, EX, drank, Ns, w)
% GA_placement.m の calcCRJ と同じ計算（センサ番号から直接）
%   EX：節点 × 方向．方向ごとの C_a・R_a を重み w で足す（単軸なら w = 1 で従来と同じ）
flag = zeros(1, Ns);
flag(ids) = 1:numel(ids);
F = flag(drank);
[~, col] = max(F > 0, [], 2);
owner = F(sub2ind(size(F), (1:size(F, 1))', col));
N_select = numel(ids);
C = 0; R = 0;
for a = 1:size(EX, 2)
    sens = accumarray(owner(:), EX(:, a), [numel(ids) 1]);
    gamma = sqrt(sum(sens.^2));
    sigma = sum(abs(sens));
    s_a = sum(EX(:, a));
    s_a_abs = sum(abs(EX(:, a)));
    C_a = (sigma - abs(s_a)) / ((s_a_abs - abs(s_a)) + eps);
    R_a = (sqrt((s_a^2 + s_a_abs^2) / 2) - gamma) / ...
        ((sqrt((s_a^2 + s_a_abs^2) / 2) - abs(s_a) / sqrt(N_select)) + eps);
    C = C + w(a) * C_a;
    R = R + w(a) * R_a;
end
J = lambda * C + (1 - lambda) * R;
end

function [names, data] = readCsvWithHeader(file)
fid = fopen(file, 'r', 'n', 'UTF-8');
hdr = fgetl(fid);
fclose(fid);
if ~isempty(hdr) && hdr(1) == char(65279)
    hdr = hdr(2:end);
end
names = strtrim(strsplit(hdr, ','));
data = readmatrix(file, 'NumHeaderLines', 1);
end

function i = findCol(names, name)
i = find(strcmpi(names, name), 1);
assert(~isempty(i), '列 %s が見つかりません', name);
end