%% make_proposed.m
% ================================================================
% 提案手法：手法 A（GA）で N−k 点を選んだあと，熱源を含む領域を
% heater_split で分割して k 点を追加し，合計 N 点にする
%
%   k = m × 熱源の数（熱源 1 つにつき m 点を追加）
%
% 入力:
%   Results/GA/A_<方向>_N<N−k>.csv（GA_placement.m の手法 A の結果）
%   ../00_Core_Data/ModelInfo.mat
%   ../00_Core_Data/distance_rank_3d_from_ModelInfo.csv
%   ../00_FEM_Export/ttt_mm.csv
%
% 出力（GA_placement.m と同じ形式．check_placement.m でそのまま読める）:
%   Results/GA/P<k>_R<r>_<方向>_N<N>.csv   例：P4_R200_z_N40.csv
%       （placeRule = 'centroid' のときは P<k>_R<r>C_<方向>_N<N>.csv）
%       各行：λ, C, 1−λ, R, J, センサ番号（N 個．GA の N−k 個の後ろに追加の k 個）
%   Results/GA/P<k>_R<r>_<方向>_N<N>_added.txt（λ ごとに追加した k 個の番号）
%   check_placement.m では methodList = {'P4_R200'} のように指定する
% ================================================================

clear; clc;

%% ================================================================
% 設定（変えるのはここだけ）
% ================================================================
selected_axis = 'z';
sensorCounts  = [20 40 80 120 160 200];   % 最終的なセンサ数 N
mList         = [1 2];                    % 熱源 1 つにつき追加する点数 m

% 熱源（実験 04 で加熱するヒータ）の中心 [mm]（推定位置）
heaterNames = {'H1', 'H6', 'H9', 'H10'};
heaterXYZ   = [384   1050  850;
               635   1295  1085;
               118.8 1170  325;
               671.2 1170  325];

rList = [100 200 300];   % 熱源領域の半径 [mm]（複数可．結果が r に敏感でないかを確かめる）

% 追加する点の選び方：'J'（J が最大の候補点．提案手法）または 'centroid'（|Sd| 重心に一番近い候補点）
placeRule = 'J';

%% ================================================================
% 入出力
% ================================================================
scriptDir   = fileparts(mfilename('fullpath'));
projectDir  = fileparts(scriptDir);
coreDir     = fullfile(projectDir, '00_Core_Data');
modelFile   = fullfile(coreDir, 'ModelInfo.mat');
rankFile    = fullfile(coreDir, 'distance_rank_3d_from_ModelInfo.csv');
tttFile     = fullfile(projectDir, '00_FEM_Export', 'ttt_mm.csv');
gaDir       = fullfile(scriptDir, 'Results', 'GA');

Ns = 398;
nH = size(heaterXYZ, 1);

% 必要な A の結果がそろっているか，先に確認する
for m = mList
    for N = sensorCounts
        f = fullfile(gaDir, sprintf('A_%s_N%d.csv', selected_axis, N - m * nH));
        assert(isfile(f), '手法 A の結果がありません（先に GA_placement.m で N = %d を回してください）：\n%s', N - m * nH, f);
    end
end

S  = load(modelFile, 'ModelInfo');
MI = S.ModelInfo;
nodeXYZ = double(MI.XYZ_TE);
EX = double(MI.Sd_rel_row.(selected_axis));
EX = EX(:);
assert(size(nodeXYZ, 1) == numel(EX), '節点座標と Sd の数が違います');

drank = readmatrix(rankFile);
drank = drank(:, 1:Ns);
assert(size(drank, 1) == numel(EX), 'distance_rank の行数が節点数と違います');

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

fprintf('make_proposed：方向 %s，熱源 %d 個（%s），r = %s mm，placeRule = %s\n', ...
    upper(selected_axis), nH, strjoin(heaterNames, ', '), mat2str(rList), placeRule);

%% ================================================================
% 分割して保存
% ================================================================
for r = rList
for m = mList
    k = m * nH;
    for N = sensorCounts
        inFile = fullfile(gaDir, sprintf('A_%s_N%d.csv', selected_axis, N - k));
        A = readmatrix(inFile);
        assert(size(A, 2) == 5 + (N - k), '%s の列数が N−k = %d と合いません', inFile, N - k);

        out = zeros(size(A, 1), 5 + N);
        addLog = zeros(size(A, 1), k);
        fbLog  = zeros(size(A, 1), 1);
        for i = 1:size(A, 1)
            lambda = A(i, 1);
            ids0 = A(i, 6:end);
            [ids, added, nFb] = heater_split(ids0, k, lambda, heaterXYZ, r, nodeXYZ, EX, sensorXYZ, drank, placeRule, pos);
            assert(numel(unique(ids)) == N, '重複があります（N = %d，λ = %.2f）', N, lambda);
            [J, C, R] = calcCRJ(ids, lambda, EX, drank, Ns);
            out(i, :) = [lambda, C, 1 - lambda, R, J, ids];
            addLog(i, :) = added;
            fbLog(i) = nFb;
        end

        tag = '';
        if strcmpi(placeRule, 'centroid'), tag = 'C'; end
        base = sprintf('P%d_R%d%s_%s_N%d', k, round(r), tag, selected_axis, N);
        writematrix(out, fullfile(gaDir, [base '.csv']));
        fid = fopen(fullfile(gaDir, [base '_added.txt']), 'w', 'n', 'UTF-8');
        fprintf(fid, '元：%s（N−k = %d），k = %d（m = %d × 熱源 %s），r = %g mm，placeRule = %s\n', ...
            sprintf('A_%s_N%d.csv', selected_axis, N - k), N - k, k, m, strjoin(heaterNames, ','), r, placeRule);
        for i = 1:size(A, 1)
            fprintf(fid, 'λ = %.2f：追加 %s（うち総当たり %d 個）\n', A(i, 1), mat2str(addLog(i, :)), fbLog(i));
        end
        fclose(fid);
        fprintf('  保存：%s（k = %d，r = %g mm，総当たり %d 個 / 全 %d 個）\n', [base '.csv'], k, r, sum(fbLog), k * size(A, 1));
    end
end
end
fprintf('完了\n');

%% ================================================================
% ローカル関数
% ================================================================
function [J, C, R] = calcCRJ(ids, lambda, EX, drank, Ns)
% GA_placement.m の calcCRJ と同じ計算（センサ番号から直接）
flag = zeros(1, Ns);
flag(ids) = 1:numel(ids);
F = flag(drank);
[~, col] = max(F > 0, [], 2);
owner = F(sub2ind(size(F), (1:size(F, 1))', col));
sens = accumarray(owner(:), EX(:), [numel(ids) 1]);
gamma = sqrt(sum(sens.^2));
sigma = sum(abs(sens));
s_a = sum(EX);
s_a_abs = sum(abs(EX));
N_select = numel(ids);
C = (sigma - abs(s_a)) / ((s_a_abs - abs(s_a)) + eps);
R = (sqrt((s_a^2 + s_a_abs^2) / 2) - gamma) / ...
    ((sqrt((s_a^2 + s_a_abs^2) / 2) - abs(s_a) / sqrt(N_select)) + eps);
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
