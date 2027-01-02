%% check_results.m
% ================================================================
% GA_placement.m と make_proposed.m の結果がそろっているか，
% 中身がおかしくないかを確かめる（結果は変えない．読むだけ）
%
%   part = 'GA'       ：A_xyz・A_x・A_y の 84 個
%   part = 'proposed' ：P（加熱 4 枚）・M（4 モータ）の 264 個
%
% 確かめること（1 ファイルずつ）
%   ・ファイルがあるか，作った日時
%   ・行数 21（λ = 0, 0.05, …, 1），列数 5 + N
%   ・各行のセンサ番号が 1〜398 の整数で，重複がないか
%   ・C・R が有限の値で，J = λC + (1−λ)R になっているか
%   ・proposed のみ：先頭の N−k 個が，元の A_…_N<N−k>.csv と同じか
% ================================================================

clear; clc;

part = 'proposed';     % 'GA' または 'proposed'

scriptDir = fileparts(mfilename('fullpath'));
gaDir     = fullfile(scriptDir, 'Results', 'GA');
lam       = linspace(0, 1, 21)';
Ns        = 398;

N_all = [20 40 80 120 160 200, 12 32 72 112 152 192, 16 36 76 116 156 196, ...
         28 68 108 148 188, 24 64 104 144 184];

% 確かめるファイルの一覧：{ファイル名, N, 元の A のファイル名（GA は ''）, N−k}
list = cell(0, 4);
switch part
    case 'GA'
        for ax = {'xyz', 'x', 'y'}
            for N = N_all
                list(end + 1, :) = {sprintf('A_%s_N%d.csv', ax{1}, N), N, '', N}; %#ok<AGROW>
            end
        end
    case 'proposed'
        jobs = {'x', 'P'; 'y', 'P'; 'xyz', 'P'; 'xyz', 'M'};
        for ij = 1:size(jobs, 1)
            for r = [100 200 300]
                for m = 1:4
                    k = 4 * m;
                    for N = [20 40 80 120 160 200]
                        if ~ismember(N - k, N_all), continue; end   % N = 20 の m = 3・4 は作らない
                        list(end + 1, :) = {sprintf('%s%d_R%d_%s_N%d.csv', jobs{ij, 2}, k, r, jobs{ij, 1}, N), ...
                                            N, sprintf('A_%s_N%d.csv', jobs{ij, 1}, N - k), N - k}; %#ok<AGROW>
                    end
                end
            end
        end
    otherwise
        error('part は ''GA'' か ''proposed'' です');
end

nFile = size(list, 1);
status = strings(nFile, 1);
dates  = NaT(nFile, 1);
for i = 1:nFile
    f = fullfile(gaDir, list{i, 1});
    N = list{i, 2};
    if ~isfile(f)
        status(i) = "ない";
        continue;
    end
    d = dir(f);
    dates(i) = datetime(d.datenum, 'ConvertFrom', 'datenum');
    M = readmatrix(f);
    msg = strings(0);
    if size(M, 1) ~= 21,                       msg(end + 1) = sprintf("行数 %d", size(M, 1)); end
    if size(M, 2) ~= 5 + N,                    msg(end + 1) = sprintf("列数 %d（5+N = %d）", size(M, 2), 5 + N); end
    if isempty(msg)
        if max(abs(M(:, 1) - lam)) > 1e-9,     msg(end + 1) = "λ の並びが違う"; end
        ids = M(:, 6:end);
        if any(ids(:) < 1 | ids(:) > Ns | ids(:) ~= round(ids(:)))
            msg(end + 1) = "センサ番号が 1〜398 の整数でない";
        end
        for row = 1:size(ids, 1)
            if numel(unique(ids(row, :))) < N
                msg(end + 1) = sprintf("λ = %.2f でセンサ番号が重複", M(row, 1)); %#ok<AGROW>
            end
        end
        if any(~isfinite(M(:, 2))) || any(~isfinite(M(:, 4)))
            msg(end + 1) = "C か R に NaN・Inf がある";
        end
        Jcalc = M(:, 1) .* M(:, 2) + M(:, 3) .* M(:, 4);
        if max(abs(Jcalc - M(:, 5))) > 1e-9,   msg(end + 1) = "J ≠ λC + (1−λ)R"; end
        if ~isempty(list{i, 3})
            fa = fullfile(gaDir, list{i, 3});
            if ~isfile(fa)
                msg(end + 1) = "元の " + list{i, 3} + " がない";
            else
                A = readmatrix(fa);
                nk = list{i, 4};
                if ~isequal(size(A, 1), 21) || ~isequal(M(:, 6:5 + nk), A(:, 6:end))
                    msg(end + 1) = "先頭の N−k 個が " + list{i, 3} + " と違う";
                end
            end
        end
    end
    if isempty(msg)
        status(i) = "OK";
    else
        status(i) = strjoin(msg, "，");
    end
end

%% 結果の表示
T = table(string(list(:, 1)), cell2mat(list(:, 2)), dates, status, ...
          'VariableNames', {'File', 'N', 'Date', 'Status'});
nOK = sum(status == "OK");
nMissing = sum(status == "ない");
nBad = nFile - nOK - nMissing;
fprintf('\n==== check_results（%s）====\n', part);
fprintf('予定 %d 個：OK %d，ない %d，おかしい %d\n', nFile, nOK, nMissing, nBad);
if any(~isnat(dates))
    fprintf('作った日時：最も古い %s，最も新しい %s\n', ...
        datestr(min(dates(~isnat(dates)))), datestr(max(dates(~isnat(dates)))));
end
if nMissing + nBad > 0
    fprintf('\n---- OK でないファイル ----\n');
    disp(T(T.Status ~= "OK", :));
else
    fprintf('すべて OK です．\n');
end
fprintf('\n---- 古い順に 5 個（前のモデルの結果が混ざっていないかの確認）----\n');
Tok = T(~isnat(T.Date), :);
Tok = sortrows(Tok, 'Date');
disp(Tok(1:min(5, height(Tok)), :));