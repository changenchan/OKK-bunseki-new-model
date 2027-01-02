function [ids, added, nFallback] = heater_split(ids, k, lambda, heaterXYZ, r, nodeXYZ, Sd, sensorXYZ, drank, placeRule, pos, w)
% heater_split  熱源を含む領域を分割するように，センサを k 個追加する
%
%   [ids, added, nFallback] = heater_split(ids, k, lambda, heaterXYZ, r, ...
%                                          nodeXYZ, Sd, sensorXYZ, drank, placeRule, pos, w)
%
% 入力
%   ids       : GA で選んだセンサ番号（1〜398，N−k 個）
%   k         : 追加するセンサの数
%   lambda    : その解の λ（J = λC + (1−λ)R の計算に使う）
%   heaterXYZ : 熱源の代表点の座標 [mm]（熱源の数 × 3）
%   r         : 熱源領域の半径 [mm]
%   nodeXYZ   : FEM 節点の座標（節点数 × 3）
%   Sd        : 節点の影響度（符号つき）．節点数 × 方向の数（単軸なら 1 列，3 軸同時なら x・y・z の 3 列）
%   sensorXYZ : 候補点の座標（398 × 3）
%   drank     : 各節点から近い順の候補点番号（節点数 × 398）
%   placeRule : 'J'（既定．J が最大の候補点）または 'centroid'（|Sd| 重心に一番近い候補点）
%   pos       : （省略可）drank の逆引き．make_proposed.m で 1 回だけ作って渡すと速い
%   w         : （省略可）方向の重み（1 × 方向の数）．単軸なら 1
%
% 出力
%   ids       : 追加後のセンサ番号（N 個．元の ids の後ろに追加分）
%   added     : 追加した k 個のセンサ番号（追加した順）
%   nFallback : そのうち，熱源の分割ができず総当たりで追加した数
%
% 手順（1 個追加するごとにくり返す）
%   ① 全節点を，いま選んでいるセンサのうち一番近いものに割り当てる
%   ② 負担 B_i = 各センサが受け持つ「熱源領域（どれかの熱源から r 以内）の節点」の
%      Σ_a w_a |Sd_a| の合計（第 2 章の式．単軸なら |Sd| の合計）
%   ③ 負担が最大のセンサの領域の中にある未選択の候補点から，1 個選んで追加する
%        'J'        ：1 個ずつ足してみて，J（同じ λ）が最大の点
%        'centroid' ：その領域の熱源部分の重心（重み Σ_a w_a |Sd_a|）に一番近い点
%      領域の中に候補点がなければ，その領域を飛ばして次に負担が大きい領域を使う
%      （飛ばした領域は，次に 1 個追加したあとで候補に戻す）
%   負担が 0 より大きい領域のどれにも候補点がないときは，
%   未選択の全候補点から J が最大の点を追加する（総当たり．nFallback に数える）
%
% 単軸（Sd が 1 列，w = 1）のときは，これまでの heater_split と同じ計算になる．

if nargin < 10 || isempty(placeRule)
    placeRule = 'J';
end
assert(any(strcmpi(placeRule, {'J', 'centroid'})), 'placeRule は ''J'' か ''centroid'' です');

Sd = double(Sd);
if isvector(Sd), Sd = Sd(:); end
nA = size(Sd, 2);
if nargin < 12 || isempty(w)
    assert(nA == 1, '3 軸同時のときは重み w を指定してください');
    w = 1;
end
w = w(:)';
assert(numel(w) == nA, '重み w の数と Sd の列数が違います');

ids = ids(:)';
Ns = size(sensorXYZ, 1);
nNode = size(nodeXYZ, 1);
absSd = abs(Sd) * w';              % 節点ごとの Σ_a w_a |Sd_a|

% 熱源領域（どれかの熱源から r 以内の節点）
dmin = inf(nNode, 1);
for h = 1:size(heaterXYZ, 1)
    dmin = min(dmin, sqrt(sum((nodeXYZ - heaterXYZ(h, :)).^2, 2)));
end
inH = dmin < r;

% pos(n, s)：節点 n から見て候補点 s が何番目に近いか（drank の逆引き）
if nargin < 11 || isempty(pos)
    pos = makePos(drank);
end

added = zeros(1, 0);
nFallback = 0;
blocked = [];
while numel(added) < k
    % ① 割り当て（owner は ids の何番目か）
    owner = assignOwner(ids, drank, Ns);

    % ② 負担
    burden = accumarray(owner(inH), absSd(inH), [numel(ids) 1])';
    burden(blocked) = 0;
    [bmax, j] = max(burden);

    if bmax <= 0
        % 分割できる熱源領域がない → 総当たり
        cand = setdiff(1:Ns, ids);
        c = bestByJ(cand, ids, owner, lambda, Sd, pos, w);
        nFallback = nFallback + 1;
    else
        % ③ 領域 j の中の未選択の候補点（一番近い選択センサが j の候補点）
        cand = setdiff(1:Ns, ids);
        dc = zeros(numel(cand), numel(ids));
        for q = 1:numel(ids)
            dc(:, q) = sum((sensorXYZ(cand, :) - sensorXYZ(ids(q), :)).^2, 2);
        end
        [~, nearSel] = min(dc, [], 2);
        cand = cand(nearSel == j);
        if isempty(cand)
            blocked(end + 1) = j; %#ok<AGROW>
            continue;
        end
        if strcmpi(placeRule, 'J')
            c = bestByJ(cand, ids, owner, lambda, Sd, pos, w);
        else
            m = inH & owner == j;
            cen = sum(nodeXYZ(m, :) .* absSd(m), 1) / sum(absSd(m));
            [~, b] = min(sum((sensorXYZ(cand, :) - cen).^2, 2));
            c = cand(b);
        end
    end
    ids(end + 1) = c; %#ok<AGROW>
    added(end + 1) = c; %#ok<AGROW>
    blocked = [];
end
end

% ----------------------------------------------------------------
function pos = makePos(drank)
[nNode, Ns] = size(drank);
pos = zeros(nNode, Ns, 'uint16');
for j = 1:Ns
    pos(sub2ind([nNode Ns], (1:nNode)', double(drank(:, j)))) = j;
end
end

function S = accumCols(subs, V, n)
% accumarray を列ごとに行う（V：節点 × 方向）
S = zeros(n, size(V, 2));
for a = 1:size(V, 2)
    S(:, a) = accumarray(subs(:), V(:, a), [n 1]);
end
end

function c = bestByJ(cand, ids, owner, lambda, Sd, pos, w)
% 候補点を 1 個ずつ足してみて，J が最大の点を返す
nNode = size(Sd, 1);
ownerSensor = ids(owner);                                   % 各節点の担当センサ番号
ownerPos = pos(sub2ind(size(pos), (1:nNode)', ownerSensor(:)));
sens0 = accumCols(owner, Sd, numel(ids));                   % センサ × 方向
bestJ = -inf;
c = cand(1);
for i = 1:numel(cand)
    moved = pos(:, cand(i)) < ownerPos;                      % 新しい点のほうが近い節点
    sens = sens0 - accumCols(owner(moved), Sd(moved, :), numel(ids));
    sens(end + 1, :) = sum(Sd(moved, :), 1); %#ok<AGROW>
    J = jFromSens(sens, lambda, Sd, w);
    if J > bestJ
        bestJ = J;
        c = cand(i);
    end
end
end

function J = jFromSens(sens, lambda, Sd, w)
% GA_placement.m の calcCRJ と同じ式（方向ごとの C_a・R_a を重み w で足す）
N_select = size(sens, 1);
C = 0; R = 0;
for a = 1:size(Sd, 2)
    gamma = sqrt(sum(sens(:, a).^2));
    sigma = sum(abs(sens(:, a)));
    s_a = sum(Sd(:, a));
    s_a_abs = sum(abs(Sd(:, a)));
    C_a = (sigma - abs(s_a)) / ((s_a_abs - abs(s_a)) + eps);
    R_a = (sqrt((s_a^2 + s_a_abs^2) / 2) - gamma) / ...
        ((sqrt((s_a^2 + s_a_abs^2) / 2) - abs(s_a) / sqrt(N_select)) + eps);
    C = C + w(a) * C_a;
    R = R + w(a) * R_a;
end
J = lambda * C + (1 - lambda) * R;
end

function owner = assignOwner(ids, drank, Ns)
% 各節点について，drank を近い順にたどり，最初に当たった選択センサの「ids の何番目か」を返す
flag = zeros(1, Ns);
flag(ids) = 1:numel(ids);
F = flag(drank);
[~, col] = max(F > 0, [], 2);
owner = F(sub2ind(size(F), (1:size(F, 1))', col));
end