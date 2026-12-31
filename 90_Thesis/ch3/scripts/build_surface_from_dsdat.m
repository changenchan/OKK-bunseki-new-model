function S = build_surface_from_dsdat(dsdat, TE_nodes, XYZ_TE, featureAngle, checkCoords)
% build_surface_from_dsdat
%   ANSYS Mechanical の入力ファイル（ds.dat）からソリッド要素を読み，
%   モデルの外表面（三角形パッチ）と，形状の稜線（feature edge）を作る．
%
%   入力
%     dsdat        : ds.dat のパス
%     TE_nodes     : Sd の並び順の節点番号（ModelInfo.TE_nodes）
%     XYZ_TE       : TE_nodes 順の節点座標 [mm]（ModelInfo.XYZ_TE）
%     featureAngle : 稜線とみなす面の折れ角 [deg]（例 30）
%     checkCoords  : true なら ds.dat の節点座標と XYZ_TE を照合する
%
%   出力 S
%     S.V  : 頂点座標（= XYZ_TE, Sd と同じ並び）
%     S.F  : 外表面の三角形（S.V の行番号）
%     S.E  : 稜線（S.V の行番号の組）
%     S.info : 読み込み結果の記録
%
%   注意
%     ・ソリッド要素の EBLOCK（"eblock,...,solid"）だけを読む．
%       接触要素やばね要素は読まない．
%     ・4節点/10節点四面体，8節点/20節点六面体（縮退した四面体・三角柱・
%       四角錐を含む）に対応する．中間節点は使わない．
%     ・部品どうしで節点を共有していない場合，部品の境界面も「外表面」に
%       なるが，内部に隠れるので見た目には影響しない．

if nargin < 4 || isempty(featureAngle), featureAngle = 30; end
if nargin < 5 || isempty(checkCoords),  checkCoords  = true; end

TE_nodes = round(double(TE_nodes(:)));
XYZ_TE   = double(XYZ_TE);
if size(XYZ_TE,1) ~= numel(TE_nodes), XYZ_TE = XYZ_TE.'; end

fprintf('[surface] reading %s ...\n', dsdat);
txt   = fileread(dsdat);
lines = regexp(txt, '\r?\n', 'split');
clear txt

%% ---- 1) ソリッド要素の EBLOCK を読む ----
tetC = zeros(0,4);   % 四面体の頂点
hexC = zeros(0,8);   % 六面体系の頂点（縮退を含む）
nSkip = 0; nBlock = 0;
i = 1; nL = numel(lines);
while i <= nL
    ln = lines{i};
    if numel(ln) >= 6 && strcmpi(ln(1:6), 'eblock') && ~isempty(regexpi(ln, ',\s*solid'))
        nBlock = nBlock + 1;
        fmt = lines{i+1};
        w = sscanf(regexprep(fmt, '^\(\s*\d+\s*i\s*(\d+).*$', '$1', 'ignorecase'), '%d');
        if isempty(w), error('EBLOCK の書式を読めません: %s', fmt); end
        i = i + 2;
        bufT = zeros(200000,4); nT = 0;
        bufH = zeros(200000,8); nH = 0;
        while i <= nL
            v = parse_fixed_int(lines{i}, w); i = i + 1;
            if isempty(v), continue; end
            if v(1) == -1, break; end
            nn = v(9);
            nodes = v(12:end);
            while numel(nodes) < nn          % 継続行（10節点・20節点要素）
                nodes = [nodes, parse_fixed_int(lines{i}, w)]; %#ok<AGROW>
                i = i + 1;
            end
            switch nn
                case {4, 10}
                    nT = nT + 1;
                    if nT > size(bufT,1), bufT = [bufT; zeros(size(bufT))]; end %#ok<AGROW>
                    bufT(nT,:) = nodes(1:4);
                case {8, 20}
                    nH = nH + 1;
                    if nH > size(bufH,1), bufH = [bufH; zeros(size(bufH))]; end %#ok<AGROW>
                    bufH(nH,:) = nodes(1:8);
                otherwise
                    nSkip = nSkip + 1;
            end
        end
        tetC = [tetC; bufT(1:nT,:)]; %#ok<AGROW>
        hexC = [hexC; bufH(1:nH,:)]; %#ok<AGROW>
    else
        i = i + 1;
    end
end
if nBlock == 0
    error('ds.dat にソリッド要素の EBLOCK（"eblock,...,solid"）が見つかりません．');
end
fprintf('[surface] solid EBLOCK = %d, tet = %d, hex系 = %d, skipped = %d\n', ...
        nBlock, size(tetC,1), size(hexC,1), nSkip);

%% ---- 2) 要素の面を作る ----
triF  = zeros(0,3);
quadF = zeros(0,4);
if ~isempty(tetC)
    tf = [1 2 3; 1 2 4; 2 3 4; 1 3 4];
    for k = 1:4
        triF = [triF; tetC(:, tf(k,:))]; %#ok<AGROW>
    end
end
if ~isempty(hexC)
    hf = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
    for k = 1:6
        Q = hexC(:, hf(k,:));
        nu = unique_count_rows(Q);
        quadF = [quadF; Q(nu == 4, :)]; %#ok<AGROW>
        Qt = Q(nu == 3, :);
        for r = 1:size(Qt,1)            % 縮退して三角形になった面
            [~, ia] = unique(Qt(r,:), 'stable');
            triF = [triF; Qt(r, sort(ia))]; %#ok<AGROW>
        end
    end
end

%% ---- 3) 1つの要素にしか属さない面 = 外表面 ----
triB  = boundary_faces(triF);
quadB = boundary_faces(quadF);
F_id  = [triB; quadB(:,[1 2 3]); quadB(:,[1 3 4])];
fprintf('[surface] boundary tri = %d, quad = %d -> triangles = %d\n', ...
        size(triB,1), size(quadB,1), size(F_id,1));

%% ---- 4) 節点番号 -> Sd の並び（TE_nodes の行番号） ----
[tf, loc] = ismember(F_id, TE_nodes);
ok = all(tf, 2);
if any(~ok)
    warning('TE_nodes に無い節点を含む面が %d 個あり，除外しました．', sum(~ok));
end
F = loc(ok, :);
V = XYZ_TE;

%% ---- 5) 座標の照合（同じメッシュかどうか） ----
info.coordCheck = 'skipped';
if checkCoords
    [nid, nxyz] = read_nblock(lines);
    [tf2, loc2] = ismember(TE_nodes, nid);
    if ~all(tf2)
        warning('ds.dat の節点に無い TE_nodes が %d 個あります．メッシュが違う可能性があります．', sum(~tf2));
    end
    P = nxyz(loc2(tf2), :);
    Q = XYZ_TE(tf2, :);
    d1    = max(abs(P(:) - Q(:)));
    d1000 = max(abs(P(:)*1000 - Q(:)));
    [dmin, which] = min([d1, d1000]);
    units = {'mm', 'm'};
    fprintf('[surface] coord check: max|diff| = %.3g mm (ds.dat units: %s)\n', dmin, units{which});
    if dmin > 1e-2
        warning('ds.dat と ModelInfo の座標が一致しません（max %.3g mm）．メッシュを確認してください．', dmin);
    end
    info.coordCheck = sprintf('max|diff| = %.3g mm (%s)', dmin, units{which});
end

%% ---- 6) 稜線（隣り合う面の折れ角が featureAngle 以上の辺） ----
E = feature_edges(V, F, featureAngle);
fprintf('[surface] feature edges = %d (angle >= %g deg)\n', size(E,1), featureAngle);

S.V = V; S.F = F; S.E = E;
info.nTet = size(tetC,1); info.nHex = size(hexC,1); info.nSkip = nSkip;
info.featureAngle = featureAngle; info.dsdat = dsdat;
S.info = info;
end

%% ===================== local functions =====================
function v = parse_fixed_int(ln, w)
% 固定幅 w の整数列を読む
ln = deblank(ln);
if isempty(ln), v = []; return; end
n  = ceil(numel(ln) / w);
ln = [ln, repmat(' ', 1, n*w - numel(ln))];
s  = [reshape(ln, w, n); repmat(' ', 1, n)];
v  = sscanf(s(:).', '%d').';
end

function nu = unique_count_rows(Q)
% 各行の異なる値の個数
Qs = sort(Q, 2);
nu = 1 + sum(diff(Qs, 1, 2) ~= 0, 2);
end

function B = boundary_faces(Fc)
% ちょうど1回だけ現れる面（並びは元のまま）
if isempty(Fc), B = zeros(0, size(Fc,2)); return; end
[~, ~, ic] = unique(sort(Fc, 2), 'rows');
cnt = accumarray(ic, 1);
B = Fc(cnt(ic) == 1, :);
end

function E = feature_edges(V, F, ang)
nf = size(F,1);
n  = cross(V(F(:,2),:) - V(F(:,1),:), V(F(:,3),:) - V(F(:,1),:), 2);
n  = n ./ max(sqrt(sum(n.^2, 2)), eps);
e  = [F(:,[1 2]); F(:,[2 3]); F(:,[3 1])];
fi = [(1:nf)'; (1:nf)'; (1:nf)'];
[ue, ~, ic] = unique(sort(e, 2), 'rows');
cnt = accumarray(ic, 1);
[ics, ord] = sort(ic);
fis = fi(ord);
first = [1; find(diff(ics)) + 1];          % 各辺の最初の出現位置
isFeat = cnt ~= 2;                          % 開いた辺・3面以上が集まる辺
two = find(cnt == 2);
f1 = fis(first(two)); f2 = fis(first(two) + 1);
c  = abs(sum(n(f1,:) .* n(f2,:), 2));       % 面の向きの裏表は問わない
isFeat(two) = c < cosd(ang);
E = ue(isFeat, :);
end

function [nid, xyz] = read_nblock(lines)
% NBLOCK（節点番号と座標）を読む．値が省略された座標は 0
nid = []; xyz = zeros(0,3);
i = 1; nL = numel(lines);
while i <= nL
    ln = lines{i};
    if numel(ln) >= 6 && strcmpi(ln(1:6), 'nblock')
        fmt = lines{i+1};
        tk = regexp(fmt, '(\d+)\s*i\s*(\d+)\s*,\s*(\d+)\s*e\s*(\d+)', 'tokens', 'once', 'ignorecase');
        if isempty(tk), error('NBLOCK の書式を読めません: %s', fmt); end
        ni = str2double(tk{1}); wi = str2double(tk{2}); wr = str2double(tk{4});
        i = i + 2;
        buf = zeros(200000, 4); k = 0;
        while i <= nL
            ln = lines{i}; i = i + 1;
            t = strtrim(ln);
            if isempty(t), continue; end
            if strncmp(t, '-1', 2) || strncmpi(t, 'n,', 2) || ~isempty(regexp(t, '^[a-zA-Z/]', 'once'))
                break;
            end
            L = ni*wi + 3*wr;
            if numel(ln) < L, ln = [ln, repmat(' ', 1, L - numel(ln))]; end
            id = sscanf(ln(1:wi), '%d');
            r  = zeros(1,3);
            for j = 1:3
                s = strtrim(ln(ni*wi + (j-1)*wr + (1:wr)));
                if ~isempty(s), r(j) = str2double(s); end
            end
            k = k + 1;
            if k > size(buf,1), buf = [buf; zeros(size(buf))]; end %#ok<AGROW>
            buf(k,:) = [id, r];
        end
        nid = [nid; buf(1:k,1)]; %#ok<AGROW>
        xyz = [xyz; buf(1:k,2:4)]; %#ok<AGROW>
    else
        i = i + 1;
    end
end
if isempty(nid), error('ds.dat に NBLOCK が見つかりません．'); end
end