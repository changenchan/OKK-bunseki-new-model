%% make_fig_sd_xyz.m
% 第3章 図「TCPとテーブル間の相対熱変位に対する温度影響度分布」
%   x, y, z の各方向について，温度影響度 S_d を有限要素モデルの節点ごとに
%   色で表し，fig_sd_x.png / fig_sd_y.png / fig_sd_z.png を出力する．
%
% 必要なファイル（../data に置く）
%   ModelInfo.mat : T6 の ModelInfo（XYZ_TE, Sd_rel_row.x/y/z）
%
% 使い方
%   1) 下の「設定」だけを書き換えて実行する．
%   2) 見た目の調整だけなら cfg.dirs を {'z'} などにして1方向ずつ回すと速い．

clear; close all;

%% ======================= 設定（ここだけ触る） =======================
here = fileparts(mfilename('fullpath'));
cfg.modelInfo = fullfile(here, '..', 'data', 'ModelInfo.mat');
cfg.outDir    = fullfile(here, '..', 'figures');

% --- 描く方向と出力ファイル名 ---
cfg.dirs  = {'x', 'y', 'z'};
cfg.files = struct('x', 'fig_sd_x', 'y', 'fig_sd_y', 'z', 'fig_sd_z');

% --- 色 ---
cfg.clim    = [-0.10 0.10];            % [um/K]，3方向共通．超えた値は端の色
cfg.cmap    = jet(256);
cfg.cbLabel = 'Temperature sensitivity (\mum/K)';
cfg.cbTicks = -0.10:0.05:0.10;

% --- 見る向き（az, el は MATLAB の view(az, el) と同じ） ---
%   az = 0, el = 0   : -Y 側（正面）から
%   az = -90, el = 0 : -X 側（左側面）から
%   az = 0, el = 90  : +Z 側（上）から
%   az = 180, el = 0 : +Y 側（背面）から
%   zoom は各パネルだけの拡大率（1 = そのまま）
cfg.views = struct( ...
    'name', {'3D view', 'From -Y', 'From -X', 'From +Z', '3D view (rear)'}, ...
    'az',   {-37.5,                0,         -90,       0,         142.5}, ...
    'el',   {30,                   0,         0,         90,        30}, ...
    'zoom', {1,                    1,         1,         1,         1});

% 方向ごとに使う向き（上の cfg.views の番号を並べる）
%   並び順 = 左上, 右上, 左下, 右下
cfg.viewSel.x = [1 2 3 4];
cfg.viewSel.y = [1 2 3 4];
cfg.viewSel.z = [1 2 3 4];

% --- 図の大きさとパネルの並び ---
%   論文では 1 ページに 2 方向分（図 2 枚）を縦に並べる．
%   図の高さは本文の高さの半分以下（本文の高さ 240 mm を仮定）．
%   幅は 2x2 のパネルとカラーバーが無駄なく入る値（パネルは縦長なので約 0.9 : 1）．
%   tex では幅 9cm でそのまま（等倍で）載せる → 文字は下で指定した pt になる．
cfg.figW        = 9;           % 図の幅 [cm]
cfg.figH        = 10;          % 図の高さ [cm]
cfg.grid        = [2 2];       % [行 列]
cfg.tileSpacing = 'tight';     % 'loose' | 'compact' | 'tight' | 'none'
cfg.padding     = 'tight';     % 'loose' | 'compact' | 'tight'

% --- 縮尺 ---
cfg.sameScale = false;         % false: 各パネルいっぱいに描く（analyze と同じ）
                               % true : 全パネルで縮尺をそろえる（小さくなりやすい）
cfg.viewAngle = 6;             % sameScale = true のときの視野角 [deg]．小さいほど大きく写る
cfg.margin    = 0.01;          % 表示範囲の余白（モデルの大きさに対する割合）

% --- 座標軸（analyze と同じく目盛付きの軸を出す） ---
cfg.showAxes   = true;         % false にすると軸を消す
cfg.axFontSize = 10.5;           % 目盛と軸ラベルの文字の大きさ
cfg.axLabels   = {'X (mm)', 'Y (mm)', 'Z (mm)'};
cfg.tickStep   = 500;          % 目盛の間隔 [mm]（X, Y, Z 共通）

% --- 文字 ---
cfg.fontName       = 'Arial';
cfg.titleFontSize  = 10.5;      % パネルの題目
cfg.showPanelTitle = true;
cfg.cbFontSize     = 10.5;      % カラーバーの目盛と軸ラベル
cfg.cbWidthScale   = 1.0;      % カラーバーの太さの倍率

% --- 節点の点 ---
cfg.markerSize  = 2;           % 点の大きさ（scatter3 の SizeData）
cfg.sortByAbs   = false;       % |S_d| の大きい節点を手前（後から）描く

% --- 座標軸の矢印（X赤・Y緑・Z青） ---
cfg.triad          = false;          % 軸を消したときに使う
cfg.triadOrigin    = [-400 -400 0];   % 矢印の根元 [mm]
cfg.triadLen       = 300;             % 矢印の長さ [mm]
cfg.triadLineWidth = 1.5;
cfg.triadFontSize  = 15;

% --- 出力 ---
cfg.dpi     = 600;
cfg.saveFig = true;            % .fig も保存する
%% ====================================================================

if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end

%% ---- データ ----
tmp = load(cfg.modelInfo, 'ModelInfo');
MI  = tmp.ModelInfo;
XYZ = double(MI.XYZ_TE);
if size(XYZ,1) ~= numel(MI.TE_nodes), XYZ = XYZ.'; end

%% ---- 全パネル共通の表示範囲（縮尺をそろえるため） ----
P = XYZ;
lim = [min(P); max(P)];
lim = lim + [-1; 1] * cfg.margin * (lim(2,:) - lim(1,:));

%% ---- 方向ごとに描く ----
for d = 1:numel(cfg.dirs)
    a  = cfg.dirs{d};
    sd = double(MI.Sd_rel_row.(a)(:));
    vs = cfg.viewSel.(a);
    if cfg.sortByAbs
        [~, ord] = sort(abs(sd), 'ascend');
    else
        ord = (1:numel(sd)).';
    end

    fig = figure('Units', 'centimeters', 'Position', [2 2 cfg.figW cfg.figH], ...
                 'Color', 'w', 'Name', ['Sd ' a]);
    t = tiledlayout(fig, cfg.grid(1), cfg.grid(2), ...
                    'TileSpacing', cfg.tileSpacing, 'Padding', cfg.padding);

    for k = 1:numel(vs)
        v  = cfg.views(vs(k));
        ax = nexttile(t);
        hold(ax, 'on');

        scatter3(ax, XYZ(ord,1), XYZ(ord,2), XYZ(ord,3), cfg.markerSize, ...
                 sd(ord), 'filled');
        if cfg.triad
            draw_triad(ax, cfg);
        end

        colormap(ax, cfg.cmap);
        caxis(ax, cfg.clim);
        axis(ax, 'equal');
        if cfg.showAxes
            box(ax, 'on');
            set(ax, 'FontName', cfg.fontName, 'FontSize', cfg.axFontSize);
            xlabel(ax, cfg.axLabels{1}); ylabel(ax, cfg.axLabels{2}); zlabel(ax, cfg.axLabels{3});
            ts = cfg.tickStep;
            xticks(ax, ceil(lim(1,1)/ts)*ts : ts : floor(lim(2,1)/ts)*ts);
            yticks(ax, ceil(lim(1,2)/ts)*ts : ts : floor(lim(2,2)/ts)*ts);
            zticks(ax, ceil(lim(1,3)/ts)*ts : ts : floor(lim(2,3)/ts)*ts);
        else
            axis(ax, 'off');
        end
        xlim(ax, lim(:,1)); ylim(ax, lim(:,2)); zlim(ax, lim(:,3));
        view(ax, v.az, v.el);
        camproj(ax, 'orthographic');
        if cfg.sameScale
            ax.CameraViewAngle = cfg.viewAngle;
        end
        if v.zoom ~= 1
            camzoom(ax, v.zoom);
        end
        if cfg.showPanelTitle
            title(ax, v.name, 'FontName', cfg.fontName, ...
                  'FontSize', cfg.titleFontSize, 'FontWeight', 'normal');
        end
    end

    cb = colorbar(ax);
    cb.Layout.Tile = 'east';
    cb.Ticks    = cfg.cbTicks;
    cb.FontName = cfg.fontName;
    cb.FontSize = cfg.cbFontSize;
    cb.Label.String   = cfg.cbLabel;
    cb.Label.FontName = cfg.fontName;
    cb.Label.FontSize = cfg.cbFontSize;
    if cfg.cbWidthScale ~= 1
        drawnow;
        cb.Position(3) = cb.Position(3) * cfg.cbWidthScale;
    end

    drawnow;
    fn = fullfile(cfg.outDir, cfg.files.(a));
    exportgraphics(fig, [fn '.png'], 'Resolution', cfg.dpi);
    if cfg.saveFig, savefig(fig, [fn '.fig']); end
    fprintf('saved: %s.png\n', fn);
end

%% ===================== local functions =====================
function draw_triad(ax, cfg)
o   = cfg.triadOrigin;
L   = cfg.triadLen;
col = [1 0 0; 0 0.6 0; 0 0 1];      % X赤・Y緑・Z青
lab = {'X', 'Y', 'Z'};
for j = 1:3
    e = zeros(1,3); e(j) = L;
    quiver3(ax, o(1), o(2), o(3), e(1), e(2), e(3), 0, ...
            'Color', col(j,:), 'LineWidth', cfg.triadLineWidth, 'MaxHeadSize', 0.4, ...
            'Clipping', 'off');
    p = o + 1.18 * e;
    text(ax, p(1), p(2), p(3), lab{j}, 'Color', col(j,:), ...
         'FontName', cfg.fontName, 'FontSize', cfg.triadFontSize, ...
         'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'Clipping', 'off');
end
end