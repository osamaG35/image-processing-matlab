%% SIMULASYON ODEVI 3 - SORU 1 ve SORU 2 (tek dosya)
% SORU 1: Histogram esitleme (HE), gamma duzeltme (gamma < 1 ve > 1),
%         adaptif histogram esitleme (AHE ve CLAHE) + histogram karsilastirmasi.
% SORU 2: Laplacian operatoru, cikarimli Laplacian (f - Lap f) ve
%         yuksek-vurgu (high-emphasis) filtresi; keskin kenarli ve yumusak
%         hatli iki goruntu uzerinde kenar iyilestirme karsilastirmasi.
%
% Gereksinim: MATLAB R2018b+ ve Image Processing Toolbox
% Ciktilar  : outputs/ klasorune PNG figurler (S1_*, S2_*),
%             S1_metrikler.csv, S2_metrikler.csv ve konsol.txt
% Calistirma: Run (F5) ile bastan sona tek seferde calistir.

%% ======================= ORTAK AYARLAR =======================
diary off;                 % onceki yarim kalan calistirmadan acik kalan log'u kapat
clear; close all; clc;

outDir = 'outputs';
if ~exist(outDir, 'dir'), mkdir(outDir); end
logFile = fullfile(outDir, 'konsol.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);

%% ============================ SORU 1 ============================
fprintf('==================== SORU 1 ====================\n');
%% [S1] Goruntu secimi
% Hem parlak hem karanlik bolgeleri olan bir goruntu gerekiyor.
% office_4.jpg: parlak pencere + karanlik oda ici (IPT ile gelir).
% Uygun degilse listedeki siralamayi degistir (or. 'office_5.jpg', 'tire.tif').
candidates = {'office_4.jpg', 'tire.tif', 'pout.tif'};

I = []; imgName = '';
for k = 1:numel(candidates)
    if exist(candidates{k}, 'file')
        I = imread(candidates{k});
        imgName = candidates{k};
        break;
    end
end
if isempty(I), error('Aday goruntulerin hicbiri bulunamadi.'); end
if size(I, 3) == 3, I = rgb2gray(I); end
I = im2double(I);
[M, N] = size(I);
fprintf('Kullanilan goruntu: %s  (%d x %d)\n\n', imgName, M, N);

%% [S1] Parametreler
gLow  = 0.5;      % gamma < 1 : karanlik bolgeleri acar
gHigh = 2.0;      % gamma > 1 : parlak bolgeleri bastirir / koyulastirir
nTiles = [8 8];   % AHE/CLAHE karo sayisi
clipLim = 0.01;   % CLAHE kirpma limiti (MATLAB varsayilani)

%% [S1] Yontemler
J = cell(1, 6); T = cell(1, 6);
J{1} = I;                         T{1} = 'Original';
[J{2}, heMap] = histeq(I, 256);   T{2} = 'Histogram equalization (HE)';
% Gamma: s = r^gamma  (imadjust(I, [], [], gamma) ile ayni sonuc)
J{3} = I .^ gLow;                 T{3} = sprintf('Gamma = %.1f (< 1)', gLow);
J{4} = I .^ gHigh;                T{4} = sprintf('Gamma = %.1f (> 1)', gHigh);
J{5} = adapthisteq(I, 'NumTiles', nTiles, 'ClipLimit', 1, 'Distribution', 'uniform');
T{5} = 'AHE (no clipping)';
J{6} = adapthisteq(I, 'NumTiles', nTiles, 'ClipLimit', clipLim, 'Distribution', 'uniform');
T{6} = sprintf('CLAHE (ClipLimit = %.2f)', clipLim);

%% [S1] En karanlik ve en parlak bolgeyi otomatik bul
w = max(16, round(min(M, N) / 5));
[rowsD, colsD] = pickBlock(I, w, 'min');   % en karanlik blok
[rowsB, colsB] = pickBlock(I, w, 'max');   % en parlak blok

%% [S1] Fig 1: Goruntuler
f1 = figure('Name', 'S1 - Images', 'Color', 'w', 'Position', [40 40 1400 820]);
for k = 1:6
    subplot(2, 3, k); imshow(J{k}); title(T{k}, 'FontSize', 11);
    if k == 1
        hold on;
        rectangle('Position', [colsD(1) rowsD(1) w w], 'EdgeColor', 'c', 'LineWidth', 1.5);
        rectangle('Position', [colsB(1) rowsB(1) w w], 'EdgeColor', 'm', 'LineWidth', 1.5);
        text(colsD(1), rowsD(1) - 4, 'dark ROI', 'Color', 'c', 'FontWeight', 'bold');
        text(colsB(1), rowsB(1) - 4, 'bright ROI', 'Color', 'm', 'FontWeight', 'bold');
        hold off;
    end
end
sgtitle(sprintf('Q1 - Contrast enhancement results (%s)', imgName), 'Interpreter', 'none');
saveFig(f1, fullfile(outDir, 'S1_fig1_goruntuler.png'));

%% [S1] Fig 2: Histogramlar (orijinal ust uste)
[hOrig, x] = imhist(I, 256);
f2 = figure('Name', 'S1 - Histograms', 'Color', 'w', 'Position', [60 60 1400 820]);
for k = 1:6
    subplot(2, 3, k);
    h = imhist(J{k}, 256);
    bar(x, h, 1, 'FaceColor', [0.20 0.45 0.80], 'EdgeColor', 'none'); hold on;
    if k > 1
        stairs(x, hOrig, 'Color', [0.85 0.33 0.10], 'LineWidth', 1.0);
        legend({'Result', 'Original'}, 'Location', 'best');
    end
    hold off; xlim([0 1]); grid on;
    title(T{k}, 'FontSize', 11); xlabel('Gray level'); ylabel('Pixel count');
end
sgtitle('Q1 - Histograms (orange: original histogram)');
saveFig(f2, fullfile(outDir, 'S1_fig2_histogramlar.png'));

%% [S1] Fig 3: Donusum egrileri, CLAHE sacilimi, CDF
r = linspace(0, 1, 256);
f3 = figure('Name', 'S1 - Mappings & CDFs', 'Color', 'w', 'Position', [80 80 1500 470]);

subplot(1, 3, 1);
plot(r, r, 'k--', r, r .^ gLow, r, r .^ gHigh, linspace(0, 1, numel(heMap)), heMap, 'LineWidth', 1.5);
axis square; grid on; xlabel('Input r'); ylabel('Output s');
legend({'Identity', sprintf('\\gamma = %.1f', gLow), sprintf('\\gamma = %.1f', gHigh), 'HE mapping'}, ...
       'Location', 'southeast');
title('Point transforms s = T(r)');

subplot(1, 3, 2);
rng(0); idx = randperm(numel(I), min(20000, numel(I)));
plot(I(idx), J{5}(idx), '.', 'MarkerSize', 4); hold on;
plot(I(idx), J{6}(idx), '.', 'MarkerSize', 4);
plot(r, r, 'k--'); hold off;
axis square; grid on; xlim([0 1]); ylim([0 1]);
xlabel('Input r'); ylabel('Output s');
legend({'AHE', 'CLAHE', 'Identity'}, 'Location', 'southeast');
title('AHE/CLAHE: input vs output (not a single curve)');

subplot(1, 3, 3); hold on;
for k = 1:6
    c = cumsum(imhist(J{k}, 256)) / numel(I);
    plot(x, c, 'LineWidth', 1.5);
end
plot(x, x, 'k:'); hold off;
axis square; grid on; xlabel('Gray level'); ylabel('CDF');
legend([T, {'Ideal uniform'}], 'Location', 'southeast', 'FontSize', 7);
title('Cumulative histograms (CDF)');
saveFig(f3, fullfile(outDir, 'S1_fig3_donusum_cdf.png'));

%% [S1] Fig 4: Karanlik / parlak ROI yakin plan
f4 = figure('Name', 'S1 - ROI zoom', 'Color', 'w', 'Position', [100 100 1500 560]);
for k = 1:6
    subplot(2, 6, k);     imshow(J{k}(rowsD, colsD)); title({T{k}, 'dark ROI'}, 'FontSize', 8);
    subplot(2, 6, k + 6); imshow(J{k}(rowsB, colsB)); title('bright ROI', 'FontSize', 8);
end
sgtitle('Q1 - Zoom: darkest (top) and brightest (bottom) regions');
saveFig(f4, fullfile(outDir, 'S1_fig4_roi_zoom.png'));

%% [S1] Metrik tablosu
Method = T(:);
Mean = zeros(6, 1); Std = Mean; Entropy = Mean; BlackPct = Mean; WhitePct = Mean;
Levels = Mean; StdDarkROI = Mean; StdBrightROI = Mean;
for k = 1:6
    u8 = im2uint8(J{k});
    Mean(k)         = mean(J{k}(:));
    Std(k)          = std(J{k}(:));
    Entropy(k)      = entropy(u8);
    BlackPct(k)     = 100 * mean(u8(:) <= 2);     % alt uca yigilma (siyaha doyma)
    WhitePct(k)     = 100 * mean(u8(:) >= 253);   % ust uca yigilma (beyaza doyma)
    Levels(k)       = numel(unique(u8));          % kullanilan farkli gri seviye sayisi
    StdDarkROI(k)   = std2(J{k}(rowsD, colsD));   % karanlik bolgedeki detay (yerel kontrast)
    StdBrightROI(k) = std2(J{k}(rowsB, colsB));   % parlak bolgedeki detay
end
tbl1 = table(Method, Mean, Std, Entropy, BlackPct, WhitePct, Levels, StdDarkROI, StdBrightROI);
disp(tbl1);
writetable(tbl1, fullfile(outDir, 'S1_metrikler.csv'));

fprintf('\nROI boyutu: %d x %d piksel\n', w, w);
fprintf('Karanlik ROI ortalamasi (orijinal): %.3f | Parlak ROI ortalamasi (orijinal): %.3f\n', ...
        mean2(I(rowsD, colsD)), mean2(I(rowsB, colsB)));

%% ============================ SORU 2 ============================
fprintf('\n==================== SORU 2 ====================\n');
%% [S2] Goruntuler
names  = {'circuit.tif', 'pout.tif'};                 % IPT ile gelir
labels = {'Sharp edges (circuit.tif)', 'Smooth features (pout.tif)'};
tags   = {'keskin', 'yumusak'};

%% [S2] Parametreler
lapType = 4;        % 4: [0 1 0;1 -4 1;0 1 0]  |  8: [1 1 1;1 -8 1;1 1 1]
D0n = 0.05;         % Butterworth yuksek geciren kesim frekansi (cycles/pixel, 0..0.5)
nBW = 2;            % Butterworth derecesi
k1  = 1.0;          % yuksek-vurgu: DC/dusuk frekans kazanci
k2  = 1.5;          % yuksek-vurgu: yuksek frekans ek kazanci -> H(inf) = k1 + k2
% H(u,v) = k1 + k2 * H_HP(u,v)

if lapType == 4
    Lk = [0 1 0; 1 -4 1; 0 1 0];
else
    Lk = [1 1 1; 1 -8 1; 1 1 1];
end
Kc = -Lk; Kc(2, 2) = Kc(2, 2) + 1;   % f - Lap(f) icin tek maske (4-komsu: [0 -1 0;-1 5 -1;0 -1 0])
fprintf('Laplacian maskesi:\n'); disp(Lk);
fprintf('Cikarimli Laplacian icin esdeger maske:\n'); disp(Kc);

Image = {}; Method = {}; MeanGrad = []; GradRatio = []; LapVar = []; FlatStd = []; ClipPct = [];
specFig = figure('Name', 'S2 - Spectra', 'Color', 'w', 'Position', [60 60 1300 820]);

for i = 1:numel(names)
    I = imread(names{i});
    if size(I, 3) == 3, I = rgb2gray(I); end
    I = im2double(I);
    [M, N] = size(I);
    fprintf('\n===== %s (%d x %d) =====\n', names{i}, M, N);

    % ---- 1) Laplacian ----
    lap = imfilter(I, Lk, 'replicate', 'conv');

    % ---- 2) Cikarimli Laplacian: g = f - Lap(f) ----
    subLapRaw = I - lap;
    chk = imfilter(I, Kc, 'replicate', 'conv');
    fprintf('f - Lap(f) ile tek maske arasindaki maks. fark: %.2e\n', max(abs(chk(:) - subLapRaw(:))));
    subLap = min(max(subLapRaw, 0), 1);

    % ---- 3) Yuksek-vurgu filtresi (frekans uzayi) ----
    heRaw = highEmphasis(I, D0n, nBW, k1, k2);
    he = min(max(heRaw, 0), 1);

    % ---- Kenar bakimindan en zengin blok ve satir (yakin plan / profil icin) ----
    G = imgradient(I);
    w = max(24, round(min(M, N) / 4));
    [rowsE, colsE] = pickBlock(G, w, 'max');
    m10 = max(1, round(0.1 * M));                      % ust/alt %10 kenar bolgesi haric
    rowScore = sum(G, 2); rowScore([1:m10, M - m10 + 1:M]) = -Inf;
    [~, rP] = max(rowScore);                           % en cok kenar iceren satir
    [~, cP] = max(G(rP, :));
    cRange = max(1, cP - 30):min(N, cP + 30);

    % ---- Figur: sonuclar ----
    f = figure('Name', ['S2 - ' labels{i}], 'Color', 'w', 'Position', [40 40 1400 820]);
    subplot(2, 3, 1); imshow(I); title('Original'); hold on;
    rectangle('Position', [colsE(1) rowsE(1) w w], 'EdgeColor', 'y', 'LineWidth', 1.5);
    plot([cRange(1) cRange(end)], [rP rP], 'r-', 'LineWidth', 1.5); hold off;
    subplot(2, 3, 2); imshow(lap, []); title('Laplacian \nabla^2 f (scaled for display)');
    subplot(2, 3, 3); imshow(subLap); title('Subtracting Laplacian  f - \nabla^2 f');
    subplot(2, 3, 4); imshow(he); title(sprintf('High-emphasis  k_1=%.1f, k_2=%.1f, D_0=%.2f', k1, k2, D0n));
    sep = ones(w, 3);
    subplot(2, 3, 5);
    imshow([I(rowsE, colsE), sep, subLap(rowsE, colsE), sep, he(rowsE, colsE)]);
    title({'Zoom (yellow box):', 'original | f - \nabla^2 f | high-emphasis'});
    subplot(2, 3, 6);
    plot(cRange, I(rP, cRange), 'k-', cRange, subLap(rP, cRange), 'b-', ...
         cRange, he(rP, cRange), 'r-', 'LineWidth', 1.3);
    grid on; xlabel('Column'); ylabel('Intensity'); ylim([-0.05 1.05]);
    legend({'Original', 'f - \nabla^2 f', 'High-emphasis'}, 'Location', 'best');
    title(sprintf('Line profile (row %d, red line)', rP));
    sgtitle(['Q2 - ' labels{i}], 'Interpreter', 'none');
    saveFig(f, fullfile(outDir, sprintf('S2_fig%d_%s.png', i, tags{i})));

    % ---- Spektrumlar ----
    figure(specFig);
    S = @(x) log(1 + abs(fftshift(fft2(x))));
    sO = S(I); sL = S(subLap); sH = S(he);
    cl = [0 max([sO(:); sL(:); sH(:)])];
    subplot(2, 3, 3 * (i - 1) + 1); imshow(sO, cl); title([names{i} ' - original'], 'Interpreter', 'none');
    subplot(2, 3, 3 * (i - 1) + 2); imshow(sL, cl); title('f - \nabla^2 f');
    subplot(2, 3, 3 * (i - 1) + 3); imshow(sH, cl); title('High-emphasis');

    % ---- Metrikler ----
    [rowsF, colsF] = pickFlat(I, w);   % en duz (homojen) bolge: gurultu/doku yukseltmesi icin
    outs  = {I, subLap, he};
    raws  = {I, subLapRaw, heRaw};
    mname = {'Original', 'Subtracting Laplacian', 'High-emphasis'};
    g0 = mean2(imgradient(I));
    for m = 1:3
        gm = mean2(imgradient(outs{m}));
        Image{end + 1, 1}  = names{i};                                  %#ok<SAGROW>
        Method{end + 1, 1} = mname{m};                                  %#ok<SAGROW>
        MeanGrad(end + 1, 1)  = gm;                                     %#ok<SAGROW>
        GradRatio(end + 1, 1) = gm / g0;                                %#ok<SAGROW>
        lo = imfilter(outs{m}, Lk, 'replicate', 'conv');
        LapVar(end + 1, 1)  = var(lo(:));                               %#ok<SAGROW>
        FlatStd(end + 1, 1) = std2(outs{m}(rowsF, colsF));              %#ok<SAGROW>
        ClipPct(end + 1, 1) = 100 * mean(raws{m}(:) < 0 | raws{m}(:) > 1); %#ok<SAGROW>
    end
    fprintf('Laplacian ciktisi araligi: [%.3f, %.3f], ortalama %.4f (DC kaybi)\n', ...
            min(lap(:)), max(lap(:)), mean(lap(:)));
end

figure(specFig);
sgtitle('Q2 - Log magnitude spectra (same color scale per row)');
saveFig(specFig, fullfile(outDir, 'S2_fig3_spektrumlar.png'));

%% [S2] Filtre frekans cevaplari
fr = linspace(0, 0.5, 400);          % normalize frekans (cycles/pixel), yatay eksen boyunca
wv = 2 * pi * fr;
col = sum(Lk, 1);                    % omega_y = 0 icin satirlar toplanir
HL = col(1) * exp(1j * wv) + col(2) + col(3) * exp(-1j * wv);
HL = real(HL);
Hbw = 1 ./ (1 + (D0n ./ max(fr, eps)) .^ (2 * nBW));
f5 = figure('Name', 'S2 - Frequency responses', 'Color', 'w', 'Position', [100 100 800 500]);
plot(fr, abs(HL), 'k--', fr, 1 - HL, 'b-', fr, k1 + k2 * Hbw, 'r-', 'LineWidth', 1.6);
grid on; xlabel('Normalized frequency (cycles/pixel), along u-axis'); ylabel('|H|');
legend({'Laplacian |\nabla^2|', 'Subtracting Laplacian 1 - H_{\nabla^2}', 'High-emphasis k_1 + k_2 H_{BW,HP}'}, ...
       'Location', 'northwest');
title('Q2 - Frequency responses (DC gain: Laplacian = 0, others = 1)');
saveFig(f5, fullfile(outDir, 'S2_fig4_frekans_cevaplari.png'));

%% [S2] Tablo
tbl2 = table(Image, Method, MeanGrad, GradRatio, LapVar, FlatStd, ClipPct);
fprintf('\n'); disp(tbl2);
fprintf(['MeanGrad: ortalama Sobel gradyan buyuklugu | GradRatio: orijinale orani\n' ...
         'LapVar: Laplacian varyansi (keskinlik) | FlatStd: en duz bolgede std (gurultu/doku yukselmesi)\n' ...
         'ClipPct: [0,1] disina tasan (kirpilan) piksel yuzdesi\n']);
writetable(tbl2, fullfile(outDir, 'S2_metrikler.csv'));

diary off;
fprintf('\nBitti. Ciktilar: %s\n', fullfile(pwd, outDir));

%% ================= Yardimci fonksiyonlar =================
function [rows, cols] = pickBlock(img, w, mode)
% Yerel ortalamasi en dusuk ('min') veya en yuksek ('max') olan w x w blogu bulur.
    [M, N] = size(img);
    mu = imfilter(img, ones(w) / w^2, 'replicate');
    half = floor(w / 2);
    valid = false(M, N);
    valid(half + 1:M - half, half + 1:N - half) = true;
    if strcmp(mode, 'min')
        mu(~valid) = Inf;  [~, id] = min(mu(:));
    else
        mu(~valid) = -Inf; [~, id] = max(mu(:));
    end
    [r, c] = ind2sub([M, N], id);
    rows = (r - half):(r - half + w - 1);
    cols = (c - half):(c - half + w - 1);
end

function saveFig(fh, fname)
% Koyu tema (MATLAB R2025a+) acikken bile figuru beyaz zemin + siyah yaziyla kaydeder.
    try theme(fh, 'light'); catch, end
    set(fh, 'Color', 'w');
    axs = findall(fh, 'Type', 'axes');
    for a = axs'
        set(a, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', ...
               'GridColor', [0.15 0.15 0.15], 'GridAlpha', 0.25);
        set([get(a, 'Title'), get(a, 'XLabel'), get(a, 'YLabel')], 'Color', 'k');
    end
    set(findall(fh, 'Type', 'legend'), 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.3 0.3 0.3]);
    try set(findall(fh, 'Type', 'subplottext'), 'Color', 'k'); catch, end   % sgtitle
    drawnow;
    try
        exportgraphics(fh, fname, 'Resolution', 200);
    catch
        set(fh, 'PaperPositionMode', 'auto');
        print(fh, fname, '-dpng', '-r200');
    end
end

function g = highEmphasis(f, D0n, n, k1, k2)
% Frekans uzayinda yuksek-vurgu: G = (k1 + k2 * H_BW_HP) F
% Kenar etkisini (wrap-around) azaltmak icin simetrik dolgu kullanilir.
    [M, N] = size(f);
    fp = padarray(f, [M N], 'symmetric', 'post');
    [P, Q] = size(fp);
    u = 0:P - 1; u(u > P / 2) = u(u > P / 2) - P;
    v = 0:Q - 1; v(v > Q / 2) = v(v > Q / 2) - Q;
    [V, U] = meshgrid(v / Q, u / P);          % normalize frekans (cycles/pixel)
    D = sqrt(U .^ 2 + V .^ 2);
    Hhp = 1 ./ (1 + (D0n ./ max(D, eps)) .^ (2 * n));
    H = k1 + k2 * Hhp;
    g = real(ifft2(H .* fft2(fp)));
    g = g(1:M, 1:N);
end

function [rows, cols] = pickFlat(img, w)
% Yerel standart sapmasi en dusuk (en homojen) blok.
    box = ones(w) / w^2;
    mu  = imfilter(img, box, 'replicate');
    mu2 = imfilter(img .^ 2, box, 'replicate');
    sd  = sqrt(max(mu2 - mu .^ 2, 0));
    [rows, cols] = pickBlock(sd, w, 'min');
end
