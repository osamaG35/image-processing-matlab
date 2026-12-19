%% SIMULATION HOMEWORK 4
%  Gri seviye dönüşüm, LoG/DoG, Canny, Hough dönüşümü,
%  Segmentasyon (Otsu, bölge büyütme, aktif kontur), imopen/imclose, regionprops
%
%  Gereken: Image Processing Toolbox (R2019b veya sonrası önerilir)
%  Çıktılar: ./outputs klasörüne (figürler .png, konsol logu .txt,
%            regionprops tabloları .csv)

clear; clc; close all;

%% ===================== 0) AYARLAR =====================
sigmas      = [1 2 4 8];     % LoG / DoG ölçekleri
k_dog       = 1.6;           % DoG ölçek oranı (sigma2 = k*sigma1)
nPeaks      = 15;            % Hough: aranacak tepe sayısı
peakFrac    = 0.30;          % Hough: tepe eşiği = peakFrac * max(H)
fillGap     = 20;            % Hough: çizgi parçaları arası birleştirme boşluğu (piksel)
rg_tol      = 0.08;          % Bölge büyütme: |I - bölge ortalaması| toleransı ([0,1] ölçeğinde)
interactiveSeed = false;     % true -> tohum noktasını fareyle seç
ac_step     = 50;            % Aktif kontur: her adımda çalıştırılan iterasyon
ac_maxIter  = 2000;          % Aktif kontur: üst sınır
ac_tol      = 5e-4;          % Aktif kontur: adımda değişen piksel oranı bunun altına inince yakınsadı say
ac_grid     = 32;            % Aktif kontur başlangıcı: daire ızgarası aralığı (piksel)
ac_rad      = 8;             % Aktif kontur başlangıcı: daire yarıçapı (piksel)
se_radius   = 5;             % Morfolojik yapı elemanı: disk yarıçapı
maxSide     = 512;           % Görüntünün en uzun kenarı bu değere indirilir
nShow       = 8;             % regionprops: çizimde ve tabloda gösterilecek en büyük nesne sayısı

outDir = fullfile(pwd, 'outputs');
if ~exist(outDir, 'dir'), mkdir(outDir); end
logFile = fullfile(outDir, 'hw4_console_log.txt');
diary off;
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);

%% ===================== GÖRÜNTÜ SEÇİMİ =====================
[fn, fp] = uigetfile({'*.jpg;*.jpeg;*.png;*.bmp;*.tif;*.tiff', 'Görüntü dosyaları'}, ...
                     'RGB renkli bir görüntü seçin');
if isequal(fn, 0)
    warning('Dosya seçilmedi; MATLAB örnek görüntüsü peppers.png kullanılıyor.');
    fn  = 'peppers.png';
    rgb = imread(fn);
else
    rgb = imread(fullfile(fp, fn));
end
if size(rgb, 3) == 4, rgb = rgb(:, :, 1:3); end          % PNG alfa kanalı
if size(rgb, 3) ~= 3
    error('Seçilen görüntü RGB değil (kanal sayısı = %d).', size(rgb, 3));
end
rgb = im2uint8(rgb);
if max(size(rgb, 1), size(rgb, 2)) > maxSide
    rgb = imresize(rgb, maxSide / max(size(rgb, 1), size(rgb, 2)));
end
[nr, nc, ~] = size(rgb);

fprintf('=====================================================\n');
fprintf(' SIMULATION HOMEWORK 4\n');
fprintf(' Görüntü : %s\n', fn);
fprintf(' Boyut   : %d x %d x 3 (işlenen)\n', nr, nc);
fprintf('=====================================================\n\n');

%% ===================== (a) GRİ SEVİYEYE DÖNÜŞÜM =====================
G  = rgb2gray(rgb);                 % uint8
I  = im2double(G);                  % [0,1]

% rgb2gray ağırlıklarının doğrulanması: 0.2989 R + 0.5870 G + 0.1140 B
Rd = double(rgb(:,:,1)); Gd = double(rgb(:,:,2)); Bd = double(rgb(:,:,3));
manual = 0.2989*Rd + 0.5870*Gd + 0.1140*Bd;
fprintf('(a) rgb2gray\n');
fprintf('    Ağırlıklar: Y = 0.2989 R + 0.5870 G + 0.1140 B\n');
fprintf('    Elle hesap ile rgb2gray arasındaki maks. fark: %.3f gri seviye\n', ...
        max(abs(manual(:) - double(G(:)))));
fprintf('    Kanal ortalamaları: R=%.1f  G=%.1f  B=%.1f  ->  Gri=%.1f\n', ...
        mean(Rd(:)), mean(Gd(:)), mean(Bd(:)), mean(double(G(:))));
fprintf('    Gri seviye: min=%d  max=%d  std=%.1f\n\n', min(G(:)), max(G(:)), std(double(G(:))));

f = new_fig('a_rgb2gray', [50 50 1300 420]);
subplot(1,3,1); imshow(rgb); title('Orijinal RGB');
subplot(1,3,2); imshow(G);   title('Gri seviye (rgb2gray)');
subplot(1,3,3); imhist(G); title('Gri seviye histogramı'); xlabel('Gri seviye'); ylabel('Piksel sayısı');
sgtitle('(a) RGB \rightarrow gri seviye dönüşümü');
save_fig(f, outDir, 'a_rgb2gray');

%% ===================== (b) LoG ve DoG, ÇOK ÖLÇEKLİ =====================
nS = numel(sigmas);
LoG_R = cell(1, nS);  DoG_R = cell(1, nS);
LoG_E = cell(1, nS);  DoG_E = cell(1, nS);
hLoG_all = cell(1, nS); hDoG_all = cell(1, nS);
stats_b = zeros(nS, 7);

for i = 1:nS
    s  = sigmas(i);
    sz = 2*ceil(3*k_dog*s) + 1;                         % iki çekirdek için ortak boyut
    hLoG = fspecial('log', sz, s);                      % Laplacian of Gaussian
    hDoG = fspecial('gaussian', sz, k_dog*s) - fspecial('gaussian', sz, s);   % G(kσ) - G(σ)
    hLoG_all{i} = hLoG;  hDoG_all{i} = hDoG;

    % Ölçek-normalize LoG (σ² ∇²G) ve (k-1)'e bölünmüş DoG: teoride ikisi yaklaşık eşittir
    LoG_R{i} = s^2 * imfilter(I, hLoG, 'replicate');
    DoG_R{i} = imfilter(I, hDoG, 'replicate') / (k_dog - 1);

    % Sıfır geçişleri (kenarlar)
    % edge() otomatik eşiği yanıtın ortalama genliğine bağlıdır; ancak sıfır geçişindeki
    % komşu piksel farkı ~1/σ ile küçülür. Büyük σ'da kenarların kaybolmaması için
    % eşik σ ile ölçeklenir: T(σ) = T_oto(σ) / σ   (σ = 1'de otomatik eşikle aynı)
    [~, tL0] = edge(I, 'log', [], s);
    [~, tD0] = edge(I, 'zerocross', [], hDoG);
    thL = tL0 / s;   thD = tD0 / s;
    LoG_E{i} = edge(I, 'log', thL, s);
    DoG_E{i} = edge(I, 'zerocross', thD, hDoG);

    c = corr2(LoG_R{i}, DoG_R{i});
    stats_b(i, :) = [s, sz, c, nnz(LoG_E{i}), nnz(DoG_E{i}), thL, thD];
end

fprintf('(b) LoG ve DoG (k = %.2f)\n', k_dog);
fprintf('    %-6s %-8s %-14s %-12s %-12s %-10s %-10s\n', 'sigma', 'çekirdek', 'corr(LoG,DoG)', ...
        'LoG kenar px', 'DoG kenar px', 'LoG eşik', 'DoG eşik');
for i = 1:nS
    fprintf('    %-6g %-8s %-14.4f %-12d %-12d %-10.4f %-10.4f\n', stats_b(i,1), ...
            sprintf('%dx%d', stats_b(i,2), stats_b(i,2)), stats_b(i,3), stats_b(i,4), ...
            stats_b(i,5), stats_b(i,6), stats_b(i,7));
end
fprintf('    Not: Yanıtlar ölçek-normalize edildi (LoG*σ², DoG/(k-1)).\n');
fprintf('    Not: Sıfır geçiş eşiği T(σ) = T_oto(σ)/σ (tabloda kullanılan eşikler).\n\n');

cmap = bwr(256);
f = new_fig('b1_LoG', [50 50 1500 700]);
for i = 1:nS
    m = robust_max(LoG_R{i}, 0.995);
    subplot(2, nS, i);      imshow(LoG_R{i}, [-m m]); colormap(gca, cmap);
    title(sprintf('\\sigma^2 LoG, \\sigma = %g', sigmas(i)));
    subplot(2, nS, nS + i); imshow(LoG_E{i});
    title(sprintf('LoG sıfır geçişleri, \\sigma = %g (%d px)', sigmas(i), nnz(LoG_E{i})));
end
sgtitle('(b) Laplacian of Gaussian: yanıt (mavi < 0 < kırmızı) ve sıfır geçişleri');
save_fig(f, outDir, 'b1_LoG');

f = new_fig('b2_DoG', [50 50 1500 700]);
for i = 1:nS
    m = robust_max(DoG_R{i}, 0.995);
    subplot(2, nS, i);      imshow(DoG_R{i}, [-m m]); colormap(gca, cmap);
    title(sprintf('DoG/(k-1), \\sigma = %g', sigmas(i)));
    subplot(2, nS, nS + i); imshow(DoG_E{i});
    title(sprintf('DoG sıfır geçişleri, \\sigma = %g (%d px)', sigmas(i), nnz(DoG_E{i})));
end
sgtitle(sprintf('(b) Difference of Gaussians (k = %.1f): yanıt ve sıfır geçişleri', k_dog));
save_fig(f, outDir, 'b2_DoG');

% Çekirdek profilleri ve görüntü satırı üzerindeki yanıt profilleri
iRef = min(2, nS);                       % σ = 2 civarı referans ölçek
sRef = sigmas(iRef);
hL = sRef^2 * hLoG_all{iRef};  hD = hDoG_all{iRef} / (k_dog - 1);
cRow = ceil(size(hL, 1) / 2);
xk = (1:size(hL, 2)) - cRow;
row = round(nr / 2);

f = new_fig('b3_LoG_vs_DoG', [50 50 1400 750]);
subplot(2,2,1);
plot(xk, hL(cRow, :), 'b-', 'LineWidth', 1.8); hold on;
plot(xk, hD(cRow, :), 'r--', 'LineWidth', 1.8); grid on;
legend('\sigma^2 LoG', 'DoG/(k-1)', 'Location', 'southeast');
title(sprintf('Çekirdek kesitleri (\\sigma = %g)', sRef)); xlabel('piksel');

subplot(2,2,2);
for i = 1:nS
    hh = sigmas(i)^2 * hLoG_all{i};
    cc = ceil(size(hh,1)/2);
    plot((1:size(hh,2)) - cc, hh(cc,:), 'LineWidth', 1.5); hold on;
end
grid on; legend(arrayfun(@(s) sprintf('\\sigma = %g', s), sigmas, 'UniformOutput', false));
title('Ölçek-normalize LoG çekirdekleri'); xlabel('piksel');

subplot(2,2,3); imshow(G); hold on; plot([1 nc], [row row], 'y-', 'LineWidth', 1.5);
title(sprintf('Profil satırı: %d', row));

subplot(2,2,4);
yyaxis left;  plot(I(row, :), 'k-', 'LineWidth', 1); ylabel('Gri seviye');
yyaxis right; plot(LoG_R{iRef}(row, :), 'b-', 'LineWidth', 1.2); hold on;
plot(DoG_R{iRef}(row, :), 'r--', 'LineWidth', 1.2); ylabel('Yanıt');
grid on; legend('I', '\sigma^2 LoG', 'DoG/(k-1)', 'Location', 'best');
title(sprintf('Satır profili ve yanıtlar (\\sigma = %g)', sRef)); xlabel('sütun');
sgtitle('(b) LoG ve DoG karşılaştırması');
save_fig(f, outDir, 'b3_LoG_vs_DoG');

%% ===================== (c) CANNY =====================
[E_def, th_def] = edge(I, 'canny');                    % varsayılan σ = sqrt(2), otomatik eşikler
[E_s1,  th_s1]  = edge(I, 'canny', [], 1);
[E_s3,  th_s3]  = edge(I, 'canny', [], 3);
th_hi           = min([th_def(1)*2, th_def(2)*2], 0.99);
[E_hi,  ~]      = edge(I, 'canny', th_hi);
canny_set   = {E_def, E_s1, E_s3, E_hi};
canny_names = {sprintf('Varsayılan (\\sigma=\\surd2), T=[%.3f %.3f]', th_def), ...
               sprintf('\\sigma = 1, T=[%.3f %.3f]', th_s1), ...
               sprintf('\\sigma = 3, T=[%.3f %.3f]', th_s3), ...
               sprintf('Yüksek eşik (\\sigma=\\surd2), T=[%.3f %.3f]', th_hi)};
canny_txt   = {'Varsayılan (sigma=sqrt2)', 'sigma = 1', 'sigma = 3', 'Yüksek eşik (2x)'};
canny_th    = {th_def, th_s1, th_s3, th_hi};

fprintf('(c) Canny\n');
fprintf('    %-26s %-18s %-12s %-14s\n', 'Ayar', 'Eşikler [düşük yüksek]', 'Kenar px', 'Kenar parçası');
for j = 1:4
    cc = bwconncomp(canny_set{j}, 8);
    fprintf('    %-26s [%.3f %.3f]        %-12d %-14d\n', canny_txt{j}, canny_th{j}, ...
            nnz(canny_set{j}), cc.NumObjects);
end
fprintf('    Karşılaştırma: LoG (σ=%g) kenar px = %d,  Canny varsayılan kenar px = %d\n\n', ...
        sigmas(iRef), nnz(LoG_E{iRef}), nnz(E_def));

f = new_fig('c_Canny', [50 50 1300 800]);
for j = 1:4
    subplot(2,2,j); imshow(canny_set{j}); title(canny_names{j});
end
sgtitle('(c) Canny kenar tespiti');
save_fig(f, outDir, 'c_Canny');

f = new_fig('c_Canny_vs_LoG', [50 50 1300 450]);
subplot(1,3,1); imshow(LoG_E{iRef});  title(sprintf('LoG, \\sigma = %g', sigmas(iRef)));
subplot(1,3,2); imshow(E_def);        title('Canny, varsayılan');
subplot(1,3,3); imshow(imfuse(LoG_E{iRef}, E_def, 'falsecolor', 'ColorChannels', [1 2 0]));
title('Kırmızı: yalnız LoG, Yeşil: yalnız Canny, Sarı: ortak');
sgtitle('(c) Canny ve LoG kenarlarının karşılaştırılması');
save_fig(f, outDir, 'c_Canny_vs_LoG');

%% ===================== (d) HOUGH DÖNÜŞÜMÜ =====================
BWh = E_def;
[H, T, R] = hough(BWh, 'RhoResolution', 1, 'Theta', -90:0.5:89.5);
P = houghpeaks(H, nPeaks, 'Threshold', ceil(peakFrac * max(H(:))));
minLen = max(20, round(0.08 * min(nr, nc)));
if isempty(P)
    lines = struct('point1', {}, 'point2', {}, 'theta', {}, 'rho', {});
else
    lines = houghlines(BWh, T, R, P, 'FillGap', fillGap, 'MinLength', minLen);
end

fprintf('(d) Hough dönüşümü (Canny varsayılan kenar haritası üzerinde)\n');
fprintf('    Akümülatör boyutu: %d (rho) x %d (theta),  rho aralığı: [%.0f, %.0f]\n', ...
        size(H,1), size(H,2), R(1), R(end));
fprintf('    Maks. oy: %d,  tepe eşiği: %d,  bulunan tepe: %d\n', max(H(:)), ...
        ceil(peakFrac*max(H(:))), size(P,1));
fprintf('    houghlines: FillGap=%d, MinLength=%d  ->  %d çizgi parçası\n', fillGap, minLen, numel(lines));
if ~isempty(P)
    fprintf('    %-4s %-10s %-10s %-8s\n', '#', 'theta(°)', 'rho(px)', 'oy');
    for k = 1:size(P,1)
        fprintf('    %-4d %-10.1f %-10.0f %-8d\n', k, T(P(k,2)), R(P(k,1)), H(P(k,1), P(k,2)));
    end
end
lenL = zeros(1, numel(lines)); thL_ = zeros(1, numel(lines));
for k = 1:numel(lines)
    lenL(k) = norm(lines(k).point1 - lines(k).point2);
    thL_(k) = lines(k).theta;
end
if ~isempty(lines)
    [~, kMax] = max(lenL);
    fprintf('    En uzun çizgi: %.1f px (theta = %.1f°, rho = %.0f)\n', lenL(kMax), ...
            lines(kMax).theta, lines(kMax).rho);
    nHor = sum(abs(abs(thL_) - 90) <= 10);
    nVer = sum(abs(thL_) <= 10);
    fprintf('    Yönelim: ~yatay (|theta|≈90°) = %d,  ~dikey (theta≈0°) = %d,  eğik = %d\n', ...
            nHor, nVer, numel(lines) - nHor - nVer);
end
fprintf('\n');

f = new_fig('d_Hough', [50 50 1500 800]);
subplot(2,2,[1 2]);
imshow(imadjust(rescale(H)), 'XData', T, 'YData', R, 'InitialMagnification', 'fit');
axis on; axis normal; colormap(gca, hot); colorbar; hold on;
xlabel('\theta (derece)'); ylabel('\rho (piksel)');
if ~isempty(P), plot(T(P(:,2)), R(P(:,1)), 's', 'Color', 'c', 'MarkerSize', 10, 'LineWidth', 1.5); end
title(sprintf('Hough akümülatörü (cyan kareler: %d tepe)', size(P,1)));

subplot(2,2,3); imshow(BWh); title('Girdi: Canny kenar haritası');

subplot(2,2,4); imshow(rgb); hold on;
for k = 1:numel(lines)
    xy = [lines(k).point1; lines(k).point2];
    plot(xy(:,1), xy(:,2), 'LineWidth', 2, 'Color', 'g');
    plot(xy(1,1), xy(1,2), 'x', 'LineWidth', 2, 'Color', 'y');
    plot(xy(2,1), xy(2,2), 'x', 'LineWidth', 2, 'Color', 'r');
end
if ~isempty(lines)
    xy = [lines(kMax).point1; lines(kMax).point2];
    plot(xy(:,1), xy(:,2), 'LineWidth', 3, 'Color', 'm');
end
title(sprintf('Tespit edilen %d çizgi parçası (macenta: en uzun)', numel(lines)));
sgtitle('(d) Hough dönüşümü ile doğru tespiti');
save_fig(f, outDir, 'd_Hough');

%% ===================== (e) SEGMENTASYON =====================
% --- (e1) Otsu eşikleme ---
[level, EM] = graythresh(I);
BW_otsu = imbinarize(I, level);
fgDark = false;
if mean(BW_otsu(:)) > 0.5           % ön plan = azınlık sınıfı kabul edilir
    BW_otsu = ~BW_otsu; fgDark = true;
end

% --- (e2) Bölge büyütme ---
Is = imgaussfilt(I, 1);              % gürültüye karşı hafif yumuşatma
if interactiveSeed
    fs = new_fig('tohum_sec', [100 100 700 600]); imshow(rgb);
    title('Bölge büyütme için tohum noktasına tıklayın');
    [xs, ys] = ginput(1); close(fs);
    seed = [round(ys), round(xs)];
else
    % Otsu'nun en büyük ön plan nesnesinin "en iç" noktası (kenara en uzak piksel)
    big = bwareafilt(BW_otsu, 1);
    Dm  = bwdist(~big);
    [~, idx] = max(Dm(:));
    [sr, sc] = ind2sub(size(I), idx);
    seed = [sr, sc];
end
seed = min(max(seed, [1 1]), [nr nc]);
[BW_rg, rgIter, rgMean] = region_grow(Is, seed, rg_tol);

% --- (e3) Aktif kontur (Chan-Vese) ---
% Başlangıç: görüntüye yayılmış küçük daireler (Chan-Vese'nin klasik başlatması; tek büyük
% dikdörtgene göre çok daha hızlı yakınsar). Kontur, adım başına değişen piksel oranı
% ac_tol altına inene kadar ac_step'lik adımlarla evrilir.
[Xg, Yg] = meshgrid(1:nc, 1:nr);
h2 = ac_grid / 2;
mask0 = (mod(Xg, ac_grid) - h2).^2 + (mod(Yg, ac_grid) - h2).^2 <= ac_rad^2;
BW_ac = mask0; ac_iter = 0; ac_conv = false; ac_hist = [];
while ac_iter < ac_maxIter
    BW_new = activecontour(I, BW_ac, ac_step, 'Chan-Vese');
    chg = nnz(xor(BW_new, BW_ac)) / numel(BW_ac);
    ac_hist(end+1) = chg; %#ok<SAGROW>
    BW_ac = BW_new;  ac_iter = ac_iter + ac_step;
    if chg < ac_tol, ac_conv = true; break; end
end
if dice_coef(~BW_ac, BW_otsu) > dice_coef(BW_ac, BW_otsu)   % polariteyi Otsu ile hizala
    BW_ac = ~BW_ac;
end

segs  = {BW_otsu, BW_rg, BW_ac};
sname = {'Otsu (graythresh)', 'Bölge büyütme', 'Aktif kontur (Chan-Vese)'};
stag  = {'Otsu', 'RegionGrowing', 'ActiveContour'};

fprintf('(e) Segmentasyon\n');
fprintf('    Otsu eşiği: %.4f  (= %d / 255),  ayrışabilirlik ölçütü EM = %.4f\n', ...
        level, round(level*255), EM);
if fgDark, fprintf('    Ön plan: eşiğin ALTINDAKİ (koyu) pikseller (azınlık sınıfı)\n');
else,      fprintf('    Ön plan: eşiğin ÜSTÜNDEKİ (açık) pikseller (azınlık sınıfı)\n'); end
fprintf('    Bölge büyütme: tohum (satır,sütun) = (%d,%d), tohum gri = %.3f, tolerans = %.3f\n', ...
        seed(1), seed(2), Is(seed(1), seed(2)), rg_tol);
fprintf('                   %d iterasyon, son bölge ortalaması = %.3f\n', rgIter, rgMean);
fprintf('    Aktif kontur: Chan-Vese, başlangıç = %d px aralıklı, r = %d px daire ızgarası\n', ac_grid, ac_rad);
if ac_conv
    fprintf('                  %d iterasyonda yakınsadı (son adımda değişen piksel oranı = %.5f)\n', ...
            ac_iter, ac_hist(end));
else
    fprintf('                  %d iterasyonda YAKINSAMADI (son adımda değişen piksel oranı = %.5f)\n', ...
            ac_iter, ac_hist(end));
end
fprintf('                  Adım başına değişen piksel oranları: %s\n', sprintf('%.4f ', ac_hist));
fprintf('    %-26s %-12s %-12s %-10s %-10s\n', 'Yöntem', 'Ön plan %', 'Nesne sayısı', 'Delik', 'Dice(Otsu)');
for j = 1:3
    cc = bwconncomp(segs{j}, 8);
    nh = cc.NumObjects - bweuler(segs{j}, 8);
    fprintf('    %-26s %-12.2f %-12d %-10d %-10.3f\n', sname{j}, 100*mean(segs{j}(:)), ...
            cc.NumObjects, nh, dice_coef(segs{j}, BW_otsu));
end
fprintf('    Dice(Bölge büyütme, Aktif kontur) = %.3f\n\n', dice_coef(BW_rg, BW_ac));

f = new_fig('e1_segmentation', [50 50 1500 800]);
subplot(2,3,1); imshow(BW_otsu); title(sprintf('Otsu maskesi (T = %.3f)', level));
subplot(2,3,2); imshow(BW_rg);   title(sprintf('Bölge büyütme maskesi (tol = %.2f)', rg_tol));
subplot(2,3,3); imshow(BW_ac);   title(sprintf('Aktif kontur maskesi (%d iter.)', ac_iter));
subplot(2,3,4); imshow(labeloverlay(rgb, BW_otsu, 'Colormap', [1 0 0], 'Transparency', 0.55));
title('Otsu: kaplama');
subplot(2,3,5); imshow(labeloverlay(rgb, BW_rg, 'Colormap', [0 1 0], 'Transparency', 0.55)); hold on;
plot(seed(2), seed(1), 'y+', 'MarkerSize', 16, 'LineWidth', 2.5);
title('Bölge büyütme: kaplama (sarı +: tohum)');
subplot(2,3,6); imshow(rgb); hold on;
visboundaries(mask0, 'Color', 'y', 'LineWidth', 0.5);
visboundaries(BW_ac, 'Color', 'r', 'LineWidth', 1.2);
title('Aktif kontur: başlangıç (sarı), son (kırmızı)');
sgtitle('(e) Segmentasyon sonuçları');
save_fig(f, outDir, 'e1_segmentation');

%% ===================== (e) MORFOLOJİ: imopen / imclose =====================
se = strel('disk', se_radius);
OPEN = cell(1,3); CLOSE = cell(1,3); CLEAN = cell(1,3);

fprintf('(e) Morfolojik işlemler (yapı elemanı: disk, r = %d)\n', se_radius);
fprintf('    %-26s %-9s %-12s %-12s %-8s %-12s %-12s\n', 'Yöntem / işlem', 'Ön plan%', ...
        'Nesne sayısı', 'Delik sayısı', 'Çevre', 'Silinen px', 'Eklenen px');
for j = 1:3
    M = segs{j};
    OPEN{j}  = imopen(M, se);
    CLOSE{j} = imclose(M, se);
    CLEAN{j} = imclose(imopen(M, se), se);    % regionprops için temizlenmiş maske
    variants = {M, OPEN{j}, CLOSE{j}, CLEAN{j}};
    vnames   = {'orijinal', 'imopen', 'imclose', 'open+close'};
    fprintf('    %s\n', sname{j});
    for v = 1:4
        V  = variants{v};
        cc = bwconncomp(V, 8);
        nh = cc.NumObjects - bweuler(V, 8);
        pr = sum(bwperim(V, 8), 'all');
        fprintf('      %-24s %-9.2f %-12d %-12d %-8d %-12d %-12d\n', vnames{v}, 100*mean(V(:)), ...
                cc.NumObjects, nh, pr, nnz(M & ~V), nnz(V & ~M));
    end
end
fprintf('\n');

f = new_fig('e2_open_close', [30 30 1500 950]);
for j = 1:3
    M = segs{j};
    subplot(3,3,3*(j-1)+1); imshow(M); title(sprintf('%s: maske', sname{j}));
    subplot(3,3,3*(j-1)+2); imshow(diff_rgb(M, OPEN{j}));
    title(sprintf('imopen (kırmızı: silinen %d px)', nnz(M & ~OPEN{j})));
    subplot(3,3,3*(j-1)+3); imshow(diff_rgb(M, CLOSE{j}));
    title(sprintf('imclose (yeşil: eklenen %d px)', nnz(CLOSE{j} & ~M)));
end
sgtitle(sprintf('(e) Açma ve kapama, yapı elemanı: disk r = %d (beyaz: korunan ön plan)', se_radius));
save_fig(f, outDir, 'e2_open_close');

%% ===================== (e) regionprops =====================
props = {'Area', 'Centroid', 'BoundingBox', 'MajorAxisLength', 'MinorAxisLength', ...
         'Eccentricity', 'Orientation', 'Perimeter', 'EquivDiameter', 'Solidity', ...
         'Extent', 'ConvexArea', 'EulerNumber', 'MeanIntensity', 'MinIntensity', 'MaxIntensity'};

fprintf('(e) regionprops (open+close ile temizlenmiş maskeler üzerinde)\n');
f = new_fig('e3_regionprops', [30 30 1600 600]);
for j = 1:3
    Tb = regionprops('table', CLEAN{j}, I, props);
    if height(Tb) > 0
        Tb.Circularity = 4*pi*Tb.Area ./ max(Tb.Perimeter, eps).^2;
        Tb.AspectRatio = Tb.MajorAxisLength ./ max(Tb.MinorAxisLength, eps);
        Tb = sortrows(Tb, 'Area', 'descend');
    end
    try
        writetable(splitvars(Tb), fullfile(outDir, sprintf('e3_regionprops_%s.csv', stag{j})));
    catch
        writetable(Tb, fullfile(outDir, sprintf('e3_regionprops_%s.csv', stag{j})));
    end

    nObj = height(Tb);
    ccRaw = bwconncomp(segs{j}, 8);
    fprintf('    --- %s: %d nesne (orijinal maskede %d) ---\n', sname{j}, nObj, ccRaw.NumObjects);
    if nObj > 0
        A = Tb.Area;
        fprintf('    Alan: toplam=%d, en büyük=%d, medyan=%.0f, en büyük nesnenin payı=%%%.1f\n', ...
                sum(A), A(1), median(A), 100*A(1)/sum(A));
        fprintf('    %-3s %-7s %-14s %-7s %-7s %-6s %-7s %-7s %-6s %-6s %-6s %-6s %-6s\n', '#', 'Alan', ...
                'Merkez(x,y)', 'BüyükE', 'KüçükE', 'Eks.', 'Yön(°)', 'Çevre', 'Doluluk', 'Extent', ...
                'Daire', 'Euler', 'OrtGri');
        for q = 1:min(nShow, nObj)
            fprintf('    %-3d %-7d (%5.0f,%5.0f)  %-7.1f %-7.1f %-6.3f %-7.1f %-7.1f %-6.3f  %-6.3f %-6.3f %-6d %-6.3f\n', ...
                q, Tb.Area(q), Tb.Centroid(q,1), Tb.Centroid(q,2), Tb.MajorAxisLength(q), ...
                Tb.MinorAxisLength(q), Tb.Eccentricity(q), Tb.Orientation(q), Tb.Perimeter(q), ...
                Tb.Solidity(q), Tb.Extent(q), Tb.Circularity(q), Tb.EulerNumber(q), Tb.MeanIntensity(q));
        end
    end
    fprintf('\n');

    subplot(1,3,j); imshow(labeloverlay(rgb, bwlabel(CLEAN{j}, 8), 'Transparency', 0.6)); hold on;
    for q = 1:min(nShow, nObj)
        bb = Tb.BoundingBox(q, :);
        rectangle('Position', bb, 'EdgeColor', 'y', 'LineWidth', 1.2);
        cx = Tb.Centroid(q,1); cy = Tb.Centroid(q,2);
        th = deg2rad(Tb.Orientation(q)); L = Tb.MajorAxisLength(q)/2;
        plot([cx - L*cos(th), cx + L*cos(th)], [cy + L*sin(th), cy - L*sin(th)], 'c-', 'LineWidth', 1.5);
        plot(cx, cy, 'r+', 'MarkerSize', 10, 'LineWidth', 2);
        text(bb(1) + 2, bb(2) + 10, num2str(q), 'Color', 'w', 'FontWeight', 'bold', ...
             'BackgroundColor', 'k', 'Margin', 1);
    end
    title(sprintf('%s: %d nesne', sname{j}, nObj));
end
sgtitle(sprintf(['(e) regionprops: en büyük %d nesne (sarı: BoundingBox, kırmızı +: Centroid, ' ...
                 'cyan: büyük eksen / Orientation)'], nShow));
save_fig(f, outDir, 'e3_regionprops');

fprintf('Tüm çıktılar şu klasöre kaydedildi:\n  %s\n', outDir);
diary off;
if ispc, winopen(outDir); end

%% ===================== YARDIMCI FONKSİYONLAR =====================
function f = new_fig(name, pos)
    f = figure('Name', name, 'NumberTitle', 'off', 'Color', 'w', 'Position', pos);
    try, theme(f, 'light'); catch, end          % R2025a+ koyu temayı devre dışı bırakır
end

function save_fig(f, outDir, name)
    drawnow;
    fn = fullfile(outDir, [name '.png']);
    try
        exportgraphics(f, fn, 'Resolution', 150, 'BackgroundColor', 'white');
    catch
        set(f, 'InvertHardcopy', 'off');
        saveas(f, fn);
    end
end

function m = robust_max(x, p)
    % |x| değerlerinin p-yüzdelik değeri (aykırı değerlerden etkilenmeyen gösterim sınırı)
    v = sort(abs(x(:)));
    m = v(max(1, round(p * numel(v))));
    if m <= 0, m = max(v) + eps; end
end

function c = bwr(n)
    % Mavi - beyaz - kırmızı ıraksak renk haritası
    h = floor(n/2);
    up = linspace(0, 1, h)';
    c = [ [up; ones(n-h,1)], [up; flipud(linspace(0,1,n-h)')], [ones(h,1); flipud(linspace(0,1,n-h)')] ];
end

function [mask, nIter, regMean] = region_grow(I, seed, tol)
    % Tohumdan başlayıp 8-komşuluk ile büyüyen bölge.
    % Komşu piksel, |I - mevcut bölge ortalaması| <= tol ise bölgeye katılır.
    mask = false(size(I));
    mask(seed(1), seed(2)) = true;
    regMean = I(seed(1), seed(2));
    se = true(3);
    nIter = 0;
    while true
        nIter = nIter + 1;
        border = imdilate(mask, se) & ~mask;
        add = border & (abs(I - regMean) <= tol);
        if ~any(add(:)), break; end
        mask = mask | add;
        regMean = mean(I(mask));
        if nIter > 1e5, break; end
    end
end

function d = dice_coef(A, B)
    d = 2 * nnz(A & B) / max(nnz(A) + nnz(B), 1);
end

function out = diff_rgb(M, V)
    % Beyaz: her ikisinde ön plan, kırmızı: M'de var V'de yok (silinen), yeşil: V'de var M'de yok (eklenen)
    keep = M & V; removed = M & ~V; added = V & ~M;
    r = double(keep | removed); g = double(keep | added); b = double(keep);
    out = cat(3, r, g, b);
end
