%% SIMULATION HOMEWORK - 2
%  Gürültü ekleme, uzamsal filtreleme (Median / Mean 3x3 / Mean X-1 / Wiener),
%  MSE-PSNR ve Fourier spektrumu analizi
clear; clc; close all;

% Çıktılar bu .m dosyasının bulunduğu klasörde "outputs" içine kaydedilir
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
outDir = fullfile(scriptDir, 'outputs');
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 1. Görüntüler - çalıştırınca pencere açılır, görselleri kendin seçersin
max_side = 512;   % uzun kenar bundan büyükse oran korunarak küçültülür
filt = {'*.jpg;*.jpeg;*.png;*.bmp;*.tif;*.tiff', 'Görüntü dosyaları'};

[f1, p1] = uigetfile(filt, '1) KESKİN KENARLI görüntüyü seç', scriptDir);
if isequal(f1, 0), error('Görüntü seçilmedi, işlem iptal edildi.'); end
[f2, p2] = uigetfile(filt, '2) YUMUŞAK GEÇİŞLİ görüntüyü seç', p1);
if isequal(f2, 0), error('Görüntü seçilmedi, işlem iptal edildi.'); end

img_strong = load_gray(fullfile(p1, f1), max_side);
img_smooth = load_gray(fullfile(p2, f2), max_side);
fprintf('Keskin kenarlı : %s (%dx%d)\n', f1, size(img_strong,1), size(img_strong,2));
fprintf('Yumuşak geçişli: %s (%dx%d)\n\n', f2, size(img_smooth,1), size(img_smooth,2));

images      = {img_strong, img_smooth};
image_names = {'Image 1 (Strong edges)', 'Image 2 (Smooth features)'};
image_tags  = {'Strong', 'Smooth'};

%% 2. Filtre maskeleri
h_mean_sq = ones(3) / 9;                       % 3x3 kare
h_mean_X1 = [1 0 1; 0 1 0; 1 0 1] / 5;         % X-1 (3x3 köşegen "X")

%% 3. Parametreler
sigma2   = 0.01;               % Gaussian varyansı
a_unif   = sqrt(3 * sigma2);   % Uniform [-a,a] -> varyans a^2/3 = sigma2 (adil karşılaştırma)
spk_var  = 0.04;               % Speckle varyansı
sp_dens  = 0.05;               % Salt & pepper yoğunluğu

noise_types  = {'Gaussian', 'Speckle', 'Uniform', 'Salt & Pepper'};
noise_tags   = {'Gaussian', 'Speckle', 'Uniform', 'SaltPepper'};
filter_names = {'Noisy', 'Median 3x3', 'Mean 3x3 Square', 'Mean X-1', 'Wiener 3x3'};
filter_vars  = {'Noisy', 'Median', 'MeanSquare', 'MeanX1', 'Wiener'};

nI = numel(images); nN = numel(noise_types); nF = numel(filter_names);
MSE  = zeros(nI, nN, nF);
PSNR = zeros(nI, nN, nF);
HF   = zeros(nI, nN, nF);      % yüksek frekans enerji oranı
HF_orig = zeros(nI, 1);
profiles = cell(nI, nN, nF);
prof_orig = cell(nI, 1);
rn_all    = cell(nI, 1);   % radyal frekans ekseni her görüntü için ayrı (boyutlar farklı olabilir)

%% 4. Ana döngü
for i = 1:nI
    I0 = images{i};

    F_orig  = log(1 + abs(fftshift(fft2(I0))));
    clim_F  = [0 max(F_orig(:))];              % tüm spektrumlar için ortak ölçek
    HF_orig(i) = hf_ratio(I0);
    [rn_all{i}, prof_orig{i}] = radial_profile(I0);

    rng(42);                                   % tekrarlanabilirlik
    N_gauss   = imnoise(I0, 'gaussian', 0, sigma2);
    N_speckle = imnoise(I0, 'speckle', spk_var);
    N_uniform = min(max(I0 + (2*a_unif*rand(size(I0)) - a_unif), 0), 1);
    N_sp      = imnoise(I0, 'salt & pepper', sp_dens);
    noisy_imgs = {N_gauss, N_speckle, N_uniform, N_sp};

    for n = 1:nN
        In = noisy_imgs{n};

        % --- Filtreleme (hepsinde simetrik kenar uzatma) ---
        I_med     = medfilt2(In, [3 3], 'symmetric');
        I_mean_sq = imfilter(In, h_mean_sq, 'symmetric');
        I_mean_x1 = imfilter(In, h_mean_X1, 'symmetric');
        P         = padarray(In, [1 1], 'symmetric');
        W         = wiener2(P, [3 3]);
        I_wiener  = W(2:end-1, 2:end-1);

        out = {In, I_med, I_mean_sq, I_mean_x1, I_wiener};

        % --- Görselleştirme: 1. sütun orijinal, sonra 5 görüntü ---
        fig = figure('Name', sprintf('%s - %s', image_tags{i}, noise_types{n}), ...
                     'Position', [40 60 1750 620]);

        subplot(2, 6, 1); imshow(I0);
        title('Original', 'FontSize', 9);
        subplot(2, 6, 7); imshow(F_orig, clim_F);
        title('Spectrum: Original', 'FontSize', 9);

        for f = 1:nF
            Ic = out{f};
            MSE(i,n,f)  = immse(Ic, I0);
            PSNR(i,n,f) = psnr(Ic, I0, 1.0);
            HF(i,n,f)   = hf_ratio(Ic);
            [~, profiles{i,n,f}] = radial_profile(Ic);

            subplot(2, 6, f+1); imshow(Ic);
            title(sprintf('%s\nMSE=%.5f | PSNR=%.2f dB', ...
                  filter_names{f}, MSE(i,n,f), PSNR(i,n,f)), 'FontSize', 9);

            subplot(2, 6, f+7);
            imshow(log(1 + abs(fftshift(fft2(Ic)))), clim_F);
            title(sprintf('Spectrum: %s', filter_names{f}), 'FontSize', 9);
        end
        sgtitle(sprintf('%s  |  Noise: %s', image_names{i}, noise_types{n}), ...
                'FontWeight', 'bold');
        save_fig(fig, fullfile(outDir, sprintf('%d%d_%s_%s.png', i, n, ...
                 image_tags{i}, noise_tags{n})));
    end
end

%% 5. Radyal ortalama güç spektrumu grafikleri
styles = {'-', '-', '--', '-.', ':'};
cols   = lines(nF);
for i = 1:nI
    fig = figure('Name', sprintf('Radial spectrum - %s', image_tags{i}), ...
                 'Position', [60 60 1300 850]);
    for n = 1:nN
        subplot(2, 2, n);
        semilogy(rn_all{i}, prof_orig{i}, 'k-', 'LineWidth', 2); hold on;
        for f = 1:nF
            semilogy(rn_all{i}, profiles{i,n,f}, styles{f}, 'Color', cols(f,:), 'LineWidth', 1.2);
        end
        hold off; grid on; xlim([0 1]);
        xlabel('Normalize radyal frekans (1 = Nyquist)');
        ylabel('Ortalama güç');
        title(noise_types{n});
        if n == 1, legend(['Original', filter_names], 'Location', 'southwest'); end
    end
    sgtitle(sprintf('Radyal ortalama güç spektrumu - %s', image_names{i}), 'FontWeight', 'bold');
    save_fig(fig, fullfile(outDir, sprintf('3%d_Radial_%s.png', i, image_tags{i})));
end

%% 6. Mean maskelerinin frekans tepkisi (3x3 kare vs X-1)
fig = figure('Name', 'Mask frequency responses', 'Position', [80 80 1200 450]);
[H1, fx, fy] = freqz2(h_mean_sq, [128 128]);
H2 = freqz2(h_mean_X1, [128 128]);
subplot(1, 3, 1); imagesc(fx, fy, abs(H1)); axis image; colorbar;
title('|H| Mean 3x3 Square'); xlabel('f_x'); ylabel('f_y');
subplot(1, 3, 2); imagesc(fx, fy, abs(H2)); axis image; colorbar;
title('|H| Mean X-1'); xlabel('f_x'); ylabel('f_y');
subplot(1, 3, 3);
c = 65;                                   % merkez indeks (128 nokta için)
plot(fx(c:end), abs(H1(c, c:end)), 'b-', fx(c:end), abs(H2(c, c:end)), 'r-', 'LineWidth', 1.5); hold on;
d = arrayfun(@(k) abs(H1(k,k)), c:128); d2 = arrayfun(@(k) abs(H2(k,k)), c:128);
plot(fx(c:end), d, 'b--', fx(c:end), d2, 'r--', 'LineWidth', 1.5); hold off; grid on;
legend('Square - yatay', 'X-1 - yatay', 'Square - köşegen', 'X-1 - köşegen', 'Location', 'best');
xlabel('Normalize frekans'); ylabel('|H|'); title('Kesitler');
sgtitle('Mean filtre maskelerinin frekans tepkisi', 'FontWeight', 'bold');
save_fig(fig, fullfile(outDir, '40_Mask_FrequencyResponse.png'));

%% 7. Tablolar
rowNames = {};
for i = 1:nI
    for n = 1:nN
        rowNames{end+1} = sprintf('%s | %s', image_tags{i}, noise_types{n}); %#ok<SAGROW>
    end
end
reshapeRows = @(A) reshape(permute(A, [2 1 3]), nI*nN, nF);

T_PSNR = array2table(reshapeRows(PSNR), 'VariableNames', filter_vars, 'RowNames', rowNames);
T_MSE  = array2table(reshapeRows(MSE),  'VariableNames', filter_vars, 'RowNames', rowNames);
T_HF   = array2table([kron(HF_orig, ones(nN,1)) reshapeRows(HF)], ...
         'VariableNames', ['Original', filter_vars], 'RowNames', rowNames);

format short g
disp('=========== PSNR (dB) ===========');                    disp(T_PSNR);
disp('=========== MSE ===========');                          disp(T_MSE);
disp('=========== Yüksek frekans enerji oranı (r > 0.5 Nyquist) ==========='); disp(T_HF);

% En iyi filtre (gürültülü hariç)
disp('=========== En yüksek PSNR veren filtre ===========');
P2 = reshapeRows(PSNR);
for k = 1:numel(rowNames)
    [best, idx] = max(P2(k, 2:end));
    fprintf('%-32s -> %-16s (%.2f dB)\n', rowNames{k}, filter_names{idx+1}, best);
end

writetable(T_PSNR, fullfile(outDir, 'PSNR.csv'), 'WriteRowNames', true);
writetable(T_MSE,  fullfile(outDir, 'MSE.csv'),  'WriteRowNames', true);
writetable(T_HF,   fullfile(outDir, 'HF_ratio.csv'), 'WriteRowNames', true);
fprintf('\nTüm çıktılar şu klasöre kaydedildi:\n  %s\n', outDir);

if ispc, winopen(outDir); end   % Windows'ta klasörü otomatik açar

%% ---------------- Yardımcı fonksiyonlar ----------------
function I = load_gray(fname, max_side)
    % Görüntüyü okur, gri seviyeye çevirir, [0,1] aralığına getirir
    if ~isfile(fname)
        error('Görüntü bulunamadı: %s\nDosyayı .m dosyasıyla aynı klasöre koy.', fname);
    end
    I = imread(fname);
    if size(I, 3) == 4, I = I(:, :, 1:3); end      % PNG alfa kanalı
    if size(I, 3) == 3, I = rgb2gray(I); end
    I = im2double(I);
    s = max(size(I));
    if s > max_side, I = imresize(I, max_side / s); end
    I = min(max(I, 0), 1);
end

function [rn, p] = radial_profile(I)
    % Radyal ortalama güç spektrumu (0 = DC, 1 = Nyquist)
    [M, N] = size(I);
    P = abs(fftshift(fft2(I))).^2 / (M*N);
    [x, y] = meshgrid(1:N, 1:M);
    r = round(hypot(x - (floor(N/2)+1), y - (floor(M/2)+1)));
    p = accumarray(r(:) + 1, P(:), [], @mean);
    rmax = floor(min(M, N) / 2);
    p  = p(1:rmax+1);
    rn = (0:rmax)' / rmax;
end

function h = hf_ratio(I)
    % Toplam (DC hariç) spektral enerjinin, Nyquist'in yarısından yüksek
    % frekanslardaki oranı
    [M, N] = size(I);
    P = abs(fftshift(fft2(I))).^2;
    [x, y] = meshgrid(1:N, 1:M);
    r = hypot(x - (floor(N/2)+1), y - (floor(M/2)+1)) / (min(M, N) / 2);
    h = sum(P(r > 0.5)) / sum(P(r > 0));
end

function save_fig(fig, fname)
    try
        exportgraphics(fig, fname, 'Resolution', 150);
    catch
        saveas(fig, fname);
    end
end