%% SIMULATION HOMEWORK 5
%  Bulanıklaştırma (Gauss PSF), gürültü, MTF ve gürültü PSD'si,
%  Wiener ve kör (blind) dekonvolüsyon ile onarım
%
%  Gereken: Image Processing Toolbox
%  Çıktılar: ./outputs klasörüne (figürler .png, konsol logu .txt)

clear; clc; close all;

%% ===================== 0) AYARLAR =====================
sigma_b    = 2;                       % Gauss PSF standart sapması (piksel)
hsize      = 2*ceil(3*sigma_b) + 1;   % PSF boyutu (±3σ)  -> 13x13
var_n      = 0.001;                   % Gauss gürültü varyansı (imnoise, [0,1] ölçeğinde)
blindIter  = 20;                      % Kör dekonvolüsyon iterasyon sayısı (figürlerde)
blindSweep = [5 10 20 40 80];         % Kör dekonvolüsyon iterasyon taraması
cIterSweep = [10 20 40 80];           % Kısıtlı kör dekonv.: iterasyon taraması
cDampFac   = [3 10 30];               % Kısıtlı kör dekonv.: DAMPAR = faktör * sigma_n
nsrSweep   = [0.01 0.1 1 10 100];     % Wiener NSR taraması (gerçek NSR'nin katları)
maxSide    = 512;                     % Kullanıcı görüntüsü bu boyuta indirilir
nBins      = 64;                      % Radyal ortalama için frekans bölmesi
rng(0);                               % Tekrarlanabilir gürültü

outDir = fullfile(pwd, 'outputs');
if ~exist(outDir, 'dir'), mkdir(outDir); end
logFile = fullfile(outDir, 'hw5_console_log.txt');
diary off;
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);

%% ===================== (a) TEST GÖRÜNTÜSÜ =====================
[fn, fp] = uigetfile({'*.jpg;*.jpeg;*.png;*.bmp;*.tif;*.tiff', 'Görüntü dosyaları'}, ...
    'Keskin kenarlı bir görüntü seçin (İptal = sentetik test görüntüsü)');
if isequal(fn, 0)
    f = make_test_image(256);
    imgName = 'Sentetik test görüntüsü (256x256)';
    isSynth = true;
else
    I0 = imread(fullfile(fp, fn));
    if size(I0, 3) == 4, I0 = I0(:, :, 1:3); end
    if size(I0, 3) == 3, I0 = rgb2gray(I0); end
    I0 = im2double(I0);
    if max(size(I0)) > maxSide, I0 = imresize(I0, maxSide / max(size(I0))); end
    I0 = min(max(I0, 0), 1);
    f = 0.1 + 0.8 * mat2gray(I0);    % [0.1, 0.9]: imnoise kırpmasını önlemek için
    imgName = fn;
    isSynth = false;
end
[M, N] = size(f);
if isSynth
    zr = [150 222];  zc = [5 252];   % Çubuk desenleri bölgesi
else
    zr = round(M/2) + [-48 47];  zc = round(N/2) + [-48 47];
    zr = min(max(zr, 1), M);     zc = min(max(zc, 1), N);
end

fprintf('=====================================================\n');
fprintf(' SIMULATION HOMEWORK 5\n');
fprintf(' Görüntü : %s\n', imgName);
fprintf(' Boyut   : %d x %d,  gri aralığı [%.2f, %.2f]\n', M, N, min(f(:)), max(f(:)));
fprintf('=====================================================\n\n');

%% ===================== (b) GAUSS PSF İLE BULANIKLAŞTIRMA =====================
h = fspecial('gaussian', hsize, sigma_b);
g = imfilter(f, h, 'circular', 'conv');   % dairesel sınır: FFT tabanlı onarımla tutarlı

%% ===================== (c) GAUSS GÜRÜLTÜ =====================
gn = imnoise(g, 'gaussian', 0, var_n);
n  = gn - g;                                % gerçekleşen gürültü (kırpma dahil)
clipFrac = mean(gn(:) <= 0 | gn(:) >= 1);

%% ===================== (d) MTF ve PSD =====================
H   = psf2otf(h, [M N]);                  % optik transfer fonksiyonu (OTF)
MTF = abs(H);                             % MTF(0,0) = sum(h) = 1
uN  = (0:floor(N/2)) / N;                 % yatay frekans ekseni (çevrim/piksel)
mtf_meas  = MTF(1, 1:numel(uN));
mtf_theo  = exp(-2*pi^2*sigma_b^2 * uN.^2);
u50_theo  = sqrt(log(2)  / (2*pi^2*sigma_b^2));
u10_theo  = sqrt(log(10) / (2*pi^2*sigma_b^2));
u50_meas  = first_cross(uN, mtf_meas, 0.5);
u10_meas  = first_cross(uN, mtf_meas, 0.1);

Pn = abs(fft2(n)).^2 / (M*N);             % gürültü periodogramı (PSD tahmini)
fz = f - mean(f(:));
Pf = abs(fft2(fz)).^2 / (M*N);            % görüntü PSD'si (DC hariç)
[ur, Pn_r]  = radial_avg(Pn, nBins);
[~,  Pf_r]  = radial_avg(Pf, nBins);
[~,  Pg_r]  = radial_avg(Pf .* MTF.^2, nBins);   % bulanık görüntünün PSD'si
idxC = find(Pg_r < var_n, 1);
if isempty(idxC), uC = NaN; else, uC = ur(idxC); end

fprintf('(b) Gauss PSF: sigma = %g px, boyut = %dx%d, toplam = %.4f\n', sigma_b, hsize, hsize, sum(h(:)));
fprintf('(c) Gürültü: imnoise gaussian, varyans = %.4g (std = %.4f)\n', var_n, sqrt(var_n));
fprintf('    Gerçekleşen gürültü: ortalama = %.5f, varyans = %.5f\n', mean(n(:)), var(n(:)));
fprintf('    [0,1] sınırında kırpılan piksel oranı: %.4f %%\n\n', 100*clipFrac);

fprintf('(d) MTF (Gauss PSF)\n');
fprintf('    Analitik: MTF(u) = exp(-2 pi^2 sigma^2 u^2)\n');
fprintf('    MTF50: ölçülen = %.4f, analitik = %.4f çevrim/piksel\n', u50_meas, u50_theo);
fprintf('    MTF10: ölçülen = %.4f, analitik = %.4f çevrim/piksel\n', u10_meas, u10_theo);
fprintf('    MTF değerleri: ');
for uu = [0.0625 0.125 0.25 0.5]
    fprintf('u=%.4f -> %.4g   ', uu, exp(-2*pi^2*sigma_b^2*uu^2));
end
fprintf('\n    Ölçülen ile analitik MTF arasındaki maks. fark (0..0.5): %.2e\n', max(abs(mtf_meas - mtf_theo)));
fprintf('(d) Gürültü PSD\n');
fprintf('    Teorik (beyaz gürültü): S_n(u,v) = sigma_n^2 = %.5f (sabit)\n', var_n);
fprintf('    Periodogram ortalaması = %.5f,  radyal ortalamanın min/max = %.5f / %.5f\n', ...
        mean(Pn(:)), min(Pn_r), max(Pn_r));
fprintf('    Radyal PSD''nin teorikten bağıl standart sapması = %.3f\n', std(Pn_r)/var_n);
fprintf('    Bulanık görüntü PSD''sinin gürültü PSD''sinin altına indiği frekans: %.4f çevrim/piksel\n\n', uC);

%% ===================== (e) ONARIM =====================
NSR_true = var_n / var(f(:));
f_inv  = deconvwnr(gn, h, 0);                    % ters filtre (NSR = 0)
f_wnr  = deconvwnr(gn, h, NSR_true);             % Wiener, sabit NSR
NP = abs(fft2(n)).^2;  NCORR = fftshift(real(ifft2(NP)));
IP = abs(fft2(f)).^2;  ICORR = fftshift(real(ifft2(IP)));
f_wpsd = deconvwnr(gn, h, NCORR, ICORR);         % Wiener, güç spektrumlarıyla
psf0   = ones(hsize) / hsize^2;                  % kör dekonvolüsyon başlangıç PSF'i
[f_bld, h_bld] = deconvblind(gn, psf0, blindIter);

% Kısıtlı kör dekonvolüsyon: her iterasyonda PSF simetrik ve negatif olmayan
% hale getirilir (Gauss PSF merkezcil simetriktir), DAMPAR ile gürültü
% yükseltmesi sönümlenir. En iyi (DAMPAR, iterasyon) çifti PSNR ile seçilir.
% Başlangıç PSF'i olarak düzgün PSF'e ek olarak küçük (σ=1) ve büyük (σ=3)
% Gauss PSF'ler de denenir; gerçek σ (=2) algoritmaya verilmez.
W = ones(M, N);
psfInits  = {psf0, fspecial('gaussian', hsize, 1), fspecial('gaussian', hsize, 3)};
initNames = {sprintf('Düzgün %dx%d', hsize, hsize), 'Gauss s=1', 'Gauss s=3'};
cRes = zeros(numel(psfInits)*numel(cDampFac)*numel(cIterSweep), 7);  q = 0;  bestP = -Inf;
for ii = 1:numel(psfInits)
    for dfac = cDampFac
        for it = cIterSweep
            [r, hb] = deconvblind(gn, psfInits{ii}, it, dfac*sqrt(var_n), W, 0, @sym_psf);
            [~, p_, s_] = metrics(r, f);
            q = q + 1;  cRes(q, :) = [ii, dfac, it, p_, s_, corr2(hb, h), psf_sigma(hb)];
            if p_ > bestP, bestP = p_; f_bld2 = r; h_bld2 = hb; cBest = [dfac it ii]; end
        end
    end
end
psfB0 = psfInits{cBest(3)};

imgs  = {f, g, gn, f_inv, f_wnr, f_wpsd, f_bld, f_bld2};
names = {'Orijinal', 'Bulanık', 'Bulanık + gürültü', 'Ters filtre (NSR=0)', ...
         sprintf('Wiener (NSR=%.4f)', NSR_true), 'Wiener (PSD ile)', ...
         sprintf('Kör dekonv. (%d iter.)', blindIter), ...
         sprintf('Kısıtlı kör dekonv. (%d iter.)', cBest(2))};

fprintf('(e) Onarım\n');
fprintf('    Gerçek NSR = var_n / var(f) = %.4g / %.4g = %.5f\n', var_n, var(f(:)), NSR_true);
fprintf('    %-28s %-10s %-10s %-8s %-10s\n', 'Görüntü', 'MSE', 'PSNR(dB)', 'SSIM', 'ISNR(dB)');
for k = 2:numel(imgs)
    [m_, p_, s_] = metrics(imgs{k}, f);
    isnr = 10*log10(sum((f(:) - gn(:)).^2) / sum((f(:) - imgs{k}(:)).^2));
    fprintf('    %-28s %-10.6f %-10.2f %-8.4f %-10.2f\n', names{k}, m_, p_, s_, isnr);
end
fprintf('    Not: ISNR, bulanık+gürültülü görüntüye göre iyileşmedir.\n\n');

fprintf('    Wiener NSR taraması\n');
fprintf('    %-12s %-12s %-10s %-8s\n', 'NSR/gerçek', 'NSR', 'PSNR(dB)', 'SSIM');
for k = nsrSweep
    r = deconvwnr(gn, h, k*NSR_true);
    [~, p_, s_] = metrics(r, f);
    fprintf('    %-12g %-12.5f %-10.2f %-8.4f\n', k, k*NSR_true, p_, s_);
end

fprintf('\n    Kör dekonvolüsyon iterasyon taraması\n');
fprintf('    %-8s %-10s %-8s %-12s %-12s\n', 'İter.', 'PSNR(dB)', 'SSIM', 'corr(PSF)', 'sigma_tah');
for k = blindSweep
    [r, hb] = deconvblind(gn, psf0, k);
    [~, p_, s_] = metrics(r, f);
    fprintf('    %-8d %-10.2f %-8.4f %-12.4f %-12.3f\n', k, p_, s_, corr2(hb, h), psf_sigma(hb));
end
fprintf('\n    PSF karşılaştırması (%d iter.)\n', blindIter);
fprintf('    Gerçek PSF: tepe = %.4f, sigma (2. moment) = %.3f\n', max(h(:)), psf_sigma(h));
fprintf('    Tahmin PSF: tepe = %.4f, sigma (2. moment) = %.3f, toplam = %.4f, corr = %.4f\n', ...
        max(h_bld(:)), psf_sigma(h_bld), sum(h_bld(:)), corr2(h_bld, h));
fprintf('    Başlangıç PSF: %dx%d düzgün (sigma = %.3f)\n\n', hsize, hsize, psf_sigma(psf0));

fprintf('    Kısıtlı kör dekonvolüsyon taraması (simetrik PSF kısıtı + DAMPAR)\n');
fprintf('    %-14s %-10s %-10s %-8s %-10s %-8s %-12s %-12s\n', 'Başlangıç PSF', 'DAMPAR/sn', 'DAMPAR', 'İter.', ...
        'PSNR(dB)', 'SSIM', 'corr(PSF)', 'sigma_tah');
for q = 1:size(cRes, 1)
    fprintf('    %-14s %-10g %-10.4f %-8d %-10.2f %-8.4f %-12.4f %-12.3f\n', initNames{cRes(q,1)}, cRes(q,2), ...
            cRes(q,2)*sqrt(var_n), cRes(q,3), cRes(q,4), cRes(q,5), cRes(q,6), cRes(q,7));
end
fprintf('    Seçilen: başlangıç = %s, DAMPAR = %g*sigma_n, %d iterasyon\n', initNames{cBest(3)}, cBest(1), cBest(2));
fprintf('    Kısıtlı tahmin PSF: tepe = %.4f, sigma (2. moment) = %.3f, corr = %.4f\n\n', ...
        max(h_bld2(:)), psf_sigma(h_bld2), corr2(h_bld2, h));

%% ===================== FİGÜRLER =====================
S = @(x) log(1 + abs(fftshift(fft2(x))));
clim = [0 max(max(S(f)))];

% --- Şekil 1: (a)(b)(c) görüntüler ve spektrumlar
fg = new_fig('abc_images_spectra', [40 40 1450 820]);
tt = {'(a) Orijinal', sprintf('(b) Bulanık (Gauss, \\sigma = %g)', sigma_b), ...
      sprintf('(c) Bulanık + gürültü (\\sigma_n^2 = %g)', var_n)};
xx = {f, g, gn};
for k = 1:3
    subplot(2,3,k);   imshow(xx{k}, [0 1]); title(tt{k});
    subplot(2,3,3+k); show_spec(S(xx{k}), clim); title(['log(1+|F|): ' tt{k}(1:3)]);
end
sgtitle('(a)-(c) Görüntüler ve Fourier spektrumları (ortak renk ölçeği)');
save_fig(fg, outDir, 'abc_images_spectra');

% --- Şekil 2: PSF
fg = new_fig('b_PSF', [40 40 1300 420]);
c0 = (hsize+1)/2;  xk = (1:hsize) - c0;
subplot(1,3,1); imshow(h, []); colormap(gca, parula); colorbar; title(sprintf('Gauss PSF (%dx%d)', hsize, hsize));
subplot(1,3,2); surf(xk, xk, h); shading interp; colormap(gca, parula);
title('PSF yüzeyi'); xlabel('x'); ylabel('y'); axis tight; view(-35, 35);
subplot(1,3,3); stem(xk, h(c0,:), 'filled'); grid on; hold on;
xf = linspace(xk(1), xk(end), 200);
plot(xf, max(h(c0,:)) * exp(-xf.^2/(2*sigma_b^2)), 'r-', 'LineWidth', 1.2);
legend('PSF merkez satırı', 'Gauss eğrisi'); title('Merkez kesiti'); xlabel('piksel');
sgtitle(sprintf('(b) Bulanıklaştırma fonksiyonu: Gauss PSF, \\sigma = %g piksel', sigma_b));
save_fig(fg, outDir, 'b_PSF');

% --- Şekil 3: (d) MTF ve PSD
fg = new_fig('d_MTF_PSD', [40 40 1500 850]);
fxs = ((-floor(N/2)):(ceil(N/2)-1)) / N;   fys = ((-floor(M/2)):(ceil(M/2)-1)) / M;
subplot(2,3,1); imshow(fftshift(MTF), [0 1], 'XData', fxs([1 end]), 'YData', fys([1 end]));
axis on; colormap(gca, parula); colorbar; xlabel('u (çevrim/piksel)'); ylabel('v (çevrim/piksel)');
title('MTF = |H(u,v)|');
subplot(2,3,2); plot(uN, mtf_meas, 'b-', 'LineWidth', 2); hold on;
plot(uN, mtf_theo, 'r--', 'LineWidth', 1.5);
plot([0 0.5], [0.5 0.5], 'k:'); plot([0 0.5], [0.1 0.1], 'k:');
plot(u50_meas, 0.5, 'ko', 'MarkerFaceColor', 'y'); plot(u10_meas, 0.1, 'ko', 'MarkerFaceColor', 'y');
grid on; xlim([0 0.5]); ylim([0 1.05]); xlabel('u (çevrim/piksel)'); ylabel('MTF');
legend('Ölçülen (psf2otf)', 'Analitik exp(-2\pi^2\sigma^2u^2)', 'Location', 'northeast');
title(sprintf('MTF kesiti: MTF50 = %.3f, MTF10 = %.3f', u50_meas, u10_meas));
subplot(2,3,3); semilogy(uN, mtf_meas, 'b-', 'LineWidth', 2); hold on;
semilogy(uN, mtf_theo, 'r--', 'LineWidth', 1.5); grid on; xlim([0 0.5]);
xlabel('u (çevrim/piksel)'); ylabel('MTF (log)'); title('MTF (logaritmik)');
subplot(2,3,4); imshow(log10(fftshift(Pn) + eps), [], 'XData', fxs([1 end]), 'YData', fys([1 end]));
axis on; colormap(gca, parula); colorbar; xlabel('u'); ylabel('v'); title('Gürültü periodogramı log_{10}|N|^2/MN');
subplot(2,3,5); plot(ur, Pn_r, 'b.-'); hold on; plot([0 0.5], [var_n var_n], 'r--', 'LineWidth', 1.5);
grid on; xlim([0 0.5]); ylim([0 2*var_n]); xlabel('frekans yarıçapı (çevrim/piksel)'); ylabel('PSD');
legend('Radyal ortalama', '\sigma_n^2 (teorik)'); title('Gürültü PSD''si');
subplot(2,3,6); semilogy(ur, Pf_r, 'k-', 'LineWidth', 1.5); hold on;
semilogy(ur, Pg_r, 'b-', 'LineWidth', 1.5); semilogy(ur, Pn_r, 'r-', 'LineWidth', 1.2);
if ~isnan(uC), xline(uC, 'm--', sprintf('u_c = %.3f', uC)); end
grid on; xlim([0 0.5]); xlabel('frekans yarıçapı (çevrim/piksel)'); ylabel('PSD (log)');
legend('S_f (orijinal)', 'S_f\cdotMTF^2 (bulanık)', 'S_n (gürültü)', 'Location', 'southwest');
title('Sinyal ve gürültü güç spektrumları');
sgtitle('(d) Bulanıklaştırma fonksiyonunun MTF''i ve gürültünün PSD''si');
save_fig(fg, outDir, 'd_MTF_PSD');

% --- Şekil 4: (e) onarılmış görüntüler ve spektrumlar
fg = new_fig('e_restoration', [10 20 1900 720]);
sel = [3 4 5 6 7 8];  ns = numel(sel);
for k = 1:ns
    [~, p_] = metrics(imgs{sel(k)}, f);
    subplot(2,ns,k);    imshow(imgs{sel(k)}, [0 1]); title(sprintf('%s\nPSNR = %.2f dB', names{sel(k)}, p_));
    subplot(2,ns,ns+k); show_spec(S(imgs{sel(k)}), clim); title('log(1+|F|)');
end
sgtitle('(e) Onarım sonuçları ve Fourier spektrumları (görüntüler [0,1] aralığında gösterildi)');
save_fig(fg, outDir, 'e_restoration');

% --- Şekil 5: (e) kör dekonvolüsyonun PSF tahmini
fg = new_fig('e_blind_PSF', [20 40 1800 420]);
pm = max([h(:); h_bld(:); h_bld2(:)]);
subplot(1,5,1); imshow(h, [0 pm]); colormap(gca, parula); title('Gerçek PSF');
subplot(1,5,2); imshow(h_bld, [0 pm]); colormap(gca, parula); title(sprintf('Kör: tahmin PSF (%d iter.)', blindIter));
subplot(1,5,3); imshow(h_bld2, [0 pm]); colormap(gca, parula); title(sprintf('Kısıtlı kör: tahmin PSF (%d iter.)', cBest(2)));
subplot(1,5,4); plot(xk, h(c0,:), 'b-o', 'LineWidth', 1.5); hold on;
plot(xk, h_bld(c0,:), 'r-s', 'LineWidth', 1.2); plot(xk, h_bld2(c0,:), 'g-^', 'LineWidth', 1.2);
plot(xk, psf0(c0,:), 'k--'); plot(xk, psfB0(c0,:), 'm:', 'LineWidth', 1.2);
grid on; legend('Gerçek', 'Kör', 'Kısıtlı kör', 'Başl. (kör)', 'Başl. (kısıtlı)'); title('Merkez kesitleri'); xlabel('piksel');
Hb = abs(psf2otf(h_bld, [M N]));  Hb2 = abs(psf2otf(h_bld2, [M N]));
subplot(1,5,5); plot(uN, mtf_meas, 'b-', 'LineWidth', 1.5); hold on;
plot(uN, Hb(1, 1:numel(uN)), 'r--', 'LineWidth', 1.2); plot(uN, Hb2(1, 1:numel(uN)), 'g-.', 'LineWidth', 1.2);
H0 = abs(psf2otf(psf0, [M N])); plot(uN, H0(1, 1:numel(uN)), 'k:');
HB0 = abs(psf2otf(psfB0, [M N])); plot(uN, HB0(1, 1:numel(uN)), 'm:', 'LineWidth', 1.2);
grid on; xlim([0 0.5]); legend('Gerçek', 'Kör', 'Kısıtlı kör', 'Başl. (kör)', 'Başl. (kısıtlı)'); xlabel('u (çevrim/piksel)');
title('MTF karşılaştırması');
sgtitle('(e) Kör dekonvolüsyon: PSF tahmini');
save_fig(fg, outDir, 'e_blind_PSF');

% --- Şekil 6: yakın plan karşılaştırma
fg = new_fig('e_zoom', [20 20 1800 600]);
zsel = [1 2 3 5 6 7 8];
for k = 1:numel(zsel)
    subplot(2,4,k); imshow(imgs{zsel(k)}(zr(1):zr(2), zc(1):zc(2)), [0 1]); title(names{zsel(k)});
end
sgtitle(sprintf('(e) Yakın plan: satır %d-%d, sütun %d-%d', zr(1), zr(2), zc(1), zc(2)));
save_fig(fg, outDir, 'e_zoom');

% --- Şekil 7: radyal güç spektrumları
fg = new_fig('e_radial_spectra', [60 60 900 600]);
cols = lines(8); rsel = [1 2 3 5 6 7 8];
for k = 1:numel(rsel)
    x = imgs{rsel(k)};  P = abs(fft2(x - mean(x(:)))).^2 / (M*N);
    [~, pr] = radial_avg(P, nBins);
    semilogy(ur, pr, '-', 'Color', cols(k,:), 'LineWidth', 1.4); hold on;
end
semilogy([0 0.5], [var_n var_n], 'k--');
grid on; xlim([0 0.5]); xlabel('frekans yarıçapı (çevrim/piksel)'); ylabel('Radyal ortalama PSD (log)');
legend([names(rsel), {'\sigma_n^2'}], 'Location', 'southwest');
title('(e) Radyal ortalama güç spektrumları');
save_fig(fg, outDir, 'e_radial_spectra');

fprintf('Tüm çıktılar şu klasöre kaydedildi:\n  %s\n', outDir);
diary off;
if ispc, winopen(outDir); end

%% ===================== YARDIMCI FONKSİYONLAR =====================
function f = make_test_image(Ns)
    % Keskin kenarlı sentetik test görüntüsü, gri seviyeler [0.2, 0.8]
    f = 0.2 * ones(Ns);
    f(20:100, 20:100) = 0.8;                                  % kare
    [X, Y] = meshgrid(1:Ns, 1:Ns);
    f((X - 165).^2 + (Y - 60).^2 <= 38^2) = 0.6;              % daire
    tri = poly2mask([212 250 231], [100 100 22], Ns, Ns);
    f(tri) = 0.45;                                            % üçgen (eğik kenarlar)
    f(125, 20:236) = 0.8;                                     % 1 piksellik çizgi
    f(132:133, 20:236) = 0.8;                                 % 2 piksellik çizgi
    periods = [16 8 4 2];  x0 = 10;                           % çubuk desenleri
    for p = periods
        cc = x0:x0+51;
        on = mod(floor((cc - x0) / (p/2)), 2) == 0;
        f(155:218, cc(on)) = 0.8;
        x0 = x0 + 62;
    end
end

function P = sym_psf(P)
    % PSF kısıtı: x, y ve köşegene göre simetri, negatif olmama, birim toplam
    P = (P + P.') / 2;
    P = (P + fliplr(P)) / 2;
    P = (P + flipud(P)) / 2;
    P = max(P, 0);
    P = P / sum(P(:));
end

function show_spec(Sx, clim)
    imshow(Sx, clim, 'XData', [-0.5 0.5], 'YData', [-0.5 0.5]);
    axis on; colormap(gca, parula); xlabel('u'); ylabel('v');
end

function [ur, pr] = radial_avg(P, nb)
    % Kaydırılmamış (fft2 sıralı) spektrumun radyal ortalaması; frekans çevrim/piksel
    [M, N] = size(P);
    fy = ifftshift((-floor(M/2)):(ceil(M/2)-1)) / M;
    fx = ifftshift((-floor(N/2)):(ceil(N/2)-1)) / N;
    [FX, FY] = meshgrid(fx, fy);
    R = sqrt(FX.^2 + FY.^2);
    edges = linspace(0, 0.5, nb + 1);
    b = discretize(R, edges);
    ok = ~isnan(b);
    pr = accumarray(b(ok), P(ok), [nb 1], @mean);
    ur = (edges(1:end-1) + edges(2:end))' / 2;
end

function u = first_cross(uu, m, level)
    k = find(m < level, 1);
    if isempty(k) || k == 1, u = NaN; return; end
    u = interp1(m(k-1:k), uu(k-1:k), level);
end

function [m, p, s] = metrics(x, ref)
    x = double(x);  m = mean((x(:) - ref(:)).^2);
    p = 10*log10(1 / m);
    try, s = ssim(min(max(x,0),1), ref); catch, s = NaN; end
end

function s = psf_sigma(P)
    % PSF'in ikinci momentinden eşdeğer Gauss sigma'sı (x yönü)
    P = P / sum(P(:));
    c = (size(P,2) + 1) / 2;
    [X, ~] = meshgrid((1:size(P,2)) - c, (1:size(P,1)) - (size(P,1)+1)/2);
    s = sqrt(sum(X(:).^2 .* P(:)));
end

function f = new_fig(name, pos)
    f = figure('Name', name, 'NumberTitle', 'off', 'Color', 'w', 'Position', pos);
    try, theme(f, 'light'); catch, end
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
