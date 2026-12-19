%% Görüntüyü Oluşturma
clear; clc; close all;

N = 150;
img = 150 * ones(N, N, 'uint8');
[X, Y] = meshgrid(1:N, 1:N);
centerX = 75; centerY = 75; r = 10;
circle_mask = (X - centerX).^2 + (Y - centerY).^2 <= r^2;
img(circle_mask) = 155;

figure;
imshow(img); 
title('Orijinal Görüntü (150x150)');

%% a) Sampling (Örnekleme)
% Case 1: Yatay 2:1, Dikey 2:1
img_case1 = img(1:2:end, 1:2:end);

% Case 2: Yatay 4:1, Dikey 2:1
img_case2 = img(1:2:end, 1:4:end);

figure;
subplot(1,2,1); imshow(img_case1); title('Örnekleme (2:1 H, 2:1 V)');
subplot(1,2,2); imshow(img_case2); title('Örnekleme (4:1 H, 2:1 V)');

%% b) Histogram
figure;
imhist(img); 
title('Histogram');
% Y eksenini sıkıştırarak düşük değerli sütunu (daire piksellerini) görünür kılıyoruz
ylim([0 500]); 

% Hangi pikselden ne kadar olduğunu bulup Command Window'a yazdırma
[pixel_counts, gray_levels] = imhist(img);
active_pixels = find(pixel_counts > 0); % Sadece 0'dan büyük olanları al

fprintf('--- Histogram Verileri ---\n');
for i = 1:length(active_pixels)
    idx = active_pixels(i);
    fprintf('Piksel Değeri: %d, Miktar: %d adet\n', gray_levels(idx), pixel_counts(idx));
end
fprintf('--------------------------\n\n');

%% c) Contrast (Kontrast)
f = 155; % Ön plan (foreground - daire)
b = 150; % Arka plan (background)

% Normalize kontrast: C = (f - b) / (f + b)
C = (double(f) - double(b)) / (double(f) + double(b));

% Simultaneous kontrast C1 = (f - b) / b
C1 = (double(f) - double(b)) / double(b);

fprintf('--- Kontrast Verileri ---\n');
fprintf('Ön plan (f): %d, Arka plan (b): %d\n', f, b);
fprintf('Eşzamanlı Kontrast C Normalize Kontrast %f\n', C);
fprintf('Eşzamanlı Kontrast C1 Simultaneous %f\n', C1);
fprintf('-------------------------\n\n');

%% d) Entropy (Shannon Entropisi)
img_entropy = entropy(img);
fprintf('--- Entropi ---\n');
fprintf('Shannon Entropisi: %f bit/piksel\n', img_entropy);
fprintf('---------------\n\n');

%% e) Fourier Spektrumu ve Laplacian
% Fourier Spektrumu
F = fftshift(fft2(double(img)));
S = log(1 + abs(F)); 

% Laplacian
h = fspecial('laplacian', 0);
lap_img = imfilter(double(img), h);

figure;
subplot(1,2,1); imshow(S, []); title('Fourier Spektrumu');
subplot(1,2,2); imshow(lap_img, []); title('Laplacian');

%% Figürleri outputs/ klasörüne kaydet
outDir = fullfile(fileparts(mfilename('fullpath')), 'outputs');
if ~exist(outDir, 'dir'), mkdir(outDir); end
figNames = {'1_original', '2_sampling', '3_histogram', '4_fourier_laplacian'};
figs = findall(0, 'Type', 'figure');
[~, order] = sort([figs.Number]);
figs = figs(order);
for k = 1:min(numel(figs), numel(figNames))
    exportgraphics(figs(k), fullfile(outDir, [figNames{k} '.png']), 'Resolution', 150);
end
fprintf('Figürler kaydedildi: %s\n', outDir);
