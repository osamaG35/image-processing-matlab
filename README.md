# Image Processing in MATLAB

> **TR özet:** Dijital görüntü işleme dersi kapsamında yazılmış beş MATLAB simülasyonu: örnekleme ve histogram analizi, gürültü giderme filtreleri, kontrast ve kenar iyileştirme, kenar algılama ve segmentasyon, bulanıklık giderme (Wiener ve kör dekonvolüsyon). Her ödev kendi `outputs/` klasörüne figürleri, CSV tablolarını ve konsol çıktısını kaydeder. Aşağıdaki tüm sayılar bu konsol çıktılarından alınmıştır.

Five self-contained MATLAB simulations from a Digital Image Processing course. Each script saves its figures, CSV tables and a console log to its own `outputs/` folder; all numbers below are copied from those logs.

| | Topic | Key methods |
|---|---|---|
| [HW1](#hw1--sampling-histogram-contrast-entropy-fourier) | Image fundamentals | sampling / aliasing, histogram, Weber contrast & JND, Shannon entropy, 2-D DFT, Laplacian |
| [HW2](#hw2--noise-and-spatial-filtering) | Denoising | Gaussian / speckle / uniform / salt & pepper noise; median, mean, Wiener filters; MSE, PSNR, radial power spectrum |
| [HW3](#hw3--contrast-and-edge-enhancement) | Enhancement | histogram equalization, gamma, AHE, CLAHE; Laplacian sharpening, high-emphasis filter |
| [HW4](#hw4--edges-lines-and-segmentation) | Edges & segmentation | rgb2gray, LoG vs DoG, Canny, Hough lines, Otsu, region growing, Chan-Vese, morphology, regionprops |
| [HW5](#hw5--blur-noise-and-restoration) | Restoration | Gaussian PSF, MTF, noise PSD, inverse / Wiener / blind deconvolution |

## HW1 - Sampling, histogram, contrast, entropy, Fourier

A synthetic 150x150 8-bit image: background 150, centered disk of radius 10 with intensity 155.

- The discrete disk covers **317 pixels** (continuous area 314.16).
- Weber contrast C1 = **0.0333** is above the ~0.02 JND threshold, so the disk is visible despite the low contrast; normalized contrast C = 0.0164.
- Shannon entropy = **0.1068 bit/pixel** (max 8): 98.59 % of the pixels share one value.
- Anisotropic sampling (4:1 H, 2:1 V) turns the disk into an ellipse; the spectrum shows the Airy-ring pattern of a circular aperture.

![HW1 Fourier and Laplacian](hw1/outputs/4_fourier_laplacian.png)

## HW2 - Noise and spatial filtering

Four noise types are added to a sharp-edged and a smooth image and removed with Median 3x3, Mean 3x3, Mean "X-1" and Wiener 3x3 filters. Quality is measured with MSE, PSNR and the high-frequency energy ratio.

| Best filter (highest PSNR) | Sharp edges (`circuit.tif`) | Smooth (`pout.tif`) |
|---|---|---|
| Gaussian | Mean 3x3 - 28.77 dB | Mean 3x3 - 29.21 dB |
| Speckle | Mean 3x3 - 31.11 dB | Mean 3x3 - 30.27 dB |
| Uniform | Mean 3x3 - 28.74 dB | Mean 3x3 - 29.21 dB |
| Salt & pepper | **Median 3x3 - 37.80 dB** | **Median 3x3 - 41.92 dB** |

The median filter is clearly best for impulse noise, while the linear mean filter wins for Gaussian-like noise.

![HW2 salt and pepper](hw2/outputs/14_Strong_SaltPepper.png)

> The original input photos of this assignment were not preserved. The outputs here were regenerated with MATLAB's sample images `circuit.tif` and `pout.tif`, so they differ from the submitted report. While regenerating, a bug that only appears with differently sized inputs (a shared radial-frequency axis) was fixed.

## HW3 - Contrast and edge enhancement

**Q1 - contrast** on `office_4.jpg` (bright window, dark room):

| Method | Mean | Std | Entropy | Std in dark ROI |
|---|---|---|---|---|
| Original | 0.410 | 0.209 | 7.56 | 0.024 |
| Histogram equalization | 0.500 | 0.290 | 7.27 | 0.020 |
| Gamma 0.5 | 0.612 | 0.190 | 7.16 | 0.058 |
| Gamma 2.0 | 0.212 | 0.194 | 6.90 | 0.005 |
| AHE (no clipping) | 0.514 | 0.262 | 7.96 | 0.184 |
| CLAHE (clip 0.01) | 0.462 | 0.246 | 7.87 | 0.046 |

AHE gives the strongest local variation in the dark region (ROI std 0.184 vs 0.024 originally); CLAHE's clip limit keeps this much lower (0.046) while preserving all 256 gray levels.

**Q2 - sharpening:** the subtracting Laplacian is implemented both as `f - Lap(f)` and as a single 3x3 mask (max difference 2.2e-16). The high-emphasis filter raises the mean gradient by 2.18x on `circuit.tif`, at the cost of 6.9 % clipped pixels.

![HW3 sharpening](hw3/outputs/S2_fig1_keskin.png)

A Python version of this assignment (scikit-image) is in `hw3/hw3_python_colab.ipynb`.

## HW4 - Edges, lines and segmentation

Input: a 512x384 courtyard photo (`hw4/input/`).

- **LoG vs DoG** (k = 1.6): correlation 0.94-0.96 across sigma = 1, 2, 4, 8.
- **Canny** (default): 25,013 edge pixels in 565 segments.
- **Hough:** 15 peaks, 40 line segments - 32 near-horizontal, 8 near-vertical; longest line 509 px.
- **Segmentation:** Otsu threshold 0.443; Chan-Vese active contour agrees with Otsu at Dice 0.952, region growing covers only one object (Dice 0.154). Opening + closing (disk, r = 5) reduces the Otsu mask from 339 to 16 objects.

![HW4 Hough](hw4/outputs/d_Hough.png)

## HW5 - Blur, noise and restoration

A synthetic 256x256 test image is blurred with a Gaussian PSF (sigma = 2 px) and Gaussian noise (variance 0.001) is added.

- **MTF:** measured MTF50 = 0.0938 vs analytic 0.0937 cycles/pixel.
- **Noise PSD:** periodogram mean 0.00099 vs theoretical 0.00100.

| Restoration | PSNR (dB) | SSIM | ISNR (dB) |
|---|---|---|---|
| Blurred + noisy | 17.47 | 0.440 | 0.00 |
| Inverse filter | -38.29 | 0.003 | -55.76 |
| Wiener (constant NSR) | 18.40 | 0.498 | 0.93 |
| **Wiener (PSD-based)** | **19.51** | 0.497 | **2.03** |
| Blind deconvolution (20 iter.) | 10.43 | 0.094 | -7.04 |
| Constrained blind deconvolution | 17.67 | 0.440 | 0.19 |

The inverse filter explodes the noise; Wiener filtering with the noise PSD gives the best result. Unconstrained blind deconvolution degrades with more iterations, while a symmetric PSF constraint with a Gaussian start recovers the PSF shape (correlation 0.97).

![HW5 restoration](hw5/outputs/e_restoration.png)

## Running

Requires MATLAB R2020a or newer with the **Image Processing Toolbox**. Open a folder (e.g. `hw4/`) and run its script; outputs go to `outputs/` inside that folder.

- **HW2** asks for two images (sharp-edged, then smooth).
- **HW4** asks for an RGB image; cancel to use `peppers.png`. The image used here is `hw4/input/courtyard_tree_bench.png`.
- **HW5** asks for an image; cancel to use the synthetic test image (used here).
- **HW3** uses MATLAB sample images (`office_4.jpg`, `circuit.tif`, `pout.tif`).

## Structure

```
hw1/ ... hw5/
  hwN.m        MATLAB script
  outputs/     figures (.png), tables (.csv), console log (.txt)
hw3/hw3_python_colab.ipynb   Python version of HW3
hw4/input/                   input image of HW4
```
