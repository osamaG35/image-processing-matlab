# Image Processing in MATLAB

> **TR özet:** Dijital görüntü işleme dersi kapsamında yazılmış beş MATLAB simülasyonu: örnekleme ve histogram analizi, gürültü giderme filtreleri, kontrast ve kenar iyileştirme, kenar algılama ve segmentasyon, bulanıklık giderme (Wiener ve kör dekonvolüsyon). Her ödev kendi `outputs/` klasörüne figürleri, CSV tablolarını ve konsol çıktısını kaydeder. Aşağıdaki tüm sayılar bu konsol çıktılarından alınmıştır.

Five self-contained MATLAB simulations from a Digital Image Processing course. Each script saves its figures, CSV tables and a console log to its own `outputs/` folder; all numbers below are copied from those logs. Random noise uses fixed seeds (`rng(42)` in HW2, `rng(0)` in HW5), so runs are reproducible.

| | Topic | Key methods |
|---|---|---|
| [HW1](#hw1-sampling-histogram-contrast-entropy-fourier) | Image fundamentals | sampling / aliasing, histogram, Michelson & Weber contrast, Shannon entropy, 2-D DFT, Laplacian |
| [HW2](#hw2-noise-and-spatial-filtering) | Denoising | Gaussian / speckle / uniform / salt & pepper noise; median, mean, Wiener filters; MSE, PSNR, radial power spectrum |
| [HW3](#hw3-contrast-and-edge-enhancement) | Enhancement | histogram equalization, gamma, AHE, CLAHE; Laplacian sharpening, high-emphasis filter |
| [HW4](#hw4-edges-lines-and-segmentation) | Edges & segmentation | rgb2gray, LoG vs DoG, Canny, Hough lines, Otsu, region growing, Chan-Vese, morphology, regionprops |
| [HW5](#hw5-blur-noise-and-restoration) | Restoration | Gaussian PSF, MTF, noise PSD, inverse / Wiener / blind deconvolution |

## HW1: Sampling, histogram, contrast, entropy, Fourier

A synthetic 150x150 8-bit image: background b = 150, centered disk of radius 10 with intensity f = 155.

- The discrete disk covers **317 pixels** (continuous area 314.16).
- Michelson contrast C = (f - b) / (f + b) = 0.0164; Weber contrast C1 = (f - b) / b = **0.0333**, above the ~0.02 JND threshold, so the disk is visible despite the low contrast.
- Shannon entropy = **0.1068 bit/pixel** (max 8): 98.59% of the pixels share one value.
- Sampling: 2:1 in both axes keeps the disk round; anisotropic 4:1 (H) / 2:1 (V) sampling squeezes it into an ellipse.
- The Fourier spectrum of the original disk shows the Airy-ring pattern of a circular aperture. The 3x3 Laplacian is zero in flat regions and responds only on the disk boundary.

![HW1 Fourier and Laplacian](hw1/outputs/4_fourier_laplacian.png)

## HW2: Noise and spatial filtering

A sharp-edged and a smooth image are corrupted with four noise types: Gaussian (variance 0.01), speckle (multiplicative, variance 0.04), uniform (same variance as the Gaussian) and salt & pepper (density 0.05). Five filters are compared: Median 3x3, Mean 3x3, "Mean X-1" (a 3x3 diagonal-X mask `[1 0 1; 0 1 0; 1 0 1]/5`) and Wiener 3x3 (`wiener2`).

PSNR in dB (best per row in bold):

| Image / noise | Noisy | Median | Mean 3x3 | Mean X-1 | Wiener |
|---|---|---|---|---|---|
| Sharp, Gaussian | 20.37 | 27.06 | **28.77** | 26.53 | 27.32 |
| Sharp, Speckle | 23.10 | 28.20 | **31.11** | 28.90 | 27.96 |
| Sharp, Uniform | 20.27 | 25.49 | **28.74** | 26.51 | 27.88 |
| Sharp, Salt & pepper | 18.01 | **37.80** | 26.55 | 24.36 | 20.26 |
| Smooth, Gaussian | 19.99 | 27.48 | **29.21** | 26.80 | 27.47 |
| Smooth, Speckle | 21.07 | 26.55 | **30.27** | 27.83 | 28.29 |
| Smooth, Uniform | 20.00 | 25.50 | **29.21** | 26.81 | 28.35 |
| Smooth, Salt & pepper | 18.94 | **41.92** | 28.10 | 25.72 | 21.94 |

The median filter is clearly best for impulse (salt & pepper) noise. For the three dense noise types the plain 3x3 mean filter gives the highest PSNR in this setup, ahead of the adaptive 3x3 Wiener filter by 0.9-3.2 dB. That ranking is specific to these noise levels and window sizes, not a general rule.

![HW2 salt and pepper](hw2/outputs/14_Strong_SaltPepper.png)

> The original input photos of this assignment were not preserved. The outputs here were regenerated with MATLAB's sample images `circuit.tif` (sharp) and `pout.tif` (smooth). While regenerating, a bug that only appears with differently sized inputs (a shared radial-frequency axis) was fixed.

## HW3: Contrast and edge enhancement

**Global vs. local contrast enhancement** on `office_4.jpg` (bright window, dark room):

| Method | Mean | Std | Entropy | Gray levels | Std in dark ROI |
|---|---|---|---|---|---|
| Original | 0.410 | 0.209 | 7.56 | 256 | 0.024 |
| Histogram equalization | 0.500 | 0.290 | 7.27 | 172 | 0.020 |
| Gamma 0.5 | 0.612 | 0.190 | 7.16 | 192 | 0.058 |
| Gamma 2.0 | 0.212 | 0.194 | 6.90 | 192 | 0.005 |
| AHE (no clipping) | 0.514 | 0.262 | 7.96 | 256 | 0.184 |
| CLAHE (clip 0.01) | 0.462 | 0.246 | 7.87 | 256 | 0.046 |

Global methods (HE, gamma) lose gray levels; the adaptive methods keep all 256. AHE gives the strongest local variation in the dark 120x120 ROI (std 0.184 vs 0.024 originally); CLAHE's clip limit keeps this much lower (0.046).

![HW3 contrast methods](hw3/outputs/S1_fig1_goruntuler.png)

**Laplacian sharpening** on `circuit.tif` (sharp) and `pout.tif` (smooth): the subtracting Laplacian is implemented both as `f - Lap(f)` and as a single 3x3 mask (max difference 2.2e-16). The high-emphasis filter raises the mean Sobel gradient by 2.18x on `circuit.tif` and 2.20x on `pout.tif`, at the cost of 6.9% clipped pixels on `circuit.tif`.

![HW3 sharpening](hw3/outputs/S2_fig1_keskin.png)

A Python version of this assignment (scikit-image, written for Google Colab) is in [`hw3/hw3_python_colab.ipynb`](hw3/hw3_python_colab.ipynb).

## HW4: Edges, lines and segmentation

Input: a 512x384 AI-generated courtyard image (`hw4/input/`), converted with `rgb2gray` (Y = 0.2989 R + 0.5870 G + 0.1140 B).

- **LoG vs DoG** (k = 1.6): correlation 0.94-0.96 for sigma = 1, 2, 4, 8.
- **Canny** (default sigma, thresholds [0.075 0.188]): 25,013 edge pixels in 565 segments.
- **Hough** (FillGap 20, MinLength 31): 15 peaks, 40 line segments, 32 near-horizontal and 8 near-vertical; longest line 509 px.
- **Segmentation:** Otsu threshold 0.443. With no ground truth, the other masks are compared to Otsu as a measure of agreement, not accuracy. Chan-Vese (initialized with a grid of r = 8 circles, 2000 iterations, not fully converged) agrees with Otsu at Dice 0.952. Region growing targets a single object from an automatic seed, so its low overlap with the full Otsu mask (Dice 0.154) is expected.
- **Morphology** (disk, r = 5): opening + closing reduces the Otsu mask from 339 to 16 objects; `regionprops` then describes each object (area, axes, orientation, solidity, circularity).

![HW4 segmentation](hw4/outputs/e1_segmentation.png)

![HW4 Hough](hw4/outputs/d_Hough.png)

## HW5: Blur, noise and restoration

A synthetic 256x256 test image is blurred with a 13x13 Gaussian PSF (sigma = 2 px) and Gaussian noise (variance 0.001) is added.

- **MTF:** measured MTF50 = 0.0938 vs analytic 0.0937 cycles/pixel.
- **Noise PSD:** periodogram mean 0.00099 vs theoretical 0.00100.

| Restoration | PSNR (dB) | SSIM | ISNR (dB) |
|---|---|---|---|
| Blurred + noisy | 17.47 | 0.440 | 0.00 |
| Inverse filter (NSR = 0) | -38.29 | 0.003 | -55.76 |
| Wiener, constant true NSR | 18.40 | 0.498 | 0.93 |
| Wiener, true power spectra | 19.51 | 0.497 | 2.03 |
| Blind deconvolution (20 iter.) | 10.43 | 0.094 | -7.04 |
| Constrained blind deconvolution | 17.67 | 0.440 | 0.19 |

- The inverse filter amplifies the noise without bound.
- Both Wiener results use information from the clean image (the true NSR and the true signal spectrum), so they are **oracle upper bounds**, not blind results. With the true spectra Wiener gains 2.03 dB ISNR; SSIM is the same for both variants.
- Unconstrained blind deconvolution gets worse with more iterations: PSNR 15.80 / 13.13 / 10.43 / 6.85 / 5.97 dB after 5 / 10 / 20 / 40 / 80 iterations.
- With a symmetric-PSF constraint and a Gaussian start (sigma = 3, 10 iterations) the estimated PSF correlates 0.97 with the true one (estimated sigma 2.63 vs true 1.99), but the image itself improves only marginally (+0.19 dB ISNR).

![HW5 restoration](hw5/outputs/e_restoration.png)

## Running

Requires MATLAB R2020a or newer with the **Image Processing Toolbox**. Open a folder (e.g. `hw4/`) and run its script; outputs go to `outputs/` inside that folder.

- **HW2** asks for two images (sharp-edged, then smooth).
- **HW4** asks for an RGB image; cancel to use `peppers.png`. The image used here is `hw4/input/courtyard_tree_bench.png`.
- **HW5** asks for an image; cancel to use the synthetic test image (used here).
- **HW1** and **HW3** need no input files (HW3 uses MATLAB sample images).

## Structure

```
hw1/ ... hw5/
  hwN.m        MATLAB script
  outputs/     figures (.png), tables (.csv), console log (.txt)
hw3/hw3_python_colab.ipynb   Python version of HW3
hw4/input/                   input image of HW4 (AI-generated)
```

## License

[MIT](LICENSE)
