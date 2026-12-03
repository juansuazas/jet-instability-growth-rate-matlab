# Spectral Analysis of Hydrodynamic Instabilities using Chebyshev Polynomials

[![MATLAB](https://img.shields.io/badge/MATLAB-R2023a-orange.svg)](https://www.mathworks.com/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Status: Academic](https://img.shields.io/badge/Status-Academic%20Project-blue)](#)

Academic project developed at **Universidad del Valle** (Colombia) as part of the
*Hydrodynamic Instabilities* elective course. The repository implements a spectral
analysis pipeline based on **Chebyshev polynomial expansions**, combined with a
digital image processing module to extract meaningful frames from high-speed
footage of a water jet instability experiment.

---

## 📌 Description

High-speed videos of hydrodynamic instabilities (e.g., Kelvin–Helmholtz or
Rayleigh–Taylor type) require robust numerical techniques to extract the dominant
growth rates and wave numbers of the instability. This project:

1. Loads a representative frame from a high-speed video (240 fps) or directly from
   a pre-extracted image.
2. Applies digital image processing to isolate the instability region.
3. Performs a spectral analysis using **Chebyshev polynomial approximations** to
   characterize the dominant modes of the flow.

The implementation is self-contained: the repository includes a sample frame so
the code can be executed without the original video file.

---

## 🧮 Methodology

| Step | Technique | Tool |
|------|-----------|------|
| Input | Frame extraction / image loading | `imread` (MATLAB) |
| Pre-processing | Grayscale conversion, ROI selection, normalization | MATLAB Image Processing Toolbox |
| Spectral analysis | Chebyshev polynomial expansion | Custom MATLAB implementation |
| Post-processing | Mode identification and visualization | MATLAB plotting |

Chebyshev polynomials are used as basis functions due to their superior
approximation properties on bounded intervals and their clustering behavior near
boundaries, which is particularly useful for resolving sharp gradients in
hydrodynamic stability problems.

---

## 📂 Repository Structure
