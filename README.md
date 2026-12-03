# Hydrodynamic Instability Analysis: Experimental Extraction & Chebyshev Spectral Solver

[![MATLAB](https://img.shields.io/badge/MATLAB-R2020b%2B-orange.svg)](https://www.mathworks.com/)
[![Toolbox](https://img.shields.io/badge/Image%20Processing-Required-blue)](https://www.mathworks.com/help/images/)
[![Method](https://img.shields.io/badge/Numerical%20Methods-Chebyshev%20Collocation-purple)](#)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Status: Academic](https://img.shields.io/badge/Status-Academic%20Project-green)](#)

Academic project developed at **Universidad del Valle** (Cali, Colombia) for the *Hydrodynamic Instabilities* elective course. This repository presents a complete workflow to analyze shear flow instabilities, combining an **experimental digital image-processing pipeline** with a **theoretical spectral collocation solver** based on Chebyshev polynomials.

The project extracts the experimental spatial growth rate from high-speed footage and compares it directly against the theoretical prediction obtained by solving the linearized Rayleigh equation.

---

## 📌 Project Overview

The repository is divided into two complementary computational modules:

### 1. Experimental Module: Image Processing Pipeline
Converts high-speed footage of a water-jet instability into a quantitative spatial growth-rate measurement. It reconstructs the jet's radial profile from a calibrated frame, isolates the instability wave envelope, and extracts the experimental dimensional and non-dimensional spatial growth rate ($\alpha_i$).

### 2. Theoretical Module: Chebyshev Spectral Solver
Solves the inviscid spatial stability problem (Rayleigh equation) for a hyperbolic tangent shear layer. It uses a **Chebyshev spectral collocation method** with an infinite domain mapping to formulate a generalized eigenvalue problem ($A x = \alpha B x$). The solver computes the complex spatial wavenumber $\alpha = \alpha_r + i\alpha_i$ and isolates the dominant unstable mode.

Finally, the theoretical non-dimensional growth rate is scaled to physical dimensions to allow a **direct metric comparison with the experimental results**.

---

## 🧮 Methodology & Pipeline

### Experimental Pipeline (Image Processing)
| Phase | Operation | Key MATLAB functions |
|-------|-----------|----------------------|
| 1 | Spatial calibration (px → mm) | `ginput`, manual 10 mm reference |
| 2 | Region-of-interest cropping | `imcrop` |
| 3 | Asymmetric binarization | `imbinarize` (dual thresholds for lighting compensation) |
| 4 | Morphological cleaning | `imopen`, `imfill`, `bwareaopen` |
| 5 | Edge detection & Profile extraction | `edge(...,'Canny')`, row-wise `find` |
| 6 | Dynamic baseline subtraction | `polyfit` (2nd order) |
| 7 | Growth-rate extraction | `findpeaks`, `polyfit` (1st order on $\ln(A)$) |

### Theoretical Pipeline (Chebyshev Spectral Method)
| Phase | Operation | Mathematical / Numerical Concept |
|-------|-----------|----------------------------------|
| 1 | Domain discretization | Chebyshev-Gauss-Lobatto points on $[-1, 1]$ |
| 2 | Differentiation matrices | Chebyshev spectral differentiation ($D_\xi$) |
| 3 | Infinite domain mapping | $y = L \xi / \sqrt{1 - \xi^2}$ |
| 4 | Base flow definition | Hyperbolic tangent profile $U(y) = U_m + \Delta U \tanh(y)$ |
| 5 | Eigenvalue formulation | Generalized eigenvalue problem $A x = \alpha B x$ (Spatial Rayleigh Eq.) |
| 6 | Boundary conditions | Perturbation decay at infinity ($\phi(\pm\infty) = 0$) |
| 7 | Spectrum filtering | Isolation of the dominant unstable spatial mode |

---

## 📂 Repository Structure

```text
.
├── README.md
├── image_processing_growth_rate.m   # Module 1: Experimental extraction pipeline
├── chebyshev_stability_solver.m     # Module 2: Theoretical Chebyshev solver
├── frame_instability.png            # Input frame for Module 1 (self-contained)
├── growth_rate_fit.png              # Output: Experimental regression plot
└── eigenspectrum_plot.png           # Output: Theoretical spatial eigenspectrum
```

> **Note:** The original 240 fps source video is not included due to GitHub file-size limits. The experimental script ships in *image mode* and reads `frame_instability.png`.

---

## 🚀 Getting Started

### Prerequisites
- **MATLAB** R2020b or later
- **Image Processing Toolbox** (Required for Module 1)
- **Signal Processing Toolbox**

### Installation

```bash
git clone https://github.com/juansuazas/jet-instability-growth-rate-matlab.git
cd jet-instability-growth-rate-matlab
```

### Running the Modules

#### Module 1: Experimental Extraction
Run in the MATLAB Command Window:
```matlab
image_processing_growth_rate
```
> **Note:** This script is interactive. It will prompt you to click two points for spatial calibration and to draw a crop box around the jet.

#### Module 2: Theoretical Solver
Run in the MATLAB Command Window:
```matlab
chebyshev_stability_solver
```
> This script is fully automated. It will compute the eigenspectrum, highlight the unstable modes, and print the theoretical dimensional growth rate in the console.

---

## 🖼️ Results

### Experimental: Wave Envelope & Linear Fit
<img width="2418" height="1202" alt="Experimental Linear Growth Rate Wave" src="[https://github.com/user-attachments/assets/2d5e4953-1725-4d07-aff6-9794cdc3fdf3](https://github.com/user-attachments/assets/2d5e4953-1725-4d07-aff6-9794cdc3fdf3)" />

*Log-amplitude regression showing the extracted experimental spatial growth rate.*

### Theoretical: Spatial Eigenspectrum
<img width="890" height="735" alt="Theoretical Spatial Eigenspectrum" src="[https://github.com/user-attachments/assets/cf2c0d46-2863-4374-a43a-a09b70004b61](https://github.com/user-attachments/assets/cf2c0d46-2863-4374-a43a-a09b70004b61)" />

*Clean spatial eigenspectrum computed via Chebyshev collocation. The red dot highlights the dominant unstable mode used for the theoretical prediction.*

---

## ⚙️ Tunable Parameters

### Experimental Module
- `threshLeft` / `threshRight`: Asymmetric binarization thresholds (default: `0.82` / `0.65`).
- `x_start` / `x_end`: Linear growth-regime window in meters (default: `0.0` to `0.1` m).

### Theoretical Module
- `N`: Number of Chebyshev collocation points (default: `100`).
- `L`: Domain mapping scaling factor (default: `10.0`).
- `Um`, `dU`: Mean velocity and shear half-width for the base flow profile.
- `omega`: Real frequency for the spatial stability analysis (default: `0.22`).

---

## 📝 Notes & Limitations

- **Academic Scope:** This is a coursework project demonstrating the application of spectral methods and image processing to fluid mechanics. It is not a production-grade CFD solver.
- **Inviscid Assumption:** The theoretical solver assumes an inviscid, incompressible flow (Rayleigh equation). Viscous effects (Orr-Sommerfeld) are neglected.
- **Lighting Compensation:** The asymmetric thresholding in the experimental module is a heuristic tuned to the specific experimental setup to handle uneven lighting on the water jet.

---

## 👤 Author

**Juan David Suaza Montenegro**  
Mechanical Engineering Undergraduate — Universidad del Valle, Cali, Colombia  
📧 juansuazas@gmail.com  
🔗 [LinkedIn](https://www.linkedin.com/in/juan-d-suaza/)

