# SpEMSK: Self-Navigated Motion Detection and Spoke-Reordering MSK Dynamic Reconstruction in 3D Radial MRI

[![License: Apache 2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
[![MATLAB](https://img.shields.io/badge/MATLAB-R2025a-orange.svg)](https://www.mathworks.com/products/matlab.html)
[![Paper](https://img.shields.io/badge/Medical_Image_Analysis-2027-green.svg)](https://doi.org/10.1016/j.media.2026.104345)
[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.media.2026.104345-informational.svg)](https://doi.org/10.1016/j.media.2026.104345)

## Related Paper

This repository contains the official research demonstration code accompanying our paper entitled "A self-navigated framework for motion detection and spoke-reordering musculoskeletal dynamic reconstruction in 3D radial MRI" at *Medical Image Analysis (MedIA)*:

### **A self-navigated framework for motion detection and spoke-reordering musculoskeletal dynamic reconstruction in 3D Radial MRI**

![Graphical Abstract](Results/GA.png)
---

## Authors

**Enping Lin\*, Fatih Calakli, Musa Tunç Arslan, Giovani Schulte Farina, Simon Keith Warfield**

Boston Children's Hospital  
Harvard Medical School

\* Corresponding author: enping.lin@childrens.harvard.edu

---

## Overview

This repository provides a complete demonstration pipeline for our proposed self-navigated musculoskeletal (MSK) dynamic MRI motion sensing framework based on 3D radial sampling.

The purpose of this package is to clearly demonstrate the complete implementation procedure of the proposed framework described in our MedIA manuscript, including:

- Synthetic non-rigid MSK motion generation
- Golden-angle 3D radial trajectory generation
- Spoke-energy (SpE) motion extraction
- PCA-based motion surrogate generation and different selection
- Dynamic spoke reordering
- Motion-resolved reconstruction
- Quantitative visualization and comparison

To make the entire reconstruction workflow fully reproducible and easy to understand, we also provide our internally developed synthetic MSK motion simulation framework, which can generate different non-rigid motion patterns for evaluating motion-resolved reconstruction methods.

This package is intended to help readers clearly understand how the proposed reconstruction pipeline is implemented step-by-step.

---

## MATLAB Environment

This project was developed and tested using:

```text
MATLAB R2025a
```

## Usage

### Step 1

Open MATLAB and change the current directory to this repository folder:

```matlab
cd('Path_to_SpEMSK')
```

---

### Step 2

Run the main demonstration pipeline:

```matlab
Run_Pipeline
```

The pipeline will automatically:

- Generate synthetic non-rigid MSK motion
- Generate 3D radial trajectories
- Simulate motion-corrupted k-space data
- Extract spoke-energy motion signals
- Generate PCA motion surrogates
- Perform spoke reordering reconstruction
- Display quantitative reconstruction results

---

## Example Results

Running the pipeline will automatically generate the following figures.

---

### 1. PCA-based Motion Surrogate Signals

The figure below shows different PCA motion surrogate components extracted from the spoke-energy (SpE) signals.

![PC Signals](Results/synthetic_PCs.png)

---

### 2. Dynamic Reconstruction Comparison

The figure below shows the dynamic reconstruction comparison, including:

- Ground truth reconstruction
- Reconstruction without spoke reordering
- Reconstruction using different PCA components (PC1-PC4)

![Dynamic Reconstruction](Results/synthetic_dynamics.png)

---

## Repository Structure

```text
SpEMSK/
│
├── Helpers/                    % Helper functions
├── mirt_csp_simplify/          % Reconstruction utilities
├── Results/                    % Example output figures
├── Run_Pipeline.m              % Main demonstration pipeline
└── README.md
```

---

## Notes

- All helper functions required for reconstruction are included in this repository.
- The reconstruction utilities have been integrated into portable standalone function files for easier usage and distribution.
- This repository is provided as a research demonstration of the method described in the paper.

---


## Citation

If you use this code, please cite the following article:

Lin, E., Calakli, F., Arslan, M. T., Schulte Farina, G., & Warfield, S. K. (2027). A self-navigated framework for motion detection and spoke-reordering musculoskeletal dynamic reconstruction in 3D radial MRI. *Medical Image Analysis, 115*, 104345. https://doi.org/10.1016/j.media.2026.104345

```bibtex
@article{Lin2027SpEMSK,
  title   = {A self-navigated framework for motion detection and spoke-reordering musculoskeletal dynamic reconstruction in 3D radial {MRI}},
  author  = {Lin, Enping and Calakli, Fatih and Arslan, Musa Tunç and {Schulte Farina}, Giovani and Warfield, Simon Keith},
  journal = {Medical Image Analysis},
  volume  = {115},
  pages   = {104345},
  year    = {2027},
  month   = jan,
  doi     = {10.1016/j.media.2026.104345},
  url     = {https://doi.org/10.1016/j.media.2026.104345}
}
```

---

## License

This project is licensed under the [Apache License 2.0](LICENSE).

Third-party files included in this repository retain their original licenses:

- `mirt_csp_simplify/ir_mri_sensemap_sim.m` is extracted from the Michigan Image Reconstruction Toolbox (MIRT) by Jeff Fessler and is distributed under the MIT License (see the notice in the file).
- `Helpers/common/imxshow.m` is by W. Scott Hoge and is distributed under the terms of the NCIGT Fast Imaging Library.
