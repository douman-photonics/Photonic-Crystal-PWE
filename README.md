# 2D Photonic Crystal Simulation Using Plane Wave Expansion (PWE)

## Overview

This project implements the Plane Wave Expansion (PWE) method in MATLAB to calculate the photonic band structure of a two-dimensional photonic crystal consisting of a square lattice of high-index dielectric rods embedded in air.

The simulation solves the generalized eigenvalue problem derived from Maxwell's equations and calculates the normalized photonic frequencies along the high-symmetry path of the first Brillouin zone.

The project also includes photonic band gap analysis and a numerical density of states (DOS) calculation based on the sampled band frequencies.

## Physical Model

The photonic crystal consists of circular dielectric rods arranged in a square lattice.

| Parameter | Value |
|---|---:|
| Lattice constant (\(a\)) | 1.0 |
| Rod radius (\(r\)) | 0.2a |
| Rod refractive index | 3.4 |
| Background refractive index | 1.0 |
| Filling fraction | 0.125664 |
| Plane-wave truncation (\(M\)) | 8 |
| Number of plane waves | 289 |
| Number of calculated bands | 10 |

The dielectric rods are assumed to be embedded in a homogeneous air background.

## Methodology

The simulation uses the Plane Wave Expansion (PWE) method to solve the frequency-domain Maxwell eigenvalue problem.

The dielectric function is expanded in a Fourier series, and its Fourier coefficients are used to construct the dielectric matrix.

The resulting generalized eigenvalue problem is:

$$
A\mathbf{E}=\lambda B\mathbf{E}
$$

where \(A\) is the diagonal wave-vector matrix, \(B\) is the dielectric matrix, and \(\lambda\) is related to the normalized frequency by:

$$
\lambda=\left(\frac{\omega a}{2\pi c}\right)^2
$$

The eigenvalue problem is solved at each wave vector along the high-symmetry path:

$$
\Gamma \rightarrow X \rightarrow M \rightarrow \Gamma
$$

## Simulation Outputs

The MATLAB implementation provides:

- Photonic band structure calculation.
- Generalized eigenvalue analysis.
- Photonic band gap identification.
- Band gap width and relative gap calculation.
- Eigenvector storage for the calculated photonic modes.
- Numerical density of states estimation.
- Combined visualization of the band structure and DOS.

## Numerical Results

The first photonic band gap obtained from the current simulation is approximately:

| **Quantity** | **Value** |
|---|---:|
| Lower band edge | 0.285631 |
| Upper band edge | 0.420763 |
| Absolute gap width | 0.135132 |
| Relative gap width | 38.26% |


All frequencies are expressed in normalized units:

$$
\frac{\omega a}{2\pi c}
$$

The reported band gap corresponds to the frequency interval between the first and second bands along the sampled high-symmetry path.

## Simulation Results

The calculated photonic band structure and the corresponding density of states are shown below:


![Photonic Band Structure and Density of States](Results/band_structure_dos.png)


## Requirements

- MATLAB
- No external MATLAB toolboxes are required for the main implementation.

## How to Run

1. Clone or download this repository.
2. Open MATLAB.
3. Navigate to the project directory.
4. Run:

```matlab
photonic_crystal_pwe
```

The program calculates the photonic band structure, analyzes the band gaps, estimates the DOS, and generates the corresponding plots.

## Project Structure

```text
Photonic-Crystal-PWE/
│
├── photonic_crystal_pwe.m
├── README.md
├── results/
│   └── band_structure_dos.png
└── LICENSE
```

## Author

**Douman**  
PhD Student in Photonics  
University of Tabriz

Research Interests: Photonic Crystals, Nonlinear Optics, Excitonic Physics, and Scientific Computing.

## Reference

The theoretical framework and Plane Wave Expansion methodology used in this project are based on:
K. Sakoda, *Optical Properties of Photonic Crystals*, 2nd Edition, Springer, 2005.
