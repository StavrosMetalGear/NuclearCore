# NuclearCore

**Interactive Nuclear & Particle Physics Simulation Suite**

A C++17 desktop application featuring 50 interactive nuclear and particle physics simulations with real-time plotting, parameter tuning, and CSV data export. Built with Dear ImGui, ImPlot, and OpenGL.

![C++17](https://img.shields.io/badge/C%2B%2B-17-blue.svg)
![CMake](https://img.shields.io/badge/CMake-3.15%2B-green.svg)
![License](https://img.shields.io/badge/License-MIT-yellow.svg)
![Platform](https://img.shields.io/badge/Platform-Windows%20%7C%20Linux-lightgrey.svg)

---

## Overview

NuclearCore is an educational and research-oriented tool that brings nuclear and particle physics to life through interactive computation and visualization. Each of the 50 simulations is backed by established theoretical models — from the Semi-Empirical Mass Formula to Monte Carlo particle transport — with all physics computations performed in real time.

### Key Features

- **50 physics simulations** spanning nuclear structure, radioactive decay, nuclear reactions, particle physics, and applications
- **Real-time interactive plots** via ImPlot with adjustable parameters
- **CSV data export** for every simulation for further analysis
- **C API** (`nuclear_c_api.h`) for embedding the physics engine in other languages (Python, C#, etc.)
- **Standalone physics library** (`NuclearPhysics`) with no GUI dependencies
- **Precompiled headers** and optimized build for fast iteration

---

## Simulations

### Nuclear Structure (1–12)

| #  | Simulation | Key Physics |
|----|-----------|-------------|
| 1  | Liquid Drop Model (SEMF) | Binding energy, mass excess, separation energies, drip lines |
| 2  | Shell Model | Magic numbers, spin-orbit splitting, single-particle levels |
| 3  | Nuclear Binding Energy Curve | B/A vs A, most stable isobars, valley of stability |
| 4  | Nuclear Radii & Charge Distribution | R = r₀A^(1/3), Woods-Saxon density, form factors |
| 5  | Fermi Gas Model | Fermi energy, kinetic energy density, symmetry energy |
| 6  | Woods-Saxon Potential | Potential shape, bound states, eigenvalues |
| 7  | Nuclear Spin & Magnetic Moments | Schmidt lines, g-factors, magnetic dipole moments |
| 8  | Isospin Formalism | Isospin multiplets, mirror nuclei, Clebsch-Gordan coefficients |
| 9  | Nuclear Deformation | Quadrupole moment, β₂ deformation, Nilsson diagram |
| 10 | Pairing Energy | Even-odd mass difference, BCS pairing gap |
| 11 | Nuclear Level Density | Bethe formula, constant temperature model, back-shifted Fermi gas |
| 12 | Nuclear Moments | Electric quadrupole, reduced transition probabilities |

### Radioactive Decay (13–22)

| #  | Simulation | Key Physics |
|----|-----------|-------------|
| 13 | Alpha Decay | Gamow model, Geiger-Nuttall law, half-life systematics |
| 14 | Beta Decay (Fermi Theory) | ft values, Kurie plots, Fermi/Gamow-Teller transitions |
| 15 | Gamma Decay | Weisskopf estimates, internal conversion, multipole radiation |
| 16 | Decay Chains | Bateman equations, secular/transient equilibrium |
| 17 | Radiocarbon Dating | ¹⁴C decay, age calculation, calibration curves |
| 18 | Neutron Activation | Activation equation, saturation activity, isotope production |
| 19 | Nuclear Isomers | Isomeric states, transition rates, Weisskopf units |
| 20 | Double Beta Decay | 2νββ rate, Majorana mass sensitivity, nuclear matrix elements |
| 21 | Proton/Neutron Drip Lines | Separation energy systematics, particle stability |
| 22 | Exotic Decay Modes | Proton emission, cluster radioactivity, spontaneous fission |

### Nuclear Reactions (23–32)

| #  | Simulation | Key Physics |
|----|-----------|-------------|
| 23 | Cross Sections & Breit-Wigner | Resonance shape, partial widths, compound nucleus |
| 24 | Compound Nucleus Model | Hauser-Feshbach, evaporation spectra |
| 25 | Direct Reactions | DWBA form factor, stripping/pickup, angular distributions |
| 26 | Nuclear Fission | Barrier, mass distribution, energy release, prompt neutrons |
| 27 | Nuclear Fusion | Coulomb barrier, Gamow peak, reaction rate, Lawson criterion |
| 28 | Stellar Nucleosynthesis (pp chain) | pp-I/II/III rates, solar neutrino flux |
| 29 | CNO Cycle | Cycle rates, temperature dependence, equilibrium abundances |
| 30 | r-Process Nucleosynthesis | Neutron capture path, waiting points, abundance peaks |
| 31 | Spallation | Cascade model, fragment distribution, thin-target yields |
| 32 | Nuclear Reaction Q-Values | Kinematics, threshold energy, CM transformation |

### Particle Physics (33–42)

| #  | Simulation | Key Physics |
|----|-----------|-------------|
| 33 | Relativistic Kinematics | 4-vectors, invariant mass, Lorentz boosts, rapidity |
| 34 | Mandelstam Variables | s, t, u channels, crossing symmetry |
| 35 | Rutherford & Mott Scattering | Differential cross section, form factors, nuclear size |
| 36 | Deep Inelastic Scattering | Structure functions F₁ F₂, Bjorken x, Callan-Gross |
| 37 | Quark Model | Hadron masses, magnetic moments, SU(3) flavor |
| 38 | CKM Matrix | Wolfenstein parametrization, unitarity triangle, CP violation |
| 39 | Neutrino Oscillations | 2/3-flavor mixing, survival probability, MSW effect |
| 40 | Higgs Mechanism (Toy Model) | Mexican hat potential, VEV, mass generation |
| 41 | Running Coupling Constants | QED/QCD beta functions, asymptotic freedom |
| 42 | QED Tree-Level Cross Sections | e⁺e⁻→μ⁺μ⁻, Compton, Bhabha, Møller |

### Applications & Advanced (43–50)

| #  | Simulation | Key Physics |
|----|-----------|-------------|
| 43 | Nuclear Reactor Physics | Four-factor formula, criticality, neutron lifecycle |
| 44 | Neutron Moderation & Diffusion | Slowing-down, diffusion equation, migration length |
| 45 | Dosimetry | Absorbed dose, kerma, LET, quality factors |
| 46 | Bethe-Bloch Stopping Power | Energy loss dE/dx, Bragg peak, range, straggling |
| 47 | Cherenkov Radiation | Threshold energy, cone angle, photon yield |
| 48 | Synchrotron Radiation | Critical frequency, power spectrum, angular distribution |
| 49 | Cosmic Ray Showers | Heitler model, shower maximum, lateral distribution |
| 50 | Monte Carlo Particle Transport | Random walk, mean free path, exponential attenuation |

---

## Architecture

```
NuclearCore/
├── CMakeLists.txt              # Build configuration
├── CMakePresets.json           # CMake presets (x64-Debug)
├── main.cpp                    # Application entry point (GLFW + OpenGL setup)
├── GuiApp.h / GuiApp.cpp      # ImGui GUI — 50 render functions, plot system
├── NuclearSystem.h / .cpp      # Physics engine — all 50 simulations + CSV export
├── NumericalSolverNuc.h / .cpp # PDE solvers (Woods-Saxon, Schrödinger equation)
├── NuclearConstants.h          # Physical constants (ħ, masses, SEMF coefficients)
├── NuclearExport.h             # DLL export macro (NUC_API)
├── nuclear_c_api.h / .cpp      # C-compatible API (opaque handle pattern)
├── pch.h                       # Precompiled header (MSVC)
└── deps/                       # Third-party dependencies
    ├── glfw/                   # GLFW 3.4 (windowing)
    ├── imgui/                  # Dear ImGui v1.91.8 (GUI)
    └── implot/                 # ImPlot v0.16 (plotting)
```

### Component Diagram

```
┌───────────────────────────────────────────────────┐
│                   NuclearCore.exe                  │
│  ┌─────────────┐  ┌────────────┐  ┌────────────┐ │
│  │   GuiApp    │  │  ImPlot    │  │   ImGui    │ │
│  │  (50 sims)  │──│ (plotting) │──│   (GUI)    │ │
│  └──────┬──────┘  └────────────┘  └─────┬──────┘ │
│         │                               │        │
│  ┌──────▼─────────────────────────────────────┐  │
│  │           NuclearPhysics.lib                │  │
│  │  ┌──────────────┐  ┌────────────────────┐  │  │
│  │  │NuclearSystem │  │NumericalSolverNuc  │  │  │
│  │  │ (50 compute) │  │ (eigenvalue solver)│  │  │
│  │  │ (50 export)  │  │ (Woods-Saxon)      │  │  │
│  │  └──────────────┘  └────────────────────┘  │  │
│  │  ┌──────────────┐  ┌────────────────────┐  │  │
│  │  │NuclearConst  │  │  nuclear_c_api     │  │  │
│  │  │ (constants)  │  │  (C wrappers)      │  │  │
│  │  └──────────────┘  └────────────────────┘  │  │
│  └────────────────────────────────────────────┘  │
└───────────────────────────────────────────────────┘
```

---

## Building

### Prerequisites

- **C++17 compiler** (MSVC 2019+, GCC 9+, or Clang 10+)
- **CMake 3.15+**
- **OpenGL** (system-provided)
- **Git** (for initial dependency setup)

### Build Instructions

```bash
# Clone the repository
git clone https://github.com/StavrosMetalGear/NuclearCore.git
cd NuclearCore

# Configure and build
cmake --preset x64-Debug
cmake --build out/build/x64-Debug

# Run the application
./out/build/x64-Debug/NuclearCore
```

### Visual Studio

Open the folder directly in Visual Studio 2022+ — it will auto-detect `CMakePresets.json` and configure the project. Select the **x64-Debug** preset and build.

### Build Targets

| Target | Type | Description |
|--------|------|-------------|
| `NuclearPhysics` | Static Library | Physics engine (no GUI deps) |
| `NuclearCore` | Executable | Full GUI application |

---

## Usage

### GUI Application

1. Launch `NuclearCore.exe`
2. Use the **sidebar** to select a simulation (1–50)
3. Adjust **Z** (protons) and **A** (mass number) in the sidebar
4. Tune simulation-specific parameters in the main panel
5. Click **Compute** to run the calculation and view the plot
6. Click **Export CSV** to save data for external analysis

Each simulation includes a collapsible **Theory** section explaining the physics background.

### C API

The physics engine can be used from C or any language with C FFI:

```c
#include "nuclear_c_api.h"

NP_Handle h = np_create();

// Binding energy of Fe-56
double BE = np_binding_energy_semf(h, 26, 56);
printf("B(Fe-56) = %.2f MeV\n", BE);

// Alpha decay half-life
double t12 = np_alpha_half_life(h, 92, 238, 4.27);
printf("t1/2(U-238) = %.3e s\n", t12);

// Export data to CSV
np_export_semf_csv(h, "semf_data.csv", 260);

np_destroy(h);
```

### Using the Physics Library Directly (C++)

```cpp
#include "NuclearSystem.h"

NuclearSystem nuc;

// Compute SEMF binding energy curve
std::vector<double> A_vals, BA_vals;
nuc.computeSEMFvsA(260, A_vals, BA_vals);

// Compute Bethe-Bloch stopping power for protons in aluminum
std::vector<double> energy, dEdx;
nuc.computeBetheBloch(1, 938.272, 13, 26.98, 166.0, energy, dEdx);

// Export results
nuc.exportBetheBlochCSV("stopping_power.csv", 1, 938.272, 13, 26.98);
```

---

## Physical Constants

All constants are defined in `NuclearConstants.h` under the `NucConst` namespace:

| Constant | Value | Unit | Description |
|----------|-------|------|-------------|
| `hbar_MeV_fm` | 197.327 | MeV·fm | ħc |
| `m_p_MeV` | 938.272 | MeV/c² | Proton mass |
| `m_n_MeV` | 939.565 | MeV/c² | Neutron mass |
| `m_e_MeV` | 0.511 | MeV/c² | Electron mass |
| `alpha_em` | 1/137.036 | — | Fine-structure constant |
| `r0_fm` | 1.2 | fm | Nuclear radius parameter |
| `aV, aS, aC, aA, aP` | 15.56, 17.23, 0.7, 23.285, 12.0 | MeV | SEMF coefficients |

---

## CSV Export Format

All simulations export data as comma-separated values. Example output for the SEMF binding energy curve:

```csv
A,B/A (MeV)
1,0.000
2,1.112
3,2.573
...
```

Files are written to the current working directory with descriptive filenames.

---

## Dependencies

| Library | Version | Purpose |
|---------|---------|---------|
| [Dear ImGui](https://github.com/ocornut/imgui) | v1.91.8 | Immediate-mode GUI framework |
| [ImPlot](https://github.com/epezent/implot) | v0.16 | 2D plotting for ImGui |
| [GLFW](https://github.com/glfw/glfw) | 3.4 | Windowing and OpenGL context |
| OpenGL | 3.3+ | GPU-accelerated rendering |

All dependencies are included in the `deps/` directory — no package manager required.

---

## References

- Krane, K.S. — *Introductory Nuclear Physics* (Wiley, 1988)
- Wong, S.S.M. — *Introductory Nuclear Physics* (Wiley, 2004)
- Griffiths, D. — *Introduction to Elementary Particles* (Wiley, 2008)
- Particle Data Group — [PDG Review of Particle Physics](https://pdg.lbl.gov/)
- NNDC — [National Nuclear Data Center](https://www.nndc.bnl.gov/)
- Bohr, A. & Mottelson, B.R. — *Nuclear Structure* (World Scientific, 1998)
- Heyde, K. — *Basic Ideas and Concepts in Nuclear Physics* (CRC Press, 2004)
- Leo, W.R. — *Techniques for Nuclear and Particle Physics Experiments* (Springer, 1994)

---

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.

---

## Author

**Stavros** — [GitHub](https://github.com/StavrosMetalGear)
