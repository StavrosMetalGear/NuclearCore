# NuclearCore Documentation

## Table of Contents

1. [Getting Started](#getting-started)
2. [Architecture Overview](#architecture-overview)
3. [Physics Engine API](#physics-engine-api)
4. [GUI System](#gui-system)
5. [Numerical Solvers](#numerical-solvers)
6. [C API Reference](#c-api-reference)
7. [Simulation Details](#simulation-details)
8. [Adding New Simulations](#adding-new-simulations)
9. [Build Configuration](#build-configuration)
10. [Troubleshooting](#troubleshooting)

---

## Getting Started

### Quick Start

```bash
git clone https://github.com/StavrosMetalGear/NuclearCore.git
cd NuclearCore
cmake --preset x64-Debug
cmake --build out/build/x64-Debug
./out/build/x64-Debug/NuclearCore
```

### System Requirements

| Requirement | Minimum |
|-------------|---------|
| C++ Standard | C++17 |
| CMake | 3.15 |
| OpenGL | 3.3 |
| RAM | 256 MB |
| Disk | 200 MB (including dependencies) |

---

## Architecture Overview

NuclearCore follows a clean separation between physics computation and visualization:

```
                    ┌──────────────┐
                    │   main.cpp   │
                    │ (GLFW loop)  │
                    └──────┬───────┘
                           │
                    ┌──────▼───────┐
                    │   GuiApp     │  ← ImGui/ImPlot rendering
                    │  render()    │
                    └──────┬───────┘
                           │ calls
                    ┌──────▼───────┐
                    │NuclearSystem │  ← Physics computations
                    │  compute*()  │
                    │  export*()   │
                    └──────┬───────┘
                           │ uses
              ┌────────────┼────────────┐
              │            │            │
    ┌─────────▼──┐  ┌─────▼──────┐  ┌──▼──────────┐
    │NucConst    │  │Numerical   │  │nuclear_c_api│
    │(constants) │  │SolverNuc   │  │(C wrappers) │
    └────────────┘  └────────────┘  └─────────────┘
```

### File Responsibilities

| File | Responsibility |
|------|---------------|
| `main.cpp` | GLFW window creation, OpenGL context, ImGui/ImPlot initialization, main render loop |
| `GuiApp.h/.cpp` | All 50 simulation UI panels, sidebar navigation, plot rendering, parameter management |
| `NuclearSystem.h/.cpp` | Physics engine — 50 compute methods + 50 CSV export methods |
| `NumericalSolverNuc.h/.cpp` | PDE solvers for Schrödinger equation, eigenvalue problems |
| `NuclearConstants.h` | Physical constants: masses, coupling constants, SEMF coefficients |
| `NuclearExport.h` | `NUC_API` macro for DLL/static library export control |
| `nuclear_c_api.h/.cpp` | C-compatible wrappers using opaque `NP_Handle` pattern |
| `pch.h` | Precompiled header (MSVC optimization) |

---

## Physics Engine API

### NuclearSystem Class

The central physics class. All methods are `const`-correct and thread-safe for read operations.

#### Pattern

Every simulation follows the same three-method pattern:

```cpp
// 1. Scalar computation (single value)
double result = nuc.bindingEnergySEMF(Z, A);

// 2. Vector computation (curves/distributions)
std::vector<double> x, y;
nuc.computeSEMFvsA(260, x, y);

// 3. CSV export
nuc.exportSEMFCSV("output.csv", 260);
```

#### Nuclear Structure Methods (Sims 1–12)

```cpp
// Sim 1: Liquid Drop Model / SEMF
double bindingEnergySEMF(int Z, int A) const;
double massExcess(int Z, int A) const;
void   computeSEMFvsA(int Amax, vector<double>& xA, vector<double>& yBA) const;
void   computeSeparationEnergy(int Z, int Amax, vector<double>& xA,
           vector<double>& ySn, vector<double>& ySp) const;
void   computeDripLine(int Zmax, vector<double>& xZ,
           vector<double>& yNn, vector<double>& yNp) const;
void   exportSEMFCSV(const string& fn, int Amax = 260) const;

// Sim 2: Shell Model
void   computeShellLevels(double V0, double kappa, int nMax,
           vector<double>& xIdx, vector<double>& yE, vector<string>& labels) const;
void   exportShellModelCSV(const string& fn) const;

// Sim 3: Binding Energy Curve
void   computeBindingCurve(vector<double>& xA, vector<double>& yBA) const;
void   computeStableIsobars(int A, vector<double>& xZ, vector<double>& yBE) const;
void   exportBindingCurveCSV(const string& fn) const;

// Sim 4: Nuclear Radii
double nuclearRadius(int A) const;
void   computeChargeDensity(int A, vector<double>& xR, vector<double>& yRho) const;
void   computeFormFactor(int A, double qmax, vector<double>& xQ, vector<double>& yF) const;
void   exportNuclearRadiiCSV(const string& fn, int A) const;

// Sim 5: Fermi Gas Model
double fermiEnergy(int A) const;
double symmetryEnergy(int Z, int A) const;
void   computeFermiGas(int Z, int A, vector<double>& xR, vector<double>& yDensity) const;
void   exportFermiGasCSV(const string& fn, int Z, int A) const;

// Sim 6: Woods-Saxon Potential
void   computeWoodsSaxonShape(int A, double V0, double a0,
           vector<double>& xR, vector<double>& yV) const;
void   exportWoodsSaxonCSV(const string& fn, int A, double V0, double a0) const;

// Sim 7: Nuclear Spin & Magnetic Moments
void   computeSchmidtLines(int jMax, vector<double>& xJ_p,
           vector<double>& yMu_p_plus, vector<double>& yMu_p_minus,
           vector<double>& xJ_n, vector<double>& yMu_n_plus,
           vector<double>& yMu_n_minus) const;
void   exportSchmidtCSV(const string& fn) const;

// Sim 8: Isospin Formalism
void   computeMirrorNucleiBindingDiff(int Amax, vector<double>& xA, vector<double>& yDelta) const;
void   exportIsospinCSV(const string& fn) const;

// Sim 9: Nuclear Deformation
double quadrupoleMoment(int Z, int A, double beta2) const;
void   computeNilssonLevels(double betaMax, int nMax,
           vector<double>& xBeta, vector<vector<double>>& yLevels) const;
void   exportNilssonCSV(const string& fn) const;

// Sim 10: Pairing Energy
double pairingDelta(int A) const;
void   computePairingOddEven(int Zmax, vector<double>& xZ,
           vector<double>& yEE, vector<double>& yOO) const;
void   exportPairingCSV(const string& fn) const;

// Sim 11: Nuclear Level Density
double levelDensityBethe(int A, double E) const;
void   computeLevelDensity(int A, double Emax,
           vector<double>& xE, vector<double>& yRho) const;
void   exportLevelDensityCSV(const string& fn, int A) const;

// Sim 12: Nuclear Moments
void   computeTransitionRates(int Lmax, int A,
           vector<double>& xL, vector<double>& yEL, vector<double>& yML) const;
void   exportNuclearMomentsCSV(const string& fn, int A) const;
```

#### Radioactive Decay Methods (Sims 13–22)

```cpp
// Sim 13: Alpha Decay
double alphaHalfLife(int Z, int A, double Qalpha) const;
void   computeGeigerNuttall(int Z, vector<double>& xQ, vector<double>& yLogT) const;
void   exportAlphaDecayCSV(const string& fn, int Z) const;

// Sim 14: Beta Decay
void   computeBetaSpectrum(int Z, double E0, vector<double>& xE, vector<double>& yN) const;
void   computeKuriePlot(int Z, double E0, vector<double>& xE, vector<double>& yK) const;
void   exportBetaDecayCSV(const string& fn, int Z, double E0) const;

// Sim 15: Gamma Decay
double weisskopfRate(int L, bool isElectric, int A, double Egamma) const;
double internalConversionCoeff(int Z, int L, double Egamma) const;
void   computeGammaSpectrum(int A, double Emax,
           vector<double>& xE, vector<double>& yEL, vector<double>& yML) const;
void   exportGammaDecayCSV(const string& fn, int A) const;

// Sim 16: Decay Chains
void   computeDecayChain(double lambda1, double lambda2, double N10, double tmax,
           vector<double>& xT, vector<double>& yN1, vector<double>& yN2,
           vector<double>& yN3) const;
void   exportDecayChainCSV(const string& fn, double lam1, double lam2) const;

// Sim 17: Radiocarbon Dating
double radiocarbonAge(double ratio) const;
void   computeDecayCurve14C(double tmax, vector<double>& xT, vector<double>& yR) const;
void   exportRadiocarbonCSV(const string& fn) const;

// Sim 18: Neutron Activation
void   computeActivation(double sigma, double phi, double lambda, double tmax,
           vector<double>& xT, vector<double>& yA) const;
void   exportActivationCSV(const string& fn, double sigma, double phi, double lambda) const;

// Sim 19: Nuclear Isomers
void   computeIsomerRates(int A, double Emax,
           vector<double>& xE, vector<double>& yRate) const;
void   exportIsomerCSV(const string& fn, int A) const;

// Sim 20: Double Beta Decay
void   computeDoubleBetaRate(double Gphase, double NME, double mBBmax,
           vector<double>& xM, vector<double>& yT) const;
void   exportDoubleBetaCSV(const string& fn) const;

// Sim 21: Drip Lines
void   computeFullDripLine(int Zmax, vector<double>& xZ,
           vector<double>& yN_neutron, vector<double>& yN_proton) const;
void   exportDripLineCSV(const string& fn, int Zmax) const;

// Sim 22: Exotic Decays
void   computeClusterDecaySystematics(int Zparent,
           vector<double>& xAcluster, vector<double>& yLogT) const;
void   exportExoticDecayCSV(const string& fn, int Zparent) const;
```

#### Nuclear Reactions Methods (Sims 23–32)

```cpp
// Sim 23: Breit-Wigner
void   computeBreitWigner(double E0, double Gamma, double GA, double GB,
           double J, double s1, double s2,
           vector<double>& xE, vector<double>& ySigma) const;
void   exportBreitWignerCSV(const string& fn, double E0, double Gamma) const;

// Sim 24: Compound Nucleus
void   computeEvaporationSpectrum(double T_MeV, double Emax,
           vector<double>& xE, vector<double>& yY) const;
void   exportCompoundNucleusCSV(const string& fn, double T_MeV) const;

// Sim 25: Direct Reactions
void   computeDWBAAngularDist(int L, double k, double R,
           vector<double>& xTheta, vector<double>& yDsDo) const;
void   exportDirectReactionCSV(const string& fn, int L, double k, double R) const;

// Sim 26: Nuclear Fission
void   computeFissionBarrier(int Zmax, vector<double>& xZ, vector<double>& yBf) const;
void   computeFissionMassDistribution(int Af, double sigma,
           vector<double>& xA, vector<double>& yY) const;
void   exportFissionCSV(const string& fn, int Af) const;

// Sim 27: Nuclear Fusion
void   computeFusionRate(int Z1, int Z2, double A1, double A2,
           double S0, double Tmax,
           vector<double>& xT, vector<double>& yRate) const;
void   exportFusionCSV(const string& fn, int Z1, int Z2, double A1, double A2) const;

// Sim 28: pp Chain
void   computePPChainRate(double Tmax, vector<double>& xT, vector<double>& yEps) const;
void   exportPPChainCSV(const string& fn) const;

// Sim 29: CNO Cycle
void   computeCNORate(double Tmax, vector<double>& xT, vector<double>& yEps) const;
void   exportCNOCycleCSV(const string& fn) const;

// Sim 30: r-Process
void   computerProcessPath(double T9, double nn,
           vector<double>& xN, vector<double>& yZ) const;
void   exportRProcessCSV(const string& fn, double T9, double nn) const;

// Sim 31: Spallation
void   computeSpallationFragments(int At, double Ebeam,
           vector<double>& xA, vector<double>& ySigma) const;
void   exportSpallationCSV(const string& fn, int At, double Ebeam) const;

// Sim 32: Q-Values
double qValue(int Z1,int A1,int Z2,int A2,int Z3,int A3,int Z4,int A4) const;
double thresholdEnergy(double Q, double mProj, double mTgt) const;
void   exportQValueCSV(const string& fn) const;
```

#### Particle Physics Methods (Sims 33–42)

```cpp
// Sim 33: Relativistic Kinematics
void   computeLorentzBoost(double mass, double Emax,
           vector<double>& xE, vector<double>& yGamma, vector<double>& yBeta) const;
void   exportKinematicsCSV(const string& fn, double mass) const;

// Sim 34: Mandelstam Variables
void   computeMandelstam(double m1, double m2, double m3, double m4, double sMax,
           vector<double>& xS, vector<double>& yT, vector<double>& yU) const;
void   exportMandelstamCSV(const string& fn, double m1, double m2) const;

// Sim 35: Rutherford & Mott Scattering
void   computeRutherford(int Z1, int Z2, double E_MeV,
           vector<double>& xTheta, vector<double>& yDsDo) const;
void   exportRutherfordCSV(const string& fn, int Z1, int Z2, double E) const;

// Sim 36: Deep Inelastic Scattering
void   computeStructureFunctions(vector<double>& xBj, vector<double>& yF2) const;
void   exportDISCSV(const string& fn) const;

// Sim 37: Quark Model
void   computeHadronMassFormula(vector<string>& names, vector<double>& masses) const;
void   exportQuarkModelCSV(const string& fn) const;

// Sim 38: CKM Matrix
void   computeUnitarityTriangle(vector<double>& xRe, vector<double>& yIm) const;
void   exportCKMMatrixCSV(const string& fn) const;

// Sim 39: Neutrino Oscillations
void   computeNeutrinoOscillation(double dm2, double sin2th, double L_km, double Emax,
           vector<double>& xE, vector<double>& yP) const;
void   exportNeutrinoCSV(const string& fn, double dm2, double sin2th, double L_km) const;

// Sim 40: Higgs Mechanism
void   computeHiggsPotential(double mu2, double lambda_h,
           vector<double>& xPhi, vector<double>& yV) const;
void   exportHiggsCSV(const string& fn, double mu2, double lambda_h) const;

// Sim 41: Running Coupling Constants
void   computeRunningAlphaQED(double Qmax, vector<double>& xQ, vector<double>& yAlpha) const;
void   computeRunningAlphaQCD(double LambdaQCD, double Qmax,
           vector<double>& xQ, vector<double>& yAlpha) const;
void   exportRunningCouplingCSV(const string& fn) const;

// Sim 42: QED Cross Sections
void   computeEEtoMuMu(double sMax, vector<double>& xS, vector<double>& ySigma) const;
void   exportQEDCrossSectionCSV(const string& fn) const;
```

#### Applications Methods (Sims 43–50)

```cpp
// Sim 43: Reactor Physics
double fourFactorFormula(double eta, double f, double p, double eps) const;
void   computeReactorTransient(double keff, double lNeutron, double tmax,
           vector<double>& xT, vector<double>& yN) const;
void   exportReactorCSV(const string& fn, double keff, double lNeutron) const;

// Sim 44: Neutron Moderation
double moderationXi(double A_mass) const;
void   computeNeutronSlowingDown(double A_mass, double E0, double Eth,
           vector<double>& xCol, vector<double>& yE) const;
void   exportModerationCSV(const string& fn, double A_mass) const;

// Sim 45: Dosimetry
void   computeDoseBuildup(double mu, double xmax, double B,
           vector<double>& xD, vector<double>& yDose) const;
void   exportDosimetryCSV(const string& fn, double mu) const;

// Sim 46: Bethe-Bloch
void   computeBetheBloch(int Zp, double mp, int Zt, double At, double I_eV,
           vector<double>& xE, vector<double>& yDeDx) const;
void   exportBetheBlochCSV(const string& fn, int Zp, double mp, int Zt, double At) const;

// Sim 47: Cherenkov Radiation
double cherenkovAngle(double beta, double n) const;
void   computeCherenkovSpectrum(double beta, double n, double lambdaMin, double lambdaMax,
           vector<double>& xL, vector<double>& ydNdL) const;
void   exportCherenkovCSV(const string& fn, double beta, double n) const;

// Sim 48: Synchrotron Radiation
void   computeSynchrotronSpectrum(double gamma, double B,
           vector<double>& xOmega, vector<double>& yP) const;
void   exportSynchrotronCSV(const string& fn, double gamma, double B) const;

// Sim 49: Cosmic Ray Showers
void   computeShowerProfile(double E0, double X0,
           vector<double>& xDepth, vector<double>& yN) const;
void   exportShowerCSV(const string& fn, double E0, double X0) const;

// Sim 50: Monte Carlo Transport
void   runSimpleMC(int nParticles, double SigmaT, double xmax,
           vector<double>& xPos, vector<double>& yFluence) const;
void   computeExponentialAttenuation(double SigmaT, double xmax,
           vector<double>& xX, vector<double>& yI) const;
void   exportMonteCarloCSV(const string& fn, int nParticles, double SigmaT) const;
```

---

## GUI System

### Rendering Pattern

Every `renderSimNN()` function follows this pattern:

```cpp
void GuiApp::renderSim01() {
    ImGui::Text("Simulation 01: Liquid Drop Model (SEMF)");
    ImGui::Separator();

    // 1. Theory section
    if (ImGui::CollapsingHeader("Theory: Semi-Empirical Mass Formula")) {
        ImGui::TextWrapped("The SEMF models ...");
    }

    // 2. Mode selection (if applicable)
    static int mode = 0;
    ImGui::Combo("Mode##Sim01", &mode, "B/A vs A\0Separation Energy\0Drip Lines\0");

    // 3. Parameters (static for persistence)
    static int Amax = 260;
    ImGui::InputInt("A max##Sim01", &Amax);

    // 4. Compute button
    if (ImGui::Button("Compute##Sim01")) {
        clearPlot();
        std::vector<double> x, y;
        nuc.computeSEMFvsA(Amax, x, y);
        addCurve("B/A (MeV)", x, y);

        std::ostringstream oss;
        oss << "Points: " << x.size();
        resultText = oss.str();
        plotTitle  = "SEMF Binding Energy";
        plotXLabel = "A";
        plotYLabel = "B/A (MeV)";
    }

    // 5. Export button
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim01")) {
        nuc.exportSEMFCSV("semf_data.csv", Amax);
    }
}
```

### Plot System

```cpp
void clearPlot();                                              // Remove all curves
void addCurve(const string& label, const vector<double>& x,   // label is FIRST arg
              const vector<double>& y);
void renderPlot();                                             // ImPlot rendering
```

### Widget ID Convention

All ImGui widgets use `##SimNN` suffixes to avoid ID collisions:

```cpp
ImGui::InputInt("Z##Sim01", &z);           // ✓ Unique
ImGui::Button("Compute##Sim01");           // ✓ Unique
ImGui::Combo("Mode##Sim01", &mode, ...);   // ✓ Unique
```

---

## Numerical Solvers

### NumericalSolverNuc Class

Located in `NumericalSolverNuc.h/.cpp`, provides eigenvalue solvers for nuclear quantum mechanics.

#### Methods

```cpp
// Generate potential arrays
static vector<double> makeWoodsSaxonPotential(int N, double rmax,
                                               double V0, double R, double a);
static vector<double> makeHarmonicOscillatorPotential(int N, double rmax, double omega);

// Solve Schrödinger equation with Woods-Saxon potential
// Returns eigenvalues; writes eigenstates to CSV
static vector<double> solveWoodsSaxon(int N, double rmax,
                                       double V0, double R, double a,
                                       const string& csvFile);

// General nuclear potential solver
static vector<double> solveSchrodingerNuclear(const vector<double>& V,
                                               double rmax, int l,
                                               const string& csvFile);
```

#### Algorithm

The solver uses:
1. **Finite-difference discretization** of the radial Schrödinger equation on a uniform grid
2. **Tridiagonal matrix** representation with centrifugal barrier term ℓ(ℓ+1)/r²
3. **QL algorithm** with implicit shifts for eigenvalue extraction

---

## C API Reference

The C API provides an opaque-handle interface for use from C or via FFI (Python ctypes, C# P/Invoke, etc.).

### Lifecycle

```c
NP_Handle np_create(void);     // Create physics engine instance
void      np_destroy(NP_Handle h);  // Destroy instance
```

### Scalar Functions

```c
double np_binding_energy_semf(NP_Handle h, int Z, int A);
double np_mass_excess(NP_Handle h, int Z, int A);
double np_nuclear_radius(NP_Handle h, int A);
double np_fermi_energy(NP_Handle h, int A);
double np_symmetry_energy(NP_Handle h, int Z, int A);
double np_pairing_delta(NP_Handle h, int A);
double np_level_density_bethe(NP_Handle h, int A, double E);
double np_alpha_half_life(NP_Handle h, int Z, int A, double Qalpha);
double np_radiocarbon_age(NP_Handle h, double ratio);
double np_q_value(NP_Handle h, int Z1,int A1,int Z2,int A2,int Z3,int A3,int Z4,int A4);
double np_threshold_energy(NP_Handle h, double Q, double mProj, double mTgt);
double np_four_factor(NP_Handle h, double eta, double f, double p, double eps);
double np_moderation_xi(NP_Handle h, double Amass);
double np_cherenkov_angle(NP_Handle h, double beta, double n);
double np_quadrupole_moment(NP_Handle h, int Z, int A, double beta2);
double np_internal_conversion(NP_Handle h, int Z, int L, double Egamma);
```

### Array-Output Functions

Caller allocates output arrays. Returns the number of points written.

```c
int np_compute_semf_curve(NP_Handle h, int Amax, double* outA, double* outBA, int bufLen);
int np_compute_binding_curve(NP_Handle h, double* outA, double* outBA, int bufLen);
int np_compute_charge_density(NP_Handle h, int A, double* outR, double* outRho, int bufLen);
int np_compute_beta_spectrum(NP_Handle h, int Z, double E0, double* outE, double* outN, int bufLen);
int np_compute_rutherford(NP_Handle h, int Z1, int Z2, double E_MeV,
                          double* outTheta, double* outDsDo, int bufLen);
int np_compute_breit_wigner(NP_Handle h, double E0, double Gamma, double GA, double GB,
                            double J, double s1, double s2,
                            double* outE, double* outSigma, int bufLen);
int np_compute_bethe_bloch(NP_Handle h, int Zp, double mp, int Zt, double At, double I_eV,
                           double* outE, double* outDeDx, int bufLen);
int np_compute_neutrino_osc(NP_Handle h, double dm2, double sin2th, double L_km, double Emax,
                            double* outE, double* outP, int bufLen);
int np_compute_exponential_atten(NP_Handle h, double SigmaT, double xmax,
                                 double* outX, double* outI, int bufLen);
```

### CSV Export Functions

```c
void np_export_semf_csv(NP_Handle h, const char* fn, int Amax);
void np_export_binding_curve_csv(NP_Handle h, const char* fn);
void np_export_alpha_decay_csv(NP_Handle h, const char* fn, int Z);
void np_export_beta_decay_csv(NP_Handle h, const char* fn, int Z, double E0);
void np_export_rutherford_csv(NP_Handle h, const char* fn, int Z1, int Z2, double E);
void np_export_bethe_bloch_csv(NP_Handle h, const char* fn, int Zp, double mp, int Zt, double At);
```

### Python Example

```python
import ctypes

lib = ctypes.CDLL("NuclearPhysics.dll")  # or .so on Linux

# Configure return types
lib.np_create.restype = ctypes.c_void_p
lib.np_binding_energy_semf.restype = ctypes.c_double
lib.np_binding_energy_semf.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int]

h = lib.np_create()
be = lib.np_binding_energy_semf(h, 26, 56)
print(f"Binding energy of Fe-56: {be:.2f} MeV")
lib.np_destroy(h)
```

---

## Simulation Details

### Units Convention

| Quantity | Internal Unit | Display Unit |
|----------|--------------|-------------|
| Energy | MeV | MeV |
| Length | fm | fm |
| Time | seconds | seconds (or convenient) |
| Cross section | fm² | barn (1 b = 100 fm²) |
| Mass | MeV/c² | MeV/c² |
| Temperature | K (or T₉ = T/10⁹ K) | T₉ for stellar |
| Magnetic moment | nuclear magnetons | μ_N |

### Key Parameters

Most simulations take **Z** (proton number) and **A** (mass number) as primary inputs. The sidebar provides default values that individual simulations can override.

### Physics Models Used

| Simulation | Model / Formula |
|-----------|----------------|
| SEMF | Weizsäcker mass formula with volume, surface, Coulomb, asymmetry, pairing terms |
| Shell Model | Harmonic oscillator + spin-orbit coupling (l·s) |
| Alpha Decay | Gamow tunneling through Coulomb barrier |
| Beta Decay | Fermi golden rule with phase space factor |
| Gamma Decay | Weisskopf single-particle estimates |
| Breit-Wigner | Resonant cross section with partial widths |
| Bethe-Bloch | Relativistic energy loss formula with density correction |
| Neutrino Osc. | Two-flavor vacuum oscillation probability |
| Higgs | Mexican hat potential V(φ) = μ²|φ|² + λ|φ|⁴ |
| Monte Carlo | Random walk with exponential step length distribution |

---

## Adding New Simulations

To add simulation #51:

1. **NuclearSystem.h** — Declare compute and export methods:
   ```cpp
   void computeNewPhysics(/* params */, vector<double>& x, vector<double>& y) const;
   void exportNewPhysicsCSV(const string& fn) const;
   ```

2. **NuclearSystem.cpp** — Implement the methods.

3. **GuiApp.h** — Add `void renderSim51();` declaration.

4. **GuiApp.cpp** — Implement `renderSim51()` following the standard pattern. Add case to the `switch` in `render()`.

5. **(Optional) nuclear_c_api.h/.cpp** — Add C wrappers.

6. Rebuild.

---

## Build Configuration

### CMake Targets

```
NuclearPhysics  (STATIC library)  ← Physics engine, no GUI deps
  ├── NuclearSystem.cpp
  ├── NumericalSolverNuc.cpp
  └── nuclear_c_api.cpp

NuclearCore     (EXECUTABLE)      ← Full GUI application
  ├── main.cpp
  └── GuiApp.cpp

imgui_lib       (STATIC library)  ← Dear ImGui + GLFW/OpenGL backends
implot_lib      (STATIC library)  ← ImPlot
glfw            (STATIC library)  ← GLFW 3.4
```

### Compiler Flags

| Platform | Flags |
|----------|-------|
| MSVC | `/W3`, `_USE_MATH_DEFINES`, `NOMINMAX`, PCH via `pch.h` |
| GCC/Clang | `-Wall -Wextra -pedantic` |

### CMake Presets

The `CMakePresets.json` provides a default `x64-Debug` configuration:

```bash
cmake --preset x64-Debug        # Configure
cmake --build out/build/x64-Debug  # Build
```

---

## Troubleshooting

### Build Issues

**vcpkg interference** — If VS auto-injects vcpkg and you get "Cannot find source file" errors, add to your preset:
```json
"cacheVariables": { "VCPKG_MANIFEST_MODE": "OFF" }
```

**Missing OpenGL** — Install your platform's OpenGL development package. On Windows, this is included with the Windows SDK.

**FetchContent failures** — Dependencies are bundled in `deps/`. If you see git-related errors, ensure `deps/glfw`, `deps/imgui`, and `deps/implot` directories exist.

### Runtime Issues

**Blank window** — Ensure your GPU supports OpenGL 3.3+. Update graphics drivers.

**NaN in plots** — Some simulations may produce NaN for unphysical parameter combinations (e.g., Z > A). Adjust parameters to physically reasonable values.

**CSV not created** — The application writes CSV files to the current working directory. Ensure write permissions.
