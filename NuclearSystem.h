#pragma once
#include "NuclearConstants.h"
#include "NuclearExport.h"
#include <vector>
#include <string>
#include <array>
#include <complex>

class NUC_API NuclearSystem {
public:
    NuclearSystem() = default;

    // ══════════════════════════════════════════════════════════════════
    //  NUCLEAR STRUCTURE  (Simulations 1 – 12)
    // ══════════════════════════════════════════════════════════════════

    // 1. Liquid Drop Model / SEMF
    double bindingEnergySEMF(int Z, int A) const;
    double massExcess(int Z, int A) const;
    void   computeSEMFvsA(int Amax, std::vector<double>& xA, std::vector<double>& yBA) const;
    void   computeSeparationEnergy(int Z, int Amax,
               std::vector<double>& xA, std::vector<double>& ySn, std::vector<double>& ySp) const;
    void   computeDripLine(int Zmax,
               std::vector<double>& xZ, std::vector<double>& yNn, std::vector<double>& yNp) const;
    void   exportSEMFCSV(const std::string& fn, int Amax = 260) const;

    // 2. Shell Model
    void   computeShellLevels(double V0, double kappa, int nMax,
               std::vector<double>& xIdx, std::vector<double>& yE,
               std::vector<std::string>& labels) const;
    void   exportShellModelCSV(const std::string& fn) const;

    // 3. Binding Energy Curve
    void   computeBindingCurve(std::vector<double>& xA, std::vector<double>& yBA) const;
    void   computeStableIsobars(int Aval, std::vector<double>& xZ, std::vector<double>& yBE) const;
    void   exportBindingCurveCSV(const std::string& fn) const;

    // 4. Nuclear Radii & Charge Distribution
    double nuclearRadius(int A) const;
    void   computeChargeDensity(int A, std::vector<double>& xR, std::vector<double>& yRho) const;
    void   computeFormFactor(int A, double qmax,
               std::vector<double>& xQ, std::vector<double>& yF) const;
    void   exportNuclearRadiiCSV(const std::string& fn, int A) const;

    // 5. Fermi Gas Model
    double fermiEnergy(int A) const;
    double symmetryEnergy(int Z, int A) const;
    void   computeFermiGas(int Z, int A,
               std::vector<double>& xR, std::vector<double>& yDensity) const;
    void   exportFermiGasCSV(const std::string& fn, int Z, int A) const;

    // 6. Woods-Saxon Potential
    void   computeWoodsSaxonShape(int A, double V0, double a0,
               std::vector<double>& xR, std::vector<double>& yV) const;
    void   exportWoodsSaxonCSV(const std::string& fn, int A, double V0 = 50.0, double a0 = 0.65) const;

    // 7. Nuclear Spin & Magnetic Moments (Schmidt lines)
    void   computeSchmidtLines(int jMax,
               std::vector<double>& xJ_p, std::vector<double>& yMu_p_plus,
               std::vector<double>& yMu_p_minus,
               std::vector<double>& xJ_n, std::vector<double>& yMu_n_plus,
               std::vector<double>& yMu_n_minus) const;
    void   exportSchmidtCSV(const std::string& fn) const;

    // 8. Isospin Formalism
    void   computeIsospinMultiplets(int Tmax,
               std::vector<double>& xT3, std::vector<double>& yT,
               std::vector<double>& yMass) const;
    void   computeMirrorNuclei(int Amax,
               std::vector<double>& xA, std::vector<double>& yDeltaB) const;
    void   exportIsospinCSV(const std::string& fn) const;

    // 9. Nuclear Deformation
    double quadrupoleMoment(int Z, int A, double beta2) const;
    void   computeNilssonDiagram(double betaMax, int nMax,
               std::vector<double>& xBeta,
               std::vector<std::vector<double>>& yLevels) const;
    void   exportDeformationCSV(const std::string& fn, int Z, int A) const;

    // 10. Pairing Energy
    double pairingDelta(int A) const;
    void   computePairingSystematics(int Amax,
               std::vector<double>& xA, std::vector<double>& yDelta) const;
    void   exportPairingCSV(const std::string& fn) const;

    // 11. Nuclear Level Density
    double levelDensityBethe(int A, double E) const;
    void   computeLevelDensity(int A, double Emax, int mode,
               std::vector<double>& xE, std::vector<double>& yRho) const;
    void   exportLevelDensityCSV(const std::string& fn, int A, double Emax = 50.0) const;

    // 12. Nuclear Moments
    void   computeTransitionProbs(int A, int L,
               std::vector<double>& xE, std::vector<double>& yBEL,
               std::vector<double>& yBML) const;
    void   exportNuclearMomentsCSV(const std::string& fn, int A) const;

    // ══════════════════════════════════════════════════════════════════
    //  RADIOACTIVE DECAY  (Simulations 13 – 22)
    // ══════════════════════════════════════════════════════════════════

    // 13. Alpha Decay
    double alphaHalfLife(int Z, int A, double Qalpha) const;
    void   computeGeigerNuttall(int Z,
               std::vector<double>& xQ, std::vector<double>& yLogT) const;
    void   exportAlphaDecayCSV(const std::string& fn, int Z) const;

    // 14. Beta Decay
    void   computeBetaSpectrum(int Z, double E0,
               std::vector<double>& xE, std::vector<double>& yN) const;
    void   computeKuriePlot(int Z, double E0,
               std::vector<double>& xE, std::vector<double>& yK) const;
    void   exportBetaDecayCSV(const std::string& fn, int Z, double E0) const;

    // 15. Gamma Decay
    void   computeWeisskopfRates(int A,
               std::vector<double>& xEg,
               std::vector<double>& yE1, std::vector<double>& yM1,
               std::vector<double>& yE2, std::vector<double>& yM2) const;
    double internalConversionCoeff(int Z, int L, double Egamma) const;
    void   exportGammaDecayCSV(const std::string& fn, int A) const;

    // 16. Decay Chains
    void   computeDecayChain(double l1, double l2, double l3,
               double N10, double tMax,
               std::vector<double>& xT,
               std::vector<double>& yN1, std::vector<double>& yN2,
               std::vector<double>& yN3) const;
    void   exportDecayChainCSV(const std::string& fn,
               double l1, double l2, double l3, double N10, double tMax) const;

    // 17. Radiocarbon Dating
    double radiocarbonAge(double ratio) const;
    void   computeRadiocarbonDecay(double tMax,
               std::vector<double>& xT, std::vector<double>& yFrac) const;
    void   exportRadiocarbonCSV(const std::string& fn, double tMax) const;

    // 18. Neutron Activation
    void   computeActivation(double sigma_b, double flux, double lambda,
               double tirr, double tMax,
               std::vector<double>& xT, std::vector<double>& yA) const;
    void   exportActivationCSV(const std::string& fn,
               double sigma_b, double flux, double lambda, double tirr) const;

    // 19. Nuclear Isomers
    void   computeIsomerRates(int A,
               std::vector<double>& xL,
               std::vector<double>& yTe, std::vector<double>& yTm) const;
    void   exportIsomersCSV(const std::string& fn, int A) const;

    // 20. Double Beta Decay
    void   computeDoubleBeta(double Qbb, int mode,
               std::vector<double>& xE, std::vector<double>& yRate) const;
    void   exportDoubleBetaCSV(const std::string& fn, double Qbb) const;

    // 21. Proton / Neutron Drip Lines
    void   computeDripLines(int Zmax,
               std::vector<double>& xZ, std::vector<double>& ySn,
               std::vector<double>& ySp) const;
    void   exportDripLinesCSV(const std::string& fn, int Zmax) const;

    // 22. Exotic Decay Modes
    void   computeClusterDecay(int Zp, int Ap, int Zc, int Ac,
               std::vector<double>& xQ, std::vector<double>& yLogT) const;
    void   computeSpontaneousFission(int Zmax,
               std::vector<double>& xZ2A, std::vector<double>& yLogT) const;
    void   exportExoticDecayCSV(const std::string& fn) const;

    // ══════════════════════════════════════════════════════════════════
    //  NUCLEAR REACTIONS  (Simulations 23 – 32)
    // ══════════════════════════════════════════════════════════════════

    // 23. Cross Sections & Breit-Wigner
    void   computeBreitWigner(double E0, double Gamma, double GammaA, double GammaB,
               double J, double s1, double s2,
               std::vector<double>& xE, std::vector<double>& ySigma) const;
    void   exportBreitWignerCSV(const std::string& fn,
               double E0, double Gamma, double GammaA, double GammaB) const;

    // 24. Compound Nucleus Model
    void   computeEvaporationSpectrum(int Acomp, double Eexc,
               std::vector<double>& xE, std::vector<double>& ySigma) const;
    void   exportCompoundNucleusCSV(const std::string& fn, int Acomp, double Eexc) const;

    // 25. Direct Reactions
    void   computeAngularDistribution(int L, double qR,
               std::vector<double>& xTheta, std::vector<double>& yDsDo) const;
    void   exportDirectReactionsCSV(const std::string& fn, int L) const;

    // 26. Nuclear Fission
    void   computeFissionBarrier(int Zmax,
               std::vector<double>& xZ2A, std::vector<double>& yBarrier) const;
    void   computeFissionMassDist(int Af, double sigma,
               std::vector<double>& xA, std::vector<double>& yYield) const;
    void   exportFissionCSV(const std::string& fn, int Z, int A) const;

    // 27. Nuclear Fusion
    void   computeFusionCrossSection(int Z1, int Z2, double S_keVb,
               std::vector<double>& xE, std::vector<double>& ySigma) const;
    void   computeGamowPeak(int Z1, int Z2, double T_keV,
               std::vector<double>& xE, std::vector<double>& yIntegrand) const;
    void   exportFusionCSV(const std::string& fn, int Z1, int Z2) const;

    // 28. pp Chain
    void   computePPChainRates(std::vector<double>& xT, std::vector<double>& yRate) const;
    void   exportPPChainCSV(const std::string& fn) const;

    // 29. CNO Cycle
    void   computeCNORates(std::vector<double>& xT, std::vector<double>& yRate) const;
    void   exportCNOCSV(const std::string& fn) const;

    // 30. r-Process
    void   computeRProcess(double nn, double T9, int nSteps,
               std::vector<double>& xA, std::vector<double>& yAbund) const;
    void   exportRProcessCSV(const std::string& fn) const;

    // 31. Spallation
    void   computeSpallation(int At, double Ebeam,
               std::vector<double>& xA, std::vector<double>& yYield) const;
    void   exportSpallationCSV(const std::string& fn, int At, double Ebeam) const;

    // 32. Q-Values
    double computeQValue(int Z1, int A1, int Z2, int A2,
                         int Z3, int A3, int Z4, int A4) const;
    double thresholdEnergy(double Q, double mProj, double mTarget) const;
    void   computeQSystematics(std::vector<double>& xA, std::vector<double>& yQ) const;
    void   exportQValuesCSV(const std::string& fn) const;

    // ══════════════════════════════════════════════════════════════════
    //  PARTICLE PHYSICS  (Simulations 33 – 42)
    // ══════════════════════════════════════════════════════════════════

    // 33. Relativistic Kinematics
    void   computeLorentzBoost(double mass, double pmax,
               std::vector<double>& xP, std::vector<double>& yGamma,
               std::vector<double>& yBeta) const;
    void   computeRapidity(double mass, double pmax,
               std::vector<double>& xP, std::vector<double>& yRap) const;
    void   exportRelKinematicsCSV(const std::string& fn, double mass) const;

    // 34. Mandelstam Variables
    void   computeMandelstam(double m1, double m2, double m3, double m4, double smax,
               std::vector<double>& xS, std::vector<double>& yT, std::vector<double>& yU) const;
    void   exportMandelstamCSV(const std::string& fn) const;

    // 35. Rutherford & Mott Scattering
    void   computeRutherford(int Z1, int Z2, double E_MeV,
               std::vector<double>& xTheta, std::vector<double>& yDsDo) const;
    void   computeMott(int Z1, int Z2, double E_MeV,
               std::vector<double>& xTheta, std::vector<double>& yDsDo) const;
    void   exportRutherfordCSV(const std::string& fn, int Z1, int Z2, double E_MeV) const;

    // 36. DIS
    void   computeStructureFunctions(double Q2,
               std::vector<double>& xBj, std::vector<double>& yF2,
               std::vector<double>& yF1) const;
    void   exportDISCSV(const std::string& fn, double Q2) const;

    // 37. Quark Model
    void   computeHadronMasses(std::vector<std::string>& names,
               std::vector<double>& masses) const;
    void   computeGellMannOkubo(std::vector<double>& xIdx,
               std::vector<double>& yMass) const;
    void   exportQuarkModelCSV(const std::string& fn) const;

    // 38. CKM Matrix
    void   computeCKMMatrix(double lambda, double A_ckm, double rhobar, double etabar,
               std::array<std::array<double,3>,3>& Vabs) const;
    void   computeUnitarityTriangle(double lambda, double A_ckm, double rhobar, double etabar,
               std::vector<double>& xTri, std::vector<double>& yTri) const;
    void   exportCKMCSV(const std::string& fn) const;

    // 39. Neutrino Oscillations
    void   computeNeutrinoOscillation(double dm2, double sin2theta, double L_km, double Emax,
               std::vector<double>& xE, std::vector<double>& yProb) const;
    void   computeNeutrinoOscVsL(double dm2, double sin2theta, double E_GeV, double Lmax,
               std::vector<double>& xL, std::vector<double>& yProb) const;
    void   exportNeutrinoOscCSV(const std::string& fn, double dm2, double sin2theta) const;

    // 40. Higgs Mechanism (Toy Model)
    void   computeHiggsPotential(double mu2, double lam,
               std::vector<double>& xPhi, std::vector<double>& yV) const;
    void   exportHiggsCSV(const std::string& fn, double mu2, double lam) const;

    // 41. Running Coupling Constants
    void   computeRunningAlphaQED(double Qmax,
               std::vector<double>& xQ, std::vector<double>& yAlpha) const;
    void   computeRunningAlphaQCD(double Qmax, double LambdaQCD, int nf,
               std::vector<double>& xQ, std::vector<double>& yAlphaS) const;
    void   exportRunningCouplingCSV(const std::string& fn) const;

    // 42. QED Tree-Level Cross Sections
    void   computeEpEmToMuMu(double smax,
               std::vector<double>& xSqrtS, std::vector<double>& ySigma) const;
    void   computeComptonCrossSection(double Emax,
               std::vector<double>& xE, std::vector<double>& ySigma) const;
    void   exportQEDCrossSectionsCSV(const std::string& fn) const;

    // ══════════════════════════════════════════════════════════════════
    //  APPLICATIONS & ADVANCED  (Simulations 43 – 50)
    // ══════════════════════════════════════════════════════════════════

    // 43. Nuclear Reactor Physics
    double fourFactorFormula(double eta, double f, double p, double eps) const;
    void   computeNeutronLifecycle(double k, double l, double tmax,
               std::vector<double>& xT, std::vector<double>& yN) const;
    void   exportReactorCSV(const std::string& fn) const;

    // 44. Neutron Moderation & Diffusion
    double moderationXi(double A_mass) const;
    void   computeNeutronDiffusion(double D, double SigmaA, double S0, double Lslab,
               std::vector<double>& xPos, std::vector<double>& yFlux) const;
    void   exportNeutronDiffusionCSV(const std::string& fn, double D, double SigmaA) const;

    // 45. Dosimetry
    void   computeDoseVsDistance(double activity_Bq, double energy_MeV, double attCoeff,
               std::vector<double>& xDist, std::vector<double>& yDose) const;
    void   exportDosimetryCSV(const std::string& fn, double activity, double energy) const;

    // 46. Bethe-Bloch Stopping Power
    void   computeBetheBloch(int Zproj, double massProj, int Ztarget, double Atarget,
               double Iexc_eV,
               std::vector<double>& xE, std::vector<double>& yDeDx) const;
    void   computeBraggPeak(int Zproj, double massProj, int Ztarget, double Atarget,
               double Iexc_eV, double E0,
               std::vector<double>& xDepth, std::vector<double>& yDeDx) const;
    void   exportBetheBlochCSV(const std::string& fn, int Zproj, double massProj,
               int Ztarget, double Atarget) const;

    // 47. Cherenkov Radiation
    double cherenkovAngle(double beta, double n) const;
    void   computeCherenkovYield(double n, double pmax, double mass,
               std::vector<double>& xP, std::vector<double>& yPhotons) const;
    void   computeCherenkovSpectrum(double beta, double n, double lMin, double lMax,
               std::vector<double>& xLambda, std::vector<double>& yDNdL) const;
    void   exportCherenkovCSV(const std::string& fn, double n, double mass) const;

    // 48. Synchrotron Radiation
    void   computeSynchrotronSpectrum(double E_GeV, double B_T, double mass,
               std::vector<double>& xOmega, std::vector<double>& yPower) const;
    void   exportSynchrotronCSV(const std::string& fn, double E_GeV, double B_T) const;

    // 49. Cosmic Ray Showers
    void   computeHeitlerShower(double E0_GeV, double Ec_MeV,
               std::vector<double>& xDepth, std::vector<double>& yN) const;
    void   computeLateralDistribution(double E0_GeV, double Rm,
               std::vector<double>& xR, std::vector<double>& yDensity) const;
    void   exportCosmicShowerCSV(const std::string& fn, double E0_GeV) const;

    // 50. Monte Carlo Particle Transport
    void   computeExponentialAttenuation(double SigmaT, double xmax,
               std::vector<double>& xPos, std::vector<double>& yIntensity) const;
    void   runSimpleMC(double SigmaT, double xmax, int nParticles,
               std::vector<double>& xBin, std::vector<double>& yCount) const;
    void   exportMonteCarloCSV(const std::string& fn, double SigmaT, int nParticles) const;
};
