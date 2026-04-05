#include "NuclearSystem.h"
#include "NuclearConstants.h"
#include <cmath>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <numeric>
#include <random>
#include <array>

using namespace NucConst;

// =====================================================================
//  1. LIQUID DROP MODEL / SEMF
// =====================================================================

double NuclearSystem::bindingEnergySEMF(int Z, int A) const {
    if (A <= 0 || Z <= 0 || Z > A) return 0.0;
    int N = A - Z;
    double B = aV * A
             - aS * std::pow((double)A, 2.0/3.0)
             - aC * Z * (Z - 1) / std::pow((double)A, 1.0/3.0)
             - aA * (N - Z) * (N - Z) / (double)A;
    if (Z % 2 == 0 && N % 2 == 0)      B += aP / std::sqrt((double)A);
    else if (Z % 2 == 1 && N % 2 == 1) B -= aP / std::sqrt((double)A);
    return (B > 0.0) ? B : 0.0;
}

double NuclearSystem::massExcess(int Z, int A) const {
    double B = bindingEnergySEMF(Z, A);
    return Z * m_p_MeV + (A - Z) * m_n_MeV - B - A * m_u_MeV;
}

void NuclearSystem::computeSEMFvsA(int Amax, std::vector<double>& xA, std::vector<double>& yBA) const {
    xA.clear(); yBA.clear();
    for (int a = 1; a <= Amax; ++a) {
        int zBest = (int)std::round(a / (2.0 + aC * std::pow((double)a, 2.0/3.0) / (2.0 * aA)));
        if (zBest < 1) zBest = 1;
        if (zBest > a) zBest = a;
        double B = bindingEnergySEMF(zBest, a);
        xA.push_back((double)a);
        yBA.push_back(B / a);
    }
}

void NuclearSystem::computeSeparationEnergy(int Zv, int Amax,
    std::vector<double>& xA, std::vector<double>& ySn, std::vector<double>& ySp) const {
    xA.clear(); ySn.clear(); ySp.clear();
    for (int a = Zv + 1; a <= Amax; ++a) {
        double B  = bindingEnergySEMF(Zv, a);
        double Bn = bindingEnergySEMF(Zv, a - 1);
        double Bp = bindingEnergySEMF(Zv - 1, a - 1);
        xA.push_back((double)a);
        ySn.push_back(B - Bn);
        ySp.push_back(B - Bp);
    }
}

void NuclearSystem::computeDripLine(int Zmax,
    std::vector<double>& xZ, std::vector<double>& yNn, std::vector<double>& yNp) const {
    xZ.clear(); yNn.clear(); yNp.clear();
    for (int z = 2; z <= Zmax; ++z) {
        int neutronDrip = z;
        for (int n = z; n < 4 * z; ++n) {
            int a = z + n;
            double Sn = bindingEnergySEMF(z, a) - bindingEnergySEMF(z, a - 1);
            if (Sn < 0.0) { neutronDrip = n; break; }
            neutronDrip = n;
        }
        int protonDrip = z;
        for (int a = 2 * z; a >= z + 1; --a) {
            double Sp = bindingEnergySEMF(z, a) - bindingEnergySEMF(z - 1, a - 1);
            if (Sp < 0.0) { protonDrip = a - z; break; }
            protonDrip = a - z;
        }
        xZ.push_back((double)z);
        yNn.push_back((double)neutronDrip);
        yNp.push_back((double)protonDrip);
    }
}

void NuclearSystem::exportSEMFCSV(const std::string& fn, int Amax) const {
    std::vector<double> xA, yBA;
    computeSEMFvsA(Amax, xA, yBA);
    std::ofstream f(fn);
    f << "A,B_per_A_MeV\n";
    for (size_t i = 0; i < xA.size(); ++i)
        f << xA[i] << "," << yBA[i] << "\n";
}

// =====================================================================
//  2. SHELL MODEL
// =====================================================================

void NuclearSystem::computeShellLevels(double V0, double kappa, int nMax,
    std::vector<double>& xIdx, std::vector<double>& yE,
    std::vector<std::string>& labels) const {
    xIdx.clear(); yE.clear(); labels.clear();
    double hw = 41.0 / std::cbrt(V0 > 0 ? V0 : 56.0);   // hbar*omega ~ 41*A^{-1/3}
    int idx = 0;
    for (int n = 0; n <= nMax; ++n) {
        for (int l = n; l >= 0; l -= 2) {
            double e_base = hw * (2.0 * ((n - l) / 2) + l + 1.5);
            for (int twice_j = std::abs(2 * l - 1); twice_j <= 2 * l + 1; twice_j += 2) {
                if (twice_j < 1) continue;
                double j = twice_j / 2.0;
                double ls = (j > l) ? l / 2.0 : -(l + 1) / 2.0;
                double E = e_base - kappa * V0 * ls;
                xIdx.push_back((double)idx);
                yE.push_back(E);
                std::string spec;
                const char* spectro = "spdfghiklm";
                char lc = (l < 10) ? spectro[l] : '?';
                spec = std::to_string((n - l) / 2) + lc;
                spec += std::to_string(twice_j) + "/2";
                labels.push_back(spec);
                ++idx;
            }
        }
    }
}

void NuclearSystem::exportShellModelCSV(const std::string& fn) const {
    std::vector<double> xI, yE;
    std::vector<std::string> lab;
    computeShellLevels(51.0, 0.05, 5, xI, yE, lab);
    std::ofstream f(fn);
    f << "Index,Energy_MeV,Label\n";
    for (size_t i = 0; i < xI.size(); ++i)
        f << xI[i] << "," << yE[i] << "," << lab[i] << "\n";
}

// =====================================================================
//  3. BINDING ENERGY CURVE
// =====================================================================

void NuclearSystem::computeBindingCurve(std::vector<double>& xA, std::vector<double>& yBA) const {
    computeSEMFvsA(260, xA, yBA);
}

void NuclearSystem::computeStableIsobars(int Aval, std::vector<double>& xZ, std::vector<double>& yBE) const {
    xZ.clear(); yBE.clear();
    for (int z = 1; z < Aval; ++z) {
        double B = bindingEnergySEMF(z, Aval);
        if (B > 0) { xZ.push_back((double)z); yBE.push_back(B / Aval); }
    }
}

void NuclearSystem::exportBindingCurveCSV(const std::string& fn) const {
    std::vector<double> xA, yBA;
    computeBindingCurve(xA, yBA);
    std::ofstream f(fn);
    f << "A,B_per_A_MeV\n";
    for (size_t i = 0; i < xA.size(); ++i)
        f << xA[i] << "," << yBA[i] << "\n";
}

// =====================================================================
//  4. NUCLEAR RADII & CHARGE DISTRIBUTION
// =====================================================================

double NuclearSystem::nuclearRadius(int A) const {
    return r0_fm * std::cbrt((double)A);
}

void NuclearSystem::computeChargeDensity(int Av, std::vector<double>& xR, std::vector<double>& yRho) const {
    xR.clear(); yRho.clear();
    double R = nuclearRadius(Av);
    double rho0 = 0.17; // fm^-3
    int N = 200;
    double rMax = R + 6.0 * a_diffuse;
    for (int i = 0; i <= N; ++i) {
        double r = rMax * i / N;
        double rho = rho0 / (1.0 + std::exp((r - R) / a_diffuse));
        xR.push_back(r);
        yRho.push_back(rho);
    }
}

void NuclearSystem::computeFormFactor(int Av, double qmax,
    std::vector<double>& xQ, std::vector<double>& yF) const {
    xQ.clear(); yF.clear();
    double R = nuclearRadius(Av);
    int N = 300;
    for (int i = 1; i <= N; ++i) {
        double q = qmax * i / N;
        double qR = q * R;
        double F2;
        if (qR < 1e-8)
            F2 = 1.0;
        else
            F2 = std::pow(3.0 * (std::sin(qR) - qR * std::cos(qR)) / (qR * qR * qR), 2.0);
        xQ.push_back(q);
        yF.push_back(F2);
    }
}

void NuclearSystem::exportNuclearRadiiCSV(const std::string& fn, int Av) const {
    std::vector<double> xR, yRho;
    computeChargeDensity(Av, xR, yRho);
    std::ofstream f(fn);
    f << "r_fm,rho_fm3\n";
    for (size_t i = 0; i < xR.size(); ++i)
        f << xR[i] << "," << yRho[i] << "\n";
}

// =====================================================================
//  5. FERMI GAS MODEL
// =====================================================================

double NuclearSystem::fermiEnergy(int Av) const {
    double kf = std::cbrt(9.0 * PI / 4.0) / r0_fm;
    return hbar_MeV_fm * hbar_MeV_fm * kf * kf / (2.0 * m_p_MeV);
}

double NuclearSystem::symmetryEnergy(int Zv, int Av) const {
    double Ef = fermiEnergy(Av);
    return Ef / 3.0;
}

void NuclearSystem::computeFermiGas(int Zv, int Av,
    std::vector<double>& xR, std::vector<double>& yDensity) const {
    xR.clear(); yDensity.clear();
    double R = nuclearRadius(Av);
    int N = 200;
    double rMax = R + 5.0;
    double rho0 = 3.0 * Av / (4.0 * PI * R * R * R);
    for (int i = 0; i <= N; ++i) {
        double r = rMax * i / N;
        double rho = rho0 / (1.0 + std::exp((r - R) / a_diffuse));
        xR.push_back(r);
        yDensity.push_back(rho);
    }
}

void NuclearSystem::exportFermiGasCSV(const std::string& fn, int Zv, int Av) const {
    std::vector<double> xR, yD;
    computeFermiGas(Zv, Av, xR, yD);
    std::ofstream f(fn);
    f << "r_fm,density_fm3\n";
    for (size_t i = 0; i < xR.size(); ++i)
        f << xR[i] << "," << yD[i] << "\n";
}

// =====================================================================
//  6. WOODS-SAXON POTENTIAL
// =====================================================================

void NuclearSystem::computeWoodsSaxonShape(int Av, double V0, double a0,
    std::vector<double>& xR, std::vector<double>& yV) const {
    xR.clear(); yV.clear();
    double R = nuclearRadius(Av);
    int N = 300;
    double rMax = R + 8.0 * a0;
    for (int i = 0; i <= N; ++i) {
        double r = rMax * i / N;
        double V = -V0 / (1.0 + std::exp((r - R) / a0));
        xR.push_back(r);
        yV.push_back(V);
    }
}

void NuclearSystem::exportWoodsSaxonCSV(const std::string& fn, int Av, double V0, double a0) const {
    std::vector<double> xR, yV;
    computeWoodsSaxonShape(Av, V0, a0, xR, yV);
    std::ofstream f(fn);
    f << "r_fm,V_MeV\n";
    for (size_t i = 0; i < xR.size(); ++i)
        f << xR[i] << "," << yV[i] << "\n";
}

// =====================================================================
//  7. NUCLEAR SPIN & MAGNETIC MOMENTS (SCHMIDT LINES)
// =====================================================================

void NuclearSystem::computeSchmidtLines(int jMax,
    std::vector<double>& xJ_p, std::vector<double>& yMu_p_plus,
    std::vector<double>& yMu_p_minus,
    std::vector<double>& xJ_n, std::vector<double>& yMu_n_plus,
    std::vector<double>& yMu_n_minus) const {
    xJ_p.clear(); yMu_p_plus.clear(); yMu_p_minus.clear();
    xJ_n.clear(); yMu_n_plus.clear(); yMu_n_minus.clear();
    double gl_p = 1.0, gs_p = 5.586;
    double gl_n = 0.0, gs_n = -3.826;
    for (int tj = 1; tj <= 2 * jMax; tj += 2) {
        double j = tj / 2.0;
        // j = l + 1/2
        double l_plus = j - 0.5;
        double mu_p_plus = j * (gl_p * (j - 0.5) + 0.5 * gs_p) / j;
        double mu_n_plus = j * (gl_n * (j - 0.5) + 0.5 * gs_n) / j;
        // j = l - 1/2
        if (j >= 1.5) {
            double l_minus = j + 0.5;
            (void)l_minus;
            double mu_p_minus = j * ((j + 1.5) * gl_p - 0.5 * gs_p) / (j + 1.0);
            double mu_n_minus = j * ((j + 1.5) * gl_n - 0.5 * gs_n) / (j + 1.0);
            xJ_p.push_back(j); yMu_p_plus.push_back(mu_p_plus); yMu_p_minus.push_back(mu_p_minus);
            xJ_n.push_back(j); yMu_n_plus.push_back(mu_n_plus); yMu_n_minus.push_back(mu_n_minus);
        } else {
            xJ_p.push_back(j); yMu_p_plus.push_back(mu_p_plus); yMu_p_minus.push_back(mu_p_plus);
            xJ_n.push_back(j); yMu_n_plus.push_back(mu_n_plus); yMu_n_minus.push_back(mu_n_plus);
        }
    }
}

void NuclearSystem::exportSchmidtCSV(const std::string& fn) const {
    std::vector<double> xJp, yPp, yPm, xJn, yNp, yNm;
    computeSchmidtLines(8, xJp, yPp, yPm, xJn, yNp, yNm);
    std::ofstream f(fn);
    f << "j,mu_p_plus,mu_p_minus,mu_n_plus,mu_n_minus\n";
    for (size_t i = 0; i < xJp.size(); ++i)
        f << xJp[i] << "," << yPp[i] << "," << yPm[i] << "," << yNp[i] << "," << yNm[i] << "\n";
}

// =====================================================================
//  8. ISOSPIN FORMALISM
// =====================================================================

void NuclearSystem::computeIsospinMultiplets(int Tmax,
    std::vector<double>& xT3, std::vector<double>& yT,
    std::vector<double>& yMass) const {
    xT3.clear(); yT.clear(); yMass.clear();
    for (int T = 0; T <= Tmax; ++T) {
        for (int T3 = -T; T3 <= T; ++T3) {
            int Av = 2 * T + 1;
            int Zv = (Av + 2 * T3) / 2;
            if (Zv < 0 || Zv > Av) continue;
            double B = bindingEnergySEMF(Zv, Av);
            xT3.push_back((double)T3);
            yT.push_back((double)T);
            yMass.push_back(Av * m_u_MeV - B);
        }
    }
}

void NuclearSystem::computeMirrorNuclei(int Amax,
    std::vector<double>& xA, std::vector<double>& yDeltaB) const {
    xA.clear(); yDeltaB.clear();
    for (int a = 3; a <= Amax; a += 2) {
        int z1 = (a + 1) / 2;
        int z2 = (a - 1) / 2;
        double B1 = bindingEnergySEMF(z1, a);
        double B2 = bindingEnergySEMF(z2, a);
        xA.push_back((double)a);
        yDeltaB.push_back(B1 - B2);
    }
}

void NuclearSystem::exportIsospinCSV(const std::string& fn) const {
    std::vector<double> xA, yDB;
    computeMirrorNuclei(60, xA, yDB);
    std::ofstream f(fn);
    f << "A,DeltaB_MeV\n";
    for (size_t i = 0; i < xA.size(); ++i)
        f << xA[i] << "," << yDB[i] << "\n";
}

// =====================================================================
//  9. NUCLEAR DEFORMATION
// =====================================================================

double NuclearSystem::quadrupoleMoment(int Zv, int Av, double beta2) const {
    double R = nuclearRadius(Av);
    return (3.0 / std::sqrt(5.0 * PI)) * Zv * R * R * beta2 * (1.0 + 0.36 * beta2);
}

void NuclearSystem::computeNilssonDiagram(double betaMax, int nMax,
    std::vector<double>& xBeta,
    std::vector<std::vector<double>>& yLevels) const {
    xBeta.clear(); yLevels.clear();
    int nBeta = 100;
    double hw0 = 8.0; // MeV
    for (int ib = 0; ib <= nBeta; ++ib) {
        double beta = -betaMax + 2.0 * betaMax * ib / nBeta;
        xBeta.push_back(beta);
    }
    int idx = 0;
    for (int N = 0; N <= nMax; ++N) {
        for (int l = N; l >= 0; l -= 2) {
            for (int ml = -l; ml <= l; ++ml) {
                for (int ms2 = -1; ms2 <= 1; ms2 += 2) {
                    std::vector<double> curve;
                    curve.reserve(nBeta + 1);
                    for (int ib = 0; ib <= nBeta; ++ib) {
                        double beta = xBeta[ib];
                        double e = hw0 * (N + 1.5) + hw0 * beta * (2.0 * ml * ml - l * (l + 1.0) / 3.0) / (2.0 * l + 3.0) * 0.1;
                        curve.push_back(e);
                    }
                    yLevels.push_back(curve);
                    ++idx;
                    if (idx > 40) goto done;
                }
            }
        }
    }
    done:;
}

void NuclearSystem::exportDeformationCSV(const std::string& fn, int Zv, int Av) const {
    std::ofstream f(fn);
    f << "beta2,Q_efm2\n";
    for (int i = -20; i <= 20; ++i) {
        double b = i * 0.02;
        double Q = quadrupoleMoment(Zv, Av, b);
        f << b << "," << Q << "\n";
    }
}

// =====================================================================
//  10. PAIRING ENERGY
// =====================================================================

double NuclearSystem::pairingDelta(int Av) const {
    if (Av <= 0) return 0.0;
    return aP / std::sqrt((double)Av);
}

void NuclearSystem::computePairingSystematics(int Amax,
    std::vector<double>& xA, std::vector<double>& yDelta) const {
    xA.clear(); yDelta.clear();
    for (int a = 4; a <= Amax; a += 2) {
        double d = pairingDelta(a);
        xA.push_back((double)a);
        yDelta.push_back(d);
    }
}

void NuclearSystem::exportPairingCSV(const std::string& fn) const {
    std::vector<double> xA, yD;
    computePairingSystematics(260, xA, yD);
    std::ofstream f(fn);
    f << "A,Delta_MeV\n";
    for (size_t i = 0; i < xA.size(); ++i)
        f << xA[i] << "," << yD[i] << "\n";
}

// =====================================================================
//  11. NUCLEAR LEVEL DENSITY
// =====================================================================

double NuclearSystem::levelDensityBethe(int Av, double E) const {
    double a_param = Av / 8.0;
    double Delta = pairingDelta(Av);
    double U = E - Delta;
    if (U <= 0.5) U = 0.5;
    return std::sqrt(PI) / 12.0 * std::exp(2.0 * std::sqrt(a_param * U))
           / (std::pow(a_param, 0.25) * std::pow(U, 1.25));
}

void NuclearSystem::computeLevelDensity(int Av, double Emax, int mode,
    std::vector<double>& xE, std::vector<double>& yRho) const {
    xE.clear(); yRho.clear();
    int N = 200;
    double a_param = Av / 8.0;
    double Delta = pairingDelta(Av);
    for (int i = 1; i <= N; ++i) {
        double E = Emax * i / N;
        xE.push_back(E);
        if (mode == 0) { // Bethe
            yRho.push_back(levelDensityBethe(Av, E));
        } else if (mode == 1) { // Constant temperature
            double T = std::sqrt(Emax / a_param);
            double E0 = -Delta;
            yRho.push_back(std::exp((E - E0) / T) / T);
        } else { // Back-shifted Fermi gas
            double U = E - Delta;
            if (U < 1.0) U = 1.0;
            double rho = std::sqrt(PI) / 12.0 * std::exp(2.0 * std::sqrt(a_param * U))
                        / (std::pow(a_param, 0.25) * std::pow(U, 1.25));
            yRho.push_back(rho);
        }
    }
}

void NuclearSystem::exportLevelDensityCSV(const std::string& fn, int Av, double Emax) const {
    std::vector<double> xE, yRho;
    computeLevelDensity(Av, Emax, 0, xE, yRho);
    std::ofstream f(fn);
    f << "E_MeV,rho_MeV_inv\n";
    for (size_t i = 0; i < xE.size(); ++i)
        f << xE[i] << "," << yRho[i] << "\n";
}

// =====================================================================
//  12. NUCLEAR MOMENTS
// =====================================================================

void NuclearSystem::computeTransitionProbs(int Av, int L,
    std::vector<double>& xE, std::vector<double>& yBEL,
    std::vector<double>& yBML) const {
    xE.clear(); yBEL.clear(); yBML.clear();
    double R = nuclearRadius(Av);
    int N = 200;
    for (int i = 1; i <= N; ++i) {
        double Eg = 10.0 * i / N; // 0..10 MeV
        xE.push_back(Eg);
        // Weisskopf single-particle estimates (e^2 fm^{2L} and mu_N^2 fm^{2L-2})
        double R2L = std::pow(R, 2.0 * L);
        double BEL = (3.0 / (4.0 * PI)) * (3.0 / (L + 3.0)) * (3.0 / (L + 3.0)) * R2L;
        double BML = (10.0 / PI) * (3.0 / (L + 3.0)) * (3.0 / (L + 3.0)) * std::pow(R, 2.0 * (L - 1));
        yBEL.push_back(BEL);
        yBML.push_back(BML);
    }
}

void NuclearSystem::exportNuclearMomentsCSV(const std::string& fn, int Av) const {
    std::vector<double> xE, yBEL, yBML;
    computeTransitionProbs(Av, 2, xE, yBEL, yBML);
    std::ofstream f(fn);
    f << "Egamma_MeV,B_E2_e2fm4,B_M2_muN2fm2\n";
    for (size_t i = 0; i < xE.size(); ++i)
        f << xE[i] << "," << yBEL[i] << "," << yBML[i] << "\n";
}

// =====================================================================
//  13. ALPHA DECAY
// =====================================================================

double NuclearSystem::alphaHalfLife(int Zv, int Av, double Qalpha) const {
    if (Qalpha <= 0.0 || Zv <= 2 || Av <= 4) return 1e30;
    int Zd = Zv - 2;
    double mu = 4.0 * (Av - 4.0) / (double)Av * m_u_MeV; // reduced mass MeV/c^2
    double R  = r0_fm * (std::cbrt((double)(Av - 4)) + std::cbrt(4.0));
    double Rt = 2.0 * Zd * e2_MeV_fm / Qalpha;
    if (Rt <= R) return 1e-30;
    double x  = R / Rt;
    double G  = 2.0 * Zd * std::sqrt(2.0 * mu) / hbar_MeV_fm
              * std::sqrt(e2_MeV_fm / Qalpha)
              * (std::acos(std::sqrt(x)) - std::sqrt(x * (1.0 - x)));
    double v  = std::sqrt(2.0 * Qalpha / mu) * c_fm_per_s; // fm/s
    double f  = v / (2.0 * R);
    double lam = f * std::exp(-2.0 * G);
    if (lam <= 0.0) return 1e30;
    return std::log(2.0) / lam;
}

void NuclearSystem::computeGeigerNuttall(int Zv,
    std::vector<double>& xQ, std::vector<double>& yLogT) const {
    xQ.clear(); yLogT.clear();
    for (int i = 1; i <= 100; ++i) {
        double Q = 3.0 + 7.0 * i / 100.0;
        double t = alphaHalfLife(Zv, 2 * Zv, Q);
        if (t > 0 && t < 1e30) {
            xQ.push_back(Q);
            yLogT.push_back(std::log10(t));
        }
    }
}

void NuclearSystem::exportAlphaDecayCSV(const std::string& fn, int Zv) const {
    std::vector<double> xQ, yL;
    computeGeigerNuttall(Zv, xQ, yL);
    std::ofstream f(fn);
    f << "Q_MeV,log10_t_half_s\n";
    for (size_t i = 0; i < xQ.size(); ++i)
        f << xQ[i] << "," << yL[i] << "\n";
}

// =====================================================================
//  14. BETA DECAY
// =====================================================================

void NuclearSystem::computeBetaSpectrum(int Zv, double E0,
    std::vector<double>& xE, std::vector<double>& yN) const {
    xE.clear(); yN.clear();
    int N = 200;
    for (int i = 1; i < N; ++i) {
        double Te = E0 * i / N;           // kinetic energy
        double Ee = Te + m_e_MeV;         // total energy
        double pe = std::sqrt(Ee * Ee - m_e_MeV * m_e_MeV);
        double W  = Ee / m_e_MeV;
        double p0 = pe / m_e_MeV;
        double W0 = (E0 + m_e_MeV) / m_e_MeV;
        if (W >= W0) continue;
        // Fermi function (non-relativistic approx)
        double eta = alpha_em * Zv * W / p0;
        double F   = TWOPI * eta / (1.0 - std::exp(-TWOPI * eta));
        double dN  = F * p0 * W * (W0 - W) * (W0 - W);
        xE.push_back(Te);
        yN.push_back(dN);
    }
}

void NuclearSystem::computeKuriePlot(int Zv, double E0,
    std::vector<double>& xE, std::vector<double>& yK) const {
    xE.clear(); yK.clear();
    std::vector<double> xTmp, yTmp;
    computeBetaSpectrum(Zv, E0, xTmp, yTmp);
    for (size_t i = 0; i < xTmp.size(); ++i) {
        double Te = xTmp[i];
        double Ee = Te + m_e_MeV;
        double pe = std::sqrt(Ee * Ee - m_e_MeV * m_e_MeV);
        double eta = alpha_em * Zv * Ee / (pe);
        double F   = TWOPI * eta / (1.0 - std::exp(-TWOPI * eta));
        double K   = (yTmp[i] > 0) ? std::sqrt(yTmp[i] / (F * pe * Ee)) : 0.0;
        xE.push_back(Te);
        yK.push_back(K);
    }
}

void NuclearSystem::exportBetaDecayCSV(const std::string& fn, int Zv, double E0) const {
    std::vector<double> xE, yN;
    computeBetaSpectrum(Zv, E0, xE, yN);
    std::ofstream f(fn);
    f << "Te_MeV,dN_dTe\n";
    for (size_t i = 0; i < xE.size(); ++i)
        f << xE[i] << "," << yN[i] << "\n";
}

// =====================================================================
//  15. GAMMA DECAY
// =====================================================================

void NuclearSystem::computeWeisskopfRates(int Av,
    std::vector<double>& xEg,
    std::vector<double>& yE1, std::vector<double>& yM1,
    std::vector<double>& yE2, std::vector<double>& yM2) const {
    xEg.clear(); yE1.clear(); yM1.clear(); yE2.clear(); yM2.clear();
    double R = nuclearRadius(Av);
    int N = 200;
    for (int i = 1; i <= N; ++i) {
        double Eg = 5.0 * i / N; // MeV
        xEg.push_back(Eg);
        // T(EL) and T(ML) Weisskopf estimates (s^-1)
        double Te1 = 1.0e14 * std::pow(R / r0_fm, 2.0 / 3.0) * std::pow(Eg, 3.0);
        double Tm1 = 3.15e13 * std::pow(Eg, 3.0);
        double Te2 = 7.3e7  * std::pow(R, 4.0 / 3.0) * std::pow(Eg, 5.0);
        double Tm2 = 2.2e7  * std::pow(R, 2.0 / 3.0) * std::pow(Eg, 5.0);
        yE1.push_back(std::log10(Te1 > 0 ? Te1 : 1.0));
        yM1.push_back(std::log10(Tm1 > 0 ? Tm1 : 1.0));
        yE2.push_back(std::log10(Te2 > 0 ? Te2 : 1.0));
        yM2.push_back(std::log10(Tm2 > 0 ? Tm2 : 1.0));
    }
}

double NuclearSystem::internalConversionCoeff(int Zv, int L, double Egamma) const {
    if (Egamma <= 0) return 0;
    return std::pow(alpha_em, 4.0) * std::pow((double)Zv, 3.0)
         * std::pow(2.0 * m_e_MeV / Egamma, L + 0.5) * (L + 1.0) / (double)L;
}

void NuclearSystem::exportGammaDecayCSV(const std::string& fn, int Av) const {
    std::vector<double> xEg, yE1, yM1, yE2, yM2;
    computeWeisskopfRates(Av, xEg, yE1, yM1, yE2, yM2);
    std::ofstream f(fn);
    f << "Egamma_MeV,log10_T_E1,log10_T_M1,log10_T_E2,log10_T_M2\n";
    for (size_t i = 0; i < xEg.size(); ++i)
        f << xEg[i] << "," << yE1[i] << "," << yM1[i] << "," << yE2[i] << "," << yM2[i] << "\n";
}

// =====================================================================
//  16. DECAY CHAINS
// =====================================================================

void NuclearSystem::computeDecayChain(double l1, double l2, double l3,
    double N10, double tMax,
    std::vector<double>& xT,
    std::vector<double>& yN1, std::vector<double>& yN2, std::vector<double>& yN3) const {
    xT.clear(); yN1.clear(); yN2.clear(); yN3.clear();
    int N = 300;
    for (int i = 0; i <= N; ++i) {
        double t = tMax * i / N;
        double n1 = N10 * std::exp(-l1 * t);
        double n2 = (l1 > 0 && std::abs(l2 - l1) > 1e-30)
            ? N10 * l1 / (l2 - l1) * (std::exp(-l1 * t) - std::exp(-l2 * t))
            : N10 * l1 * t * std::exp(-l1 * t);
        double n3 = N10 - n1 - n2;
        if (n3 < 0) n3 = 0;
        xT.push_back(t);
        yN1.push_back(n1);
        yN2.push_back(n2);
        yN3.push_back(n3);
    }
}

void NuclearSystem::exportDecayChainCSV(const std::string& fn,
    double l1, double l2, double l3, double N10, double tMax) const {
    std::vector<double> xT, yN1, yN2, yN3;
    computeDecayChain(l1, l2, l3, N10, tMax, xT, yN1, yN2, yN3);
    std::ofstream f(fn);
    f << "t,N1,N2,N3\n";
    for (size_t i = 0; i < xT.size(); ++i)
        f << xT[i] << "," << yN1[i] << "," << yN2[i] << "," << yN3[i] << "\n";
}

// =====================================================================
//  17. RADIOCARBON DATING
// =====================================================================

double NuclearSystem::radiocarbonAge(double ratio) const {
    if (ratio <= 0 || ratio >= 1.0) return 0.0;
    double lambda = std::log(2.0) / 5730.0; // per year
    return -std::log(ratio) / lambda;
}

void NuclearSystem::computeRadiocarbonDecay(double tMax,
    std::vector<double>& xT, std::vector<double>& yFrac) const {
    xT.clear(); yFrac.clear();
    double lambda = std::log(2.0) / 5730.0;
    int N = 200;
    for (int i = 0; i <= N; ++i) {
        double t = tMax * i / N;
        xT.push_back(t);
        yFrac.push_back(std::exp(-lambda * t));
    }
}

void NuclearSystem::exportRadiocarbonCSV(const std::string& fn, double tMax) const {
    std::vector<double> xT, yF;
    computeRadiocarbonDecay(tMax, xT, yF);
    std::ofstream f(fn);
    f << "t_years,fraction\n";
    for (size_t i = 0; i < xT.size(); ++i)
        f << xT[i] << "," << yF[i] << "\n";
}

// =====================================================================
//  18. NEUTRON ACTIVATION
// =====================================================================

void NuclearSystem::computeActivation(double sigma_b, double flux, double lambda,
    double tirr, double tMax,
    std::vector<double>& xT, std::vector<double>& yA) const {
    xT.clear(); yA.clear();
    double N_target = 1e24;
    double sigma_cm2 = sigma_b * 1e-24;
    double A_sat = N_target * sigma_cm2 * flux;
    int N = 300;
    for (int i = 0; i <= N; ++i) {
        double t = tMax * i / N;
        double act;
        if (t <= tirr)
            act = A_sat * (1.0 - std::exp(-lambda * t));
        else
            act = A_sat * (1.0 - std::exp(-lambda * tirr)) * std::exp(-lambda * (t - tirr));
        xT.push_back(t);
        yA.push_back(act);
    }
}

void NuclearSystem::exportActivationCSV(const std::string& fn,
    double sigma_b, double flux, double lambda, double tirr) const {
    std::vector<double> xT, yA;
    computeActivation(sigma_b, flux, lambda, tirr, 3.0 * tirr, xT, yA);
    std::ofstream f(fn);
    f << "t_s,activity_Bq\n";
    for (size_t i = 0; i < xT.size(); ++i)
        f << xT[i] << "," << yA[i] << "\n";
}

// =====================================================================
//  19. NUCLEAR ISOMERS
// =====================================================================

void NuclearSystem::computeIsomerRates(int Av,
    std::vector<double>& xL,
    std::vector<double>& yTe, std::vector<double>& yTm) const {
    xL.clear(); yTe.clear(); yTm.clear();
    double R = nuclearRadius(Av);
    double Eg = 0.5; // typical isomeric Egamma MeV
    for (int L = 1; L <= 6; ++L) {
        double facE = 4.4e21 * std::pow(3.0 / (L + 3.0), 2.0)
                    * std::pow(Eg / hbar_MeV_fm, 2.0 * L + 1.0) * std::pow(R, 2.0 * L)
                    / (double)((2 * L + 1) * (2 * L + 1));
        double facM = facE * 10.0 / (R * R);
        xL.push_back((double)L);
        yTe.push_back(std::log10(facE > 0 ? facE : 1.0));
        yTm.push_back(std::log10(facM > 0 ? facM : 1.0));
    }
}

void NuclearSystem::exportIsomersCSV(const std::string& fn, int Av) const {
    std::vector<double> xL, yTe, yTm;
    computeIsomerRates(Av, xL, yTe, yTm);
    std::ofstream f(fn);
    f << "L,log10_T_EL,log10_T_ML\n";
    for (size_t i = 0; i < xL.size(); ++i)
        f << xL[i] << "," << yTe[i] << "," << yTm[i] << "\n";
}

// =====================================================================
//  20. DOUBLE BETA DECAY
// =====================================================================

void NuclearSystem::computeDoubleBeta(double Qbb, int mode,
    std::vector<double>& xE, std::vector<double>& yRate) const {
    xE.clear(); yRate.clear();
    int N = 200;
    for (int i = 1; i < N; ++i) {
        double T = Qbb * i / N;
        if (T >= Qbb) continue;
        double phase;
        if (mode == 0)  // 2nu
            phase = T * T * std::pow(Qbb - T, 5.0);
        else            // 0nu
            phase = T * (Qbb - T) * (Qbb - T);
        xE.push_back(T);
        yRate.push_back(phase);
    }
}

void NuclearSystem::exportDoubleBetaCSV(const std::string& fn, double Qbb) const {
    std::vector<double> xE, yR;
    computeDoubleBeta(Qbb, 0, xE, yR);
    std::ofstream f(fn);
    f << "Tsum_MeV,rate_arb\n";
    for (size_t i = 0; i < xE.size(); ++i)
        f << xE[i] << "," << yR[i] << "\n";
}

// =====================================================================
//  21. PROTON / NEUTRON DRIP LINES
// =====================================================================

void NuclearSystem::computeDripLines(int Zmax,
    std::vector<double>& xZ, std::vector<double>& ySn, std::vector<double>& ySp) const {
    xZ.clear(); ySn.clear(); ySp.clear();
    for (int z = 2; z <= Zmax; ++z) {
        int bestA = 2 * z;
        double bestBA = 0;
        for (int a = z; a < 4 * z; ++a) {
            double ba = bindingEnergySEMF(z, a) / a;
            if (ba > bestBA) { bestBA = ba; bestA = a; }
        }
        double Sn = bindingEnergySEMF(z, bestA) - bindingEnergySEMF(z, bestA - 1);
        double Sp = bindingEnergySEMF(z, bestA) - bindingEnergySEMF(z - 1, bestA - 1);
        xZ.push_back((double)z);
        ySn.push_back(Sn);
        ySp.push_back(Sp);
    }
}

void NuclearSystem::exportDripLinesCSV(const std::string& fn, int Zmax) const {
    std::vector<double> xZ, ySn, ySp;
    computeDripLines(Zmax, xZ, ySn, ySp);
    std::ofstream f(fn);
    f << "Z,Sn_MeV,Sp_MeV\n";
    for (size_t i = 0; i < xZ.size(); ++i)
        f << xZ[i] << "," << ySn[i] << "," << ySp[i] << "\n";
}

// =====================================================================
//  22. EXOTIC DECAY MODES
// =====================================================================

void NuclearSystem::computeClusterDecay(int Zp, int Ap, int Zc, int Ac,
    std::vector<double>& xQ, std::vector<double>& yLogT) const {
    xQ.clear(); yLogT.clear();
    int Zd = Zp - Zc, Ad = Ap - Ac;
    if (Zd <= 0 || Ad <= 0) return;
    for (int i = 1; i <= 50; ++i) {
        double Q = 10.0 + 30.0 * i / 50.0;
        double mu = Ac * Ad / (double)Ap * m_u_MeV;
        double R  = r0_fm * (std::cbrt((double)Ad) + std::cbrt((double)Ac));
        double Rt = Zd * Zc * e2_MeV_fm / Q;
        if (Rt <= R) continue;
        double x  = R / Rt;
        double G  = 2.0 * Zd * Zc * std::sqrt(2.0 * mu) / hbar_MeV_fm
                  * std::sqrt(e2_MeV_fm / Q) * (std::acos(std::sqrt(x)) - std::sqrt(x * (1.0 - x)));
        double v  = std::sqrt(2.0 * Q / mu) * c_fm_per_s;
        double f  = v / (2.0 * R);
        double lam = f * std::exp(-2.0 * G);
        if (lam > 0) {
            xQ.push_back(Q);
            yLogT.push_back(std::log10(std::log(2.0) / lam));
        }
    }
}

void NuclearSystem::computeSpontaneousFission(int Zmax,
    std::vector<double>& xZ2A, std::vector<double>& yLogT) const {
    xZ2A.clear(); yLogT.clear();
    for (int z = 80; z <= Zmax; ++z) {
        int a = (int)(2.5 * z);
        double z2a = (double)(z * z) / a;
        double logT = -45.0 + 1.1 * z2a;  // empirical fit
        xZ2A.push_back(z2a);
        yLogT.push_back(logT);
    }
}

void NuclearSystem::exportExoticDecayCSV(const std::string& fn) const {
    std::vector<double> xZ2A, yLogT;
    computeSpontaneousFission(120, xZ2A, yLogT);
    std::ofstream f(fn);
    f << "Z2_over_A,log10_t_half_s\n";
    for (size_t i = 0; i < xZ2A.size(); ++i)
        f << xZ2A[i] << "," << yLogT[i] << "\n";
}

// =====================================================================
//  23. CROSS SECTIONS & BREIT-WIGNER
// =====================================================================

void NuclearSystem::computeBreitWigner(double E0, double Gamma, double GammaA, double GammaB,
    double J, double s1, double s2,
    std::vector<double>& xE, std::vector<double>& ySigma) const {
    xE.clear(); ySigma.clear();
    double g = (2.0 * J + 1.0) / ((2.0 * s1 + 1.0) * (2.0 * s2 + 1.0));
    int N = 400;
    double Emin = E0 - 5.0 * Gamma, Emax = E0 + 5.0 * Gamma;
    if (Emin < 0.01) Emin = 0.01;
    for (int i = 0; i <= N; ++i) {
        double E = Emin + (Emax - Emin) * i / N;
        double lambdaBar2 = hbar_MeV_fm * hbar_MeV_fm / (2.0 * m_p_MeV * E);
        double sigma = PI * lambdaBar2 * g * GammaA * GammaB
                      / ((E - E0) * (E - E0) + Gamma * Gamma / 4.0);
        xE.push_back(E);
        ySigma.push_back(sigma / barn_fm2); // barn
    }
}

void NuclearSystem::exportBreitWignerCSV(const std::string& fn,
    double E0, double Gamma, double GammaA, double GammaB) const {
    std::vector<double> xE, yS;
    computeBreitWigner(E0, Gamma, GammaA, GammaB, 0.5, 0.5, 0.0, xE, yS);
    std::ofstream f(fn);
    f << "E_MeV,sigma_barn\n";
    for (size_t i = 0; i < xE.size(); ++i)
        f << xE[i] << "," << yS[i] << "\n";
}

// =====================================================================
//  24. COMPOUND NUCLEUS MODEL
// =====================================================================

void NuclearSystem::computeEvaporationSpectrum(int Acomp, double Eexc,
    std::vector<double>& xE, std::vector<double>& ySigma) const {
    xE.clear(); ySigma.clear();
    double T_nuc = std::sqrt(Eexc / (Acomp / 8.0));
    int N = 200;
    for (int i = 1; i <= N; ++i) {
        double En = Eexc * i / N;
        double sigma = En * std::exp(-En / T_nuc);
        xE.push_back(En);
        ySigma.push_back(sigma);
    }
}

void NuclearSystem::exportCompoundNucleusCSV(const std::string& fn, int Acomp, double Eexc) const {
    std::vector<double> xE, yS;
    computeEvaporationSpectrum(Acomp, Eexc, xE, yS);
    std::ofstream f(fn);
    f << "E_MeV,yield_arb\n";
    for (size_t i = 0; i < xE.size(); ++i)
        f << xE[i] << "," << yS[i] << "\n";
}

// =====================================================================
//  25. DIRECT REACTIONS
// =====================================================================

void NuclearSystem::computeAngularDistribution(int L, double qR,
    std::vector<double>& xTheta, std::vector<double>& yDsDo) const {
    xTheta.clear(); yDsDo.clear();
    int N = 200;
    for (int i = 1; i <= N; ++i) {
        double theta = PI * i / N;
        double x = 2.0 * qR * std::sin(theta / 2.0);
        double jl;
        if (L == 0)
            jl = (x > 1e-10) ? std::sin(x) / x : 1.0;
        else if (L == 1)
            jl = (x > 1e-10) ? (std::sin(x) / (x * x) - std::cos(x) / x) : 0.0;
        else if (L == 2)
            jl = (x > 1e-10) ? ((3.0 / (x * x * x) - 1.0 / x) * std::sin(x) - 3.0 * std::cos(x) / (x * x)) : 0.0;
        else
            jl = 0.0;
        xTheta.push_back(theta * 180.0 / PI);
        yDsDo.push_back(jl * jl);
    }
}

void NuclearSystem::exportDirectReactionsCSV(const std::string& fn, int L) const {
    std::vector<double> xT, yD;
    computeAngularDistribution(L, 5.0, xT, yD);
    std::ofstream f(fn);
    f << "theta_deg,dSigma_dOmega_arb\n";
    for (size_t i = 0; i < xT.size(); ++i)
        f << xT[i] << "," << yD[i] << "\n";
}

// =====================================================================
//  26. NUCLEAR FISSION
// =====================================================================

void NuclearSystem::computeFissionBarrier(int Zmax,
    std::vector<double>& xZ2A, std::vector<double>& yBarrier) const {
    xZ2A.clear(); yBarrier.clear();
    for (int z = 70; z <= Zmax; ++z) {
        int a = (int)(2.5 * z);
        double Es = aS * std::pow((double)a, 2.0 / 3.0);
        double Ec = aC * z * (z - 1) / std::pow((double)a, 1.0 / 3.0);
        double x  = Ec / (2.0 * Es);
        double Bf = Es * (0.83 - 0.58 * x) * (1.0 - x) * (1.0 - x);
        if (Bf < 0) Bf = 0;
        double z2a = (double)(z * z) / a;
        xZ2A.push_back(z2a);
        yBarrier.push_back(Bf);
    }
}

void NuclearSystem::computeFissionMassDist(int Af, double sigma,
    std::vector<double>& xA, std::vector<double>& yYield) const {
    xA.clear(); yYield.clear();
    double Aheavy = Af * 0.57;
    double Alight = Af - Aheavy;
    for (int a = 60; a <= Af - 30; ++a) {
        double y = std::exp(-0.5 * std::pow((a - Alight) / sigma, 2.0))
                 + std::exp(-0.5 * std::pow((a - Aheavy) / sigma, 2.0));
        xA.push_back((double)a);
        yYield.push_back(y);
    }
}

void NuclearSystem::exportFissionCSV(const std::string& fn, int Zv, int Av) const {
    std::vector<double> xA, yY;
    computeFissionMassDist(Av, 6.0, xA, yY);
    std::ofstream f(fn);
    f << "A_fragment,yield_arb\n";
    for (size_t i = 0; i < xA.size(); ++i)
        f << xA[i] << "," << yY[i] << "\n";
}

// =====================================================================
//  27. NUCLEAR FUSION
// =====================================================================

void NuclearSystem::computeFusionCrossSection(int Z1, int Z2, double S_keVb,
    std::vector<double>& xE, std::vector<double>& ySigma) const {
    xE.clear(); ySigma.clear();
    double EG = 2.0 * m_p_MeV * std::pow(PI * alpha_em * Z1 * Z2, 2.0) * 1e3; // keV
    int N = 300;
    for (int i = 1; i <= N; ++i) {
        double E = 1.0 + 999.0 * i / N; // keV
        double sig = S_keVb / E * std::exp(-std::sqrt(EG / E));
        xE.push_back(E);
        ySigma.push_back(sig * 1e-3); // barn
    }
}

void NuclearSystem::computeGamowPeak(int Z1, int Z2, double T_keV,
    std::vector<double>& xE, std::vector<double>& yIntegrand) const {
    xE.clear(); yIntegrand.clear();
    double EG = 2.0 * m_p_MeV * std::pow(PI * alpha_em * Z1 * Z2, 2.0) * 1e3; // keV
    int N = 300;
    for (int i = 1; i <= N; ++i) {
        double E = 500.0 * i / N; // keV
        double val = std::exp(-E / T_keV - std::sqrt(EG / E));
        xE.push_back(E);
        yIntegrand.push_back(val);
    }
}

void NuclearSystem::exportFusionCSV(const std::string& fn, int Z1, int Z2) const {
    std::vector<double> xE, yS;
    computeFusionCrossSection(Z1, Z2, 4.0e-22, xE, yS);
    std::ofstream f(fn);
    f << "E_keV,sigma_barn\n";
    for (size_t i = 0; i < xE.size(); ++i)
        f << xE[i] << "," << yS[i] << "\n";
}

// =====================================================================
//  28. PP CHAIN
// =====================================================================

void NuclearSystem::computePPChainRates(std::vector<double>& xT, std::vector<double>& yRate) const {
    xT.clear(); yRate.clear();
    for (int i = 1; i <= 100; ++i) {
        double T6 = 5.0 + 35.0 * i / 100.0; // T in 10^6 K
        double T9 = T6 / 1000.0;
        double rate = 3.86e-3 * std::pow(T9, -2.0 / 3.0) * std::exp(-15.7 / std::cbrt(T9));
        xT.push_back(T6);
        yRate.push_back(std::log10(rate > 0 ? rate : 1e-30));
    }
}

void NuclearSystem::exportPPChainCSV(const std::string& fn) const {
    std::vector<double> xT, yR;
    computePPChainRates(xT, yR);
    std::ofstream f(fn);
    f << "T_MK,log10_rate\n";
    for (size_t i = 0; i < xT.size(); ++i)
        f << xT[i] << "," << yR[i] << "\n";
}

// =====================================================================
//  29. CNO CYCLE
// =====================================================================

void NuclearSystem::computeCNORates(std::vector<double>& xT, std::vector<double>& yRate) const {
    xT.clear(); yRate.clear();
    for (int i = 1; i <= 100; ++i) {
        double T6 = 5.0 + 55.0 * i / 100.0;
        double T9 = T6 / 1000.0;
        double rate = 8.24e25 * std::pow(T9, -2.0 / 3.0) * std::exp(-152.28 / std::cbrt(T9));
        xT.push_back(T6);
        yRate.push_back(std::log10(rate > 0 ? rate : 1e-30));
    }
}

void NuclearSystem::exportCNOCSV(const std::string& fn) const {
    std::vector<double> xT, yR;
    computeCNORates(xT, yR);
    std::ofstream f(fn);
    f << "T_MK,log10_rate\n";
    for (size_t i = 0; i < xT.size(); ++i)
        f << xT[i] << "," << yR[i] << "\n";
}

// =====================================================================
//  30. R-PROCESS
// =====================================================================

void NuclearSystem::computeRProcess(double nn, double T9, int nSteps,
    std::vector<double>& xA, std::vector<double>& yAbund) const {
    xA.clear(); yAbund.clear();
    std::vector<double> abund(300, 0.0);
    abund[56] = 1.0; // seed nucleus
    double sigma0 = 100.0; // mb typical capture cross-section
    double dt = 1e-3;
    for (int step = 0; step < nSteps; ++step) {
        std::vector<double> newAbund(300, 0.0);
        for (int a = 1; a < 299; ++a) {
            double Sn = 8.0 - 0.02 * (a - 56); // simplified
            double capture = nn * sigma0 * 1e-27 * 3e10 * dt;
            double beta_rate = (Sn < 2.0) ? 0.1 * dt : 0.001 * dt;
            double loss = abund[a] * (capture + beta_rate);
            double gain = (a > 1) ? abund[a - 1] * capture : 0.0;
            newAbund[a] = abund[a] - loss + gain;
            if (newAbund[a] < 0) newAbund[a] = 0;
        }
        abund = newAbund;
    }
    for (int a = 50; a < 250; ++a) {
        if (abund[a] > 1e-15) {
            xA.push_back((double)a);
            yAbund.push_back(std::log10(abund[a] > 1e-30 ? abund[a] : 1e-30));
        }
    }
}

void NuclearSystem::exportRProcessCSV(const std::string& fn) const {
    std::vector<double> xA, yA;
    computeRProcess(1e22, 1.5, 500, xA, yA);
    std::ofstream f(fn);
    f << "A,log10_abundance\n";
    for (size_t i = 0; i < xA.size(); ++i)
        f << xA[i] << "," << yA[i] << "\n";
}

// =====================================================================
//  31. SPALLATION
// =====================================================================

void NuclearSystem::computeSpallation(int At, double Ebeam,
    std::vector<double>& xA, std::vector<double>& yYield) const {
    xA.clear(); yYield.clear();
    for (int a = 1; a <= At; ++a) {
        double deltaA = At - a;
        double sigma = std::exp(-deltaA * deltaA / (2.0 * Ebeam / 100.0));
        xA.push_back((double)a);
        yYield.push_back(sigma);
    }
}

void NuclearSystem::exportSpallationCSV(const std::string& fn, int At, double Ebeam) const {
    std::vector<double> xA, yY;
    computeSpallation(At, Ebeam, xA, yY);
    std::ofstream f(fn);
    f << "A_fragment,yield_arb\n";
    for (size_t i = 0; i < xA.size(); ++i)
        f << xA[i] << "," << yY[i] << "\n";
}

// =====================================================================
//  32. Q-VALUES
// =====================================================================

double NuclearSystem::computeQValue(int Z1, int A1, int Z2, int A2,
    int Z3, int A3, int Z4, int A4) const {
    double B_in  = bindingEnergySEMF(Z1, A1) + bindingEnergySEMF(Z2, A2);
    double B_out = bindingEnergySEMF(Z3, A3) + bindingEnergySEMF(Z4, A4);
    return B_out - B_in;
}

double NuclearSystem::thresholdEnergy(double Q, double mProj, double mTarget) const {
    if (Q >= 0) return 0.0;
    return -Q * (1.0 + mProj / mTarget + Q / (2.0 * mTarget));
}

void NuclearSystem::computeQSystematics(std::vector<double>& xA, std::vector<double>& yQ) const {
    xA.clear(); yQ.clear();
    for (int a = 4; a <= 240; a += 2) {
        int z = (int)std::round(a / 2.1);
        double Q = computeQValue(z, a, 0, 1, z, a + 1, 0, 0);
        xA.push_back((double)a);
        yQ.push_back(Q);
    }
}

void NuclearSystem::exportQValuesCSV(const std::string& fn) const {
    std::vector<double> xA, yQ;
    computeQSystematics(xA, yQ);
    std::ofstream f(fn);
    f << "A,Q_MeV\n";
    for (size_t i = 0; i < xA.size(); ++i)
        f << xA[i] << "," << yQ[i] << "\n";
}

// =====================================================================
//  33. RELATIVISTIC KINEMATICS
// =====================================================================

void NuclearSystem::computeLorentzBoost(double mass, double pmax,
    std::vector<double>& xP, std::vector<double>& yGamma,
    std::vector<double>& yBeta) const {
    xP.clear(); yGamma.clear(); yBeta.clear();
    int N = 300;
    for (int i = 0; i <= N; ++i) {
        double p = pmax * i / N;
        double E = std::sqrt(p * p + mass * mass);
        double gamma = E / mass;
        double beta  = p / E;
        xP.push_back(p);
        yGamma.push_back(gamma);
        yBeta.push_back(beta);
    }
}

void NuclearSystem::computeRapidity(double mass, double pmax,
    std::vector<double>& xP, std::vector<double>& yRap) const {
    xP.clear(); yRap.clear();
    int N = 300;
    for (int i = 1; i <= N; ++i) {
        double p = pmax * i / N;
        double E = std::sqrt(p * p + mass * mass);
        double y = 0.5 * std::log((E + p) / (E - p));
        xP.push_back(p);
        yRap.push_back(y);
    }
}

void NuclearSystem::exportRelKinematicsCSV(const std::string& fn, double mass) const {
    std::vector<double> xP, yG, yB;
    computeLorentzBoost(mass, mass * 10.0, xP, yG, yB);
    std::ofstream f(fn);
    f << "p_MeV,gamma,beta\n";
    for (size_t i = 0; i < xP.size(); ++i)
        f << xP[i] << "," << yG[i] << "," << yB[i] << "\n";
}

// =====================================================================
//  34. MANDELSTAM VARIABLES
// =====================================================================

void NuclearSystem::computeMandelstam(double m1, double m2, double m3, double m4, double smax,
    std::vector<double>& xS, std::vector<double>& yT, std::vector<double>& yU) const {
    xS.clear(); yT.clear(); yU.clear();
    double sth = std::pow(m1 + m2, 2.0);
    double sumM2 = m1 * m1 + m2 * m2 + m3 * m3 + m4 * m4;
    int N = 300;
    for (int i = 1; i <= N; ++i) {
        double s = sth + (smax - sth) * i / N;
        double t = -(s - sth) / 2.0;
        double u = sumM2 - s - t;
        xS.push_back(s);
        yT.push_back(t);
        yU.push_back(u);
    }
}

void NuclearSystem::exportMandelstamCSV(const std::string& fn) const {
    std::vector<double> xS, yT, yU;
    computeMandelstam(m_p_MeV, m_p_MeV, m_p_MeV, m_p_MeV, 1e7, xS, yT, yU);
    std::ofstream f(fn);
    f << "s_MeV2,t_MeV2,u_MeV2\n";
    for (size_t i = 0; i < xS.size(); ++i)
        f << xS[i] << "," << yT[i] << "," << yU[i] << "\n";
}

// =====================================================================
//  35. RUTHERFORD & MOTT
// =====================================================================

void NuclearSystem::computeRutherford(int Z1, int Z2, double E_MeV,
    std::vector<double>& xTheta, std::vector<double>& yDsDo) const {
    xTheta.clear(); yDsDo.clear();
    int N = 200;
    double a_scat = Z1 * Z2 * e2_MeV_fm / (4.0 * E_MeV);
    for (int i = 1; i <= N; ++i) {
        double theta = PI * i / N;
        if (theta < 0.05) continue;
        double ds = a_scat * a_scat / std::pow(std::sin(theta / 2.0), 4.0);
        xTheta.push_back(theta * 180.0 / PI);
        yDsDo.push_back(ds);
    }
}

void NuclearSystem::computeMott(int Z1, int Z2, double E_MeV,
    std::vector<double>& xTheta, std::vector<double>& yDsDo) const {
    xTheta.clear(); yDsDo.clear();
    int N = 200;
    double a_scat = Z1 * Z2 * e2_MeV_fm / (4.0 * E_MeV);
    double beta2 = 2.0 * E_MeV / m_e_MeV;
    if (beta2 > 1.0) beta2 = 0.999;
    for (int i = 1; i <= N; ++i) {
        double theta = PI * i / N;
        if (theta < 0.05) continue;
        double ruth = a_scat * a_scat / std::pow(std::sin(theta / 2.0), 4.0);
        double mott = ruth * (1.0 - beta2 * std::sin(theta / 2.0) * std::sin(theta / 2.0));
        xTheta.push_back(theta * 180.0 / PI);
        yDsDo.push_back(mott);
    }
}

void NuclearSystem::exportRutherfordCSV(const std::string& fn, int Z1, int Z2, double E_MeV) const {
    std::vector<double> xT, yD;
    computeRutherford(Z1, Z2, E_MeV, xT, yD);
    std::ofstream f(fn);
    f << "theta_deg,dSigma_dOmega_fm2\n";
    for (size_t i = 0; i < xT.size(); ++i)
        f << xT[i] << "," << yD[i] << "\n";
}

// =====================================================================
//  36. DEEP INELASTIC SCATTERING
// =====================================================================

void NuclearSystem::computeStructureFunctions(double Q2,
    std::vector<double>& xBj, std::vector<double>& yF2,
    std::vector<double>& yF1) const {
    xBj.clear(); yF2.clear(); yF1.clear();
    int N = 200;
    for (int i = 1; i <= N; ++i) {
        double x = (double)i / N;
        // Simple parton model: u-valence + d-valence
        double uv = 1.74 * std::pow(x, 0.5) * std::pow(1.0 - x, 3.0);
        double dv = 0.76 * std::pow(x, 0.5) * std::pow(1.0 - x, 4.0);
        double F2 = x * (4.0 / 9.0 * uv + 1.0 / 9.0 * dv);
        double F1 = F2 / (2.0 * x); // Callan-Gross
        xBj.push_back(x);
        yF2.push_back(F2);
        yF1.push_back(F1);
    }
}

void NuclearSystem::exportDISCSV(const std::string& fn, double Q2) const {
    std::vector<double> xB, yF2, yF1;
    computeStructureFunctions(Q2, xB, yF2, yF1);
    std::ofstream f(fn);
    f << "x_Bj,F2,F1\n";
    for (size_t i = 0; i < xB.size(); ++i)
        f << xB[i] << "," << yF2[i] << "," << yF1[i] << "\n";
}

// =====================================================================
//  37. QUARK MODEL
// =====================================================================

void NuclearSystem::computeHadronMasses(std::vector<std::string>& names,
    std::vector<double>& masses) const {
    names.clear(); masses.clear();
    double mu = 336.0, md = 340.0, ms = 486.0; // constituent masses MeV
    names.push_back("pi+"); masses.push_back(mu + md);
    names.push_back("K+");  masses.push_back(mu + ms);
    names.push_back("K0");  masses.push_back(md + ms);
    names.push_back("eta"); masses.push_back((mu + md + 2.0 * ms) / 2.0);
    names.push_back("p");   masses.push_back(2.0 * mu + md);
    names.push_back("n");   masses.push_back(mu + 2.0 * md);
    names.push_back("Sigma+"); masses.push_back(2.0 * mu + ms);
    names.push_back("Lambda"); masses.push_back(mu + md + ms);
    names.push_back("Xi0");    masses.push_back(mu + 2.0 * ms);
    names.push_back("Omega-"); masses.push_back(3.0 * ms);
}

void NuclearSystem::computeGellMannOkubo(std::vector<double>& xIdx,
    std::vector<double>& yMass) const {
    xIdx.clear(); yMass.clear();
    // Baryon octet: N, Lambda, Sigma, Xi
    double mN = 939.0, mL = 1116.0, mS = 1193.0, mX = 1318.0;
    xIdx = {0, 1, 2, 3};
    yMass = {mN, mL, mS, mX};
}

void NuclearSystem::exportQuarkModelCSV(const std::string& fn) const {
    std::vector<std::string> names;
    std::vector<double> masses;
    computeHadronMasses(names, masses);
    std::ofstream f(fn);
    f << "particle,mass_MeV\n";
    for (size_t i = 0; i < names.size(); ++i)
        f << names[i] << "," << masses[i] << "\n";
}

// =====================================================================
//  38. CKM MATRIX
// =====================================================================

void NuclearSystem::computeCKMMatrix(double lambda, double A_ckm, double rhobar, double etabar,
    std::array<std::array<double,3>,3>& Vabs) const {
    double l2 = lambda * lambda;
    double l3 = l2 * lambda;
    double l4 = l3 * lambda;
    Vabs[0][0] = 1.0 - l2 / 2.0;                         // Vud
    Vabs[0][1] = lambda;                                    // Vus
    Vabs[0][2] = A_ckm * l3 * std::sqrt(rhobar * rhobar + etabar * etabar); // Vub
    Vabs[1][0] = lambda;                                    // Vcd
    Vabs[1][1] = 1.0 - l2 / 2.0;                          // Vcs
    Vabs[1][2] = A_ckm * l2;                               // Vcb
    Vabs[2][0] = A_ckm * l3 * std::sqrt((1.0 - rhobar) * (1.0 - rhobar) + etabar * etabar); // Vtd
    Vabs[2][1] = A_ckm * l2;                               // Vts
    Vabs[2][2] = 1.0 - A_ckm * A_ckm * l4 / 2.0;         // Vtb
}

void NuclearSystem::computeUnitarityTriangle(double lambda, double A_ckm, double rhobar, double etabar,
    std::vector<double>& xTri, std::vector<double>& yTri) const {
    xTri = {0.0, rhobar, 1.0, 0.0};
    yTri = {0.0, etabar, 0.0, 0.0};
}

void NuclearSystem::exportCKMCSV(const std::string& fn) const {
    std::array<std::array<double,3>,3> V;
    computeCKMMatrix(0.22650, 0.790, 0.141, 0.357, V);
    std::ofstream f(fn);
    f << "i,j,Vij\n";
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            f << i << "," << j << "," << V[i][j] << "\n";
}

// =====================================================================
//  39. NEUTRINO OSCILLATIONS
// =====================================================================

void NuclearSystem::computeNeutrinoOscillation(double dm2, double sin2theta, double L_km, double Emax,
    std::vector<double>& xE, std::vector<double>& yProb) const {
    xE.clear(); yProb.clear();
    int N = 500;
    for (int i = 1; i <= N; ++i) {
        double E = Emax * i / N; // GeV
        double arg = 1.27 * dm2 * L_km / E;
        double P = 1.0 - sin2theta * std::sin(arg) * std::sin(arg);
        xE.push_back(E);
        yProb.push_back(P);
    }
}

void NuclearSystem::computeNeutrinoOscVsL(double dm2, double sin2theta, double E_GeV, double Lmax,
    std::vector<double>& xL, std::vector<double>& yProb) const {
    xL.clear(); yProb.clear();
    int N = 500;
    for (int i = 0; i <= N; ++i) {
        double L = Lmax * i / N;
        double arg = 1.27 * dm2 * L / E_GeV;
        double P = 1.0 - sin2theta * std::sin(arg) * std::sin(arg);
        xL.push_back(L);
        yProb.push_back(P);
    }
}

void NuclearSystem::exportNeutrinoOscCSV(const std::string& fn, double dm2, double sin2theta) const {
    std::vector<double> xE, yP;
    computeNeutrinoOscillation(dm2, sin2theta, 300.0, 10.0, xE, yP);
    std::ofstream f(fn);
    f << "E_GeV,P_survival\n";
    for (size_t i = 0; i < xE.size(); ++i)
        f << xE[i] << "," << yP[i] << "\n";
}

// =====================================================================
//  40. HIGGS MECHANISM (TOY MODEL)
// =====================================================================

void NuclearSystem::computeHiggsPotential(double mu2, double lam,
    std::vector<double>& xPhi, std::vector<double>& yV) const {
    xPhi.clear(); yV.clear();
    double vev = (mu2 > 0 && lam > 0) ? std::sqrt(mu2 / lam) : 1.0;
    double phiMax = 2.0 * vev;
    int N = 300;
    for (int i = -N; i <= N; ++i) {
        double phi = phiMax * i / N;
        double V = -mu2 * phi * phi + lam * std::pow(phi, 4.0);
        xPhi.push_back(phi);
        yV.push_back(V);
    }
}

void NuclearSystem::exportHiggsCSV(const std::string& fn, double mu2, double lam) const {
    std::vector<double> xP, yV;
    computeHiggsPotential(mu2, lam, xP, yV);
    std::ofstream f(fn);
    f << "phi,V\n";
    for (size_t i = 0; i < xP.size(); ++i)
        f << xP[i] << "," << yV[i] << "\n";
}

// =====================================================================
//  41. RUNNING COUPLING CONSTANTS
// =====================================================================

void NuclearSystem::computeRunningAlphaQED(double Qmax,
    std::vector<double>& xQ, std::vector<double>& yAlpha) const {
    xQ.clear(); yAlpha.clear();
    double alpha0 = alpha_em;
    int N = 300;
    for (int i = 1; i <= N; ++i) {
        double Q = Qmax * i / N; // GeV
        double Q_MeV = Q * 1000.0;
        double logRatio = std::log(Q_MeV * Q_MeV / (m_e_MeV * m_e_MeV));
        double a = alpha0 / (1.0 - alpha0 / (3.0 * PI) * logRatio);
        xQ.push_back(Q);
        yAlpha.push_back(1.0 / a);
    }
}

void NuclearSystem::computeRunningAlphaQCD(double Qmax, double LambdaQCD, int nf,
    std::vector<double>& xQ, std::vector<double>& yAlphaS) const {
    xQ.clear(); yAlphaS.clear();
    int N = 300;
    double b0 = (33.0 - 2.0 * nf) / (12.0 * PI);
    for (int i = 1; i <= N; ++i) {
        double Q = LambdaQCD + (Qmax - LambdaQCD) * i / N;
        double logRatio = std::log(Q * Q / (LambdaQCD * LambdaQCD));
        if (logRatio < 0.1) logRatio = 0.1;
        double alphaS = 1.0 / (b0 * logRatio);
        xQ.push_back(Q);
        yAlphaS.push_back(alphaS);
    }
}

void NuclearSystem::exportRunningCouplingCSV(const std::string& fn) const {
    std::vector<double> xQ, yA;
    computeRunningAlphaQCD(1000.0, 0.217, 5, xQ, yA);
    std::ofstream f(fn);
    f << "Q_GeV,alpha_s\n";
    for (size_t i = 0; i < xQ.size(); ++i)
        f << xQ[i] << "," << yA[i] << "\n";
}

// =====================================================================
//  42. QED TREE-LEVEL CROSS SECTIONS
// =====================================================================

void NuclearSystem::computeEpEmToMuMu(double smax,
    std::vector<double>& xSqrtS, std::vector<double>& ySigma) const {
    xSqrtS.clear(); ySigma.clear();
    double sth = 4.0 * m_mu_MeV * m_mu_MeV;
    int N = 300;
    for (int i = 1; i <= N; ++i) {
        double s = sth + (smax * smax - sth) * i / N;
        if (s <= sth) continue;
        double sqrtS = std::sqrt(s);
        double sigma_fm2 = 4.0 * PI * alpha_em * alpha_em / (3.0 * s)
                         * hbar_MeV_fm * hbar_MeV_fm;
        double sigma_nb = sigma_fm2 / 1e-7 * barn_fm2; // actually let's just use natural
        xSqrtS.push_back(sqrtS);
        ySigma.push_back(sigma_fm2 / barn_fm2);  // barn
    }
}

void NuclearSystem::computeComptonCrossSection(double Emax,
    std::vector<double>& xE, std::vector<double>& ySigma) const {
    xE.clear(); ySigma.clear();
    double r0 = e2_MeV_fm / m_e_MeV;   // classical electron radius (fm)
    double sigmaT = 8.0 * PI * r0 * r0 / 3.0; // Thomson cross-section (fm^2)
    int N = 300;
    for (int i = 1; i <= N; ++i) {
        double Eg = Emax * i / N;   // MeV
        double x  = Eg / m_e_MeV;
        double sig;
        if (x < 0.01) {
            sig = sigmaT;
        } else {
            // Klein-Nishina total
            sig = sigmaT * 3.0 / (4.0 * x) * (
                (1.0 + x) / (x * x * x) * (2.0 * x * (1.0 + x) / (1.0 + 2.0 * x) - std::log(1.0 + 2.0 * x))
                + std::log(1.0 + 2.0 * x) / (2.0 * x) - (1.0 + 3.0 * x) / std::pow(1.0 + 2.0 * x, 2.0));
        }
        xE.push_back(Eg);
        ySigma.push_back(sig / barn_fm2);
    }
}

void NuclearSystem::exportQEDCrossSectionsCSV(const std::string& fn) const {
    std::vector<double> xE, yS;
    computeComptonCrossSection(10.0, xE, yS);
    std::ofstream f(fn);
    f << "Egamma_MeV,sigma_barn\n";
    for (size_t i = 0; i < xE.size(); ++i)
        f << xE[i] << "," << yS[i] << "\n";
}

// =====================================================================
//  43. NUCLEAR REACTOR PHYSICS
// =====================================================================

double NuclearSystem::fourFactorFormula(double eta, double f, double p, double eps) const {
    return eta * f * p * eps;
}

void NuclearSystem::computeNeutronLifecycle(double k, double l, double tmax,
    std::vector<double>& xT, std::vector<double>& yN) const {
    xT.clear(); yN.clear();
    int N = 300;
    double n = 1.0;
    double dt = tmax / N;
    for (int i = 0; i <= N; ++i) {
        double t = dt * i;
        n = std::exp((k - 1.0) * t / l);
        xT.push_back(t);
        yN.push_back(n);
    }
}

void NuclearSystem::exportReactorCSV(const std::string& fn) const {
    std::vector<double> xT, yN;
    computeNeutronLifecycle(1.0, 0.001, 0.1, xT, yN);
    std::ofstream f(fn);
    f << "t_s,n_rel\n";
    for (size_t i = 0; i < xT.size(); ++i)
        f << xT[i] << "," << yN[i] << "\n";
}

// =====================================================================
//  44. NEUTRON MODERATION & DIFFUSION
// =====================================================================

double NuclearSystem::moderationXi(double A_mass) const {
    if (A_mass <= 1.0) return 1.0;
    double a = (A_mass - 1.0) / (A_mass + 1.0);
    return 1.0 + a * a / (2.0) * std::log(a);
}

void NuclearSystem::computeNeutronDiffusion(double D, double SigmaA, double S0, double Lslab,
    std::vector<double>& xPos, std::vector<double>& yFlux) const {
    xPos.clear(); yFlux.clear();
    double L2 = D / SigmaA;
    double L  = std::sqrt(L2);
    int N = 200;
    for (int i = 0; i <= N; ++i) {
        double x = Lslab * i / N;
        double phi = S0 / SigmaA * (1.0 - std::cosh((x - Lslab / 2.0) / L) / std::cosh(Lslab / (2.0 * L)));
        if (phi < 0) phi = 0;
        xPos.push_back(x);
        yFlux.push_back(phi);
    }
}

void NuclearSystem::exportNeutronDiffusionCSV(const std::string& fn, double D, double SigmaA) const {
    std::vector<double> xP, yF;
    computeNeutronDiffusion(D, SigmaA, 1e12, 100.0, xP, yF);
    std::ofstream f(fn);
    f << "x_cm,flux_cm2s\n";
    for (size_t i = 0; i < xP.size(); ++i)
        f << xP[i] << "," << yF[i] << "\n";
}

// =====================================================================
//  45. DOSIMETRY
// =====================================================================

void NuclearSystem::computeDoseVsDistance(double activity_Bq, double energy_MeV, double attCoeff,
    std::vector<double>& xDist, std::vector<double>& yDose) const {
    xDist.clear(); yDose.clear();
    int N = 200;
    for (int i = 1; i <= N; ++i) {
        double r = 0.1 + 10.0 * i / N; // m
        double dose = activity_Bq * energy_MeV * 1.602e-13
                    / (4.0 * PI * r * r) * std::exp(-attCoeff * r);
        xDist.push_back(r);
        yDose.push_back(dose);
    }
}

void NuclearSystem::exportDosimetryCSV(const std::string& fn, double activity, double energy) const {
    std::vector<double> xD, yDo;
    computeDoseVsDistance(activity, energy, 0.1, xD, yDo);
    std::ofstream f(fn);
    f << "distance_m,dose_rate_Gy_s\n";
    for (size_t i = 0; i < xD.size(); ++i)
        f << xD[i] << "," << yDo[i] << "\n";
}

// =====================================================================
//  46. BETHE-BLOCH STOPPING POWER
// =====================================================================

void NuclearSystem::computeBetheBloch(int Zproj, double massProj, int Ztarget, double Atarget,
    double Iexc_eV,
    std::vector<double>& xE, std::vector<double>& yDeDx) const {
    xE.clear(); yDeDx.clear();
    double I_MeV = Iexc_eV * 1e-6;
    double K = 0.307075; // MeV cm^2/g
    int N = 300;
    for (int i = 1; i <= N; ++i) {
        double T = 0.1 + 10000.0 * i / N;  // kinetic energy MeV
        double gamma = 1.0 + T / massProj;
        double beta2 = 1.0 - 1.0 / (gamma * gamma);
        if (beta2 < 1e-6) beta2 = 1e-6;
        double beta = std::sqrt(beta2);
        double Tmax = 2.0 * m_e_MeV * beta2 * gamma * gamma
                    / (1.0 + 2.0 * gamma * m_e_MeV / massProj + std::pow(m_e_MeV / massProj, 2.0));
        double arg = 2.0 * m_e_MeV * beta2 * gamma * gamma * Tmax / (I_MeV * I_MeV);
        if (arg < 1.0) arg = 1.0;
        double dEdx = K * Zproj * Zproj * Ztarget / Atarget / beta2
                    * (0.5 * std::log(arg) - beta2);
        if (dEdx < 0) dEdx = 0;
        xE.push_back(T);
        yDeDx.push_back(dEdx);
    }
}

void NuclearSystem::computeBraggPeak(int Zproj, double massProj, int Ztarget, double Atarget,
    double Iexc_eV, double E0,
    std::vector<double>& xDepth, std::vector<double>& yDeDx) const {
    xDepth.clear(); yDeDx.clear();
    double T = E0;
    double dx = 0.01; // g/cm^2
    double depth = 0;
    double I_MeV = Iexc_eV * 1e-6;
    double K = 0.307075;
    while (T > 0.1 && depth < 100.0) {
        double gamma = 1.0 + T / massProj;
        double beta2 = 1.0 - 1.0 / (gamma * gamma);
        if (beta2 < 1e-6) break;
        double Tmax = 2.0 * m_e_MeV * beta2 * gamma * gamma
                    / (1.0 + 2.0 * gamma * m_e_MeV / massProj + std::pow(m_e_MeV / massProj, 2.0));
        double arg = 2.0 * m_e_MeV * beta2 * gamma * gamma * Tmax / (I_MeV * I_MeV);
        if (arg < 1.0) arg = 1.0;
        double dEdx = K * Zproj * Zproj * Ztarget / Atarget / beta2
                    * (0.5 * std::log(arg) - beta2);
        if (dEdx < 0) dEdx = 0;
        xDepth.push_back(depth);
        yDeDx.push_back(dEdx);
        T -= dEdx * dx;
        depth += dx;
    }
}

void NuclearSystem::exportBetheBlochCSV(const std::string& fn, int Zproj, double massProj,
    int Ztarget, double Atarget) const {
    std::vector<double> xE, yD;
    computeBetheBloch(Zproj, massProj, Ztarget, Atarget, 78.0, xE, yD);
    std::ofstream f(fn);
    f << "T_MeV,dEdx_MeVcm2g\n";
    for (size_t i = 0; i < xE.size(); ++i)
        f << xE[i] << "," << yD[i] << "\n";
}

// =====================================================================
//  47. CHERENKOV RADIATION
// =====================================================================

double NuclearSystem::cherenkovAngle(double beta, double n) const {
    if (beta * n < 1.0) return 0.0;
    return std::acos(1.0 / (beta * n));
}

void NuclearSystem::computeCherenkovYield(double n, double pmax, double mass,
    std::vector<double>& xP, std::vector<double>& yPhotons) const {
    xP.clear(); yPhotons.clear();
    int N = 300;
    double betaTh = 1.0 / n;
    for (int i = 1; i <= N; ++i) {
        double p = pmax * i / N;
        double E = std::sqrt(p * p + mass * mass);
        double beta = p / E;
        if (beta <= betaTh) { xP.push_back(p); yPhotons.push_back(0); continue; }
        double sin2 = 1.0 - 1.0 / (beta * beta * n * n);
        double dNdx = 2.0 * PI * alpha_em * sin2 * (1.0 / 300.0 - 1.0 / 700.0) * 1e7;
        xP.push_back(p);
        yPhotons.push_back(dNdx);
    }
}

void NuclearSystem::computeCherenkovSpectrum(double beta, double n, double lMin, double lMax,
    std::vector<double>& xLambda, std::vector<double>& yDNdL) const {
    xLambda.clear(); yDNdL.clear();
    if (beta * n < 1.0) return;
    double sin2 = 1.0 - 1.0 / (beta * beta * n * n);
    int N = 200;
    for (int i = 1; i <= N; ++i) {
        double lam = lMin + (lMax - lMin) * i / N; // nm
        double dN = 2.0 * PI * alpha_em * sin2 / (lam * lam) * 1e7;
        xLambda.push_back(lam);
        yDNdL.push_back(dN);
    }
}

void NuclearSystem::exportCherenkovCSV(const std::string& fn, double n, double mass) const {
    std::vector<double> xP, yPh;
    computeCherenkovYield(n, mass * 5.0, mass, xP, yPh);
    std::ofstream f(fn);
    f << "p_MeV,photons_per_cm\n";
    for (size_t i = 0; i < xP.size(); ++i)
        f << xP[i] << "," << yPh[i] << "\n";
}

// =====================================================================
//  48. SYNCHROTRON RADIATION
// =====================================================================

void NuclearSystem::computeSynchrotronSpectrum(double E_GeV, double B_T, double mass_MeV,
    std::vector<double>& xOmega, std::vector<double>& yPower) const {
    xOmega.clear(); yPower.clear();
    double gamma = E_GeV * 1000.0 / mass_MeV;
    double rho = E_GeV * 1e9 * 1.602e-19 / (c_m_per_s * B_T * 1.602e-19) * 1e-9; // bending radius (m)
    if (rho < 1e-10) rho = 1.0;
    double omega_c = 1.5 * gamma * gamma * gamma * c_m_per_s / rho;
    int N = 300;
    for (int i = 1; i <= N; ++i) {
        double xi = 3.0 * (double)i / N;
        double omega = xi * omega_c;
        // Modified Bessel K_{5/3} approximation for spectrum
        double S;
        if (xi < 0.01)
            S = 2.15 * std::pow(xi, 1.0 / 3.0);
        else if (xi > 5.0)
            S = std::sqrt(PI * xi / 2.0) * std::exp(-xi);
        else
            S = 1.8 * std::pow(xi, 0.3) * std::exp(-xi);
        xOmega.push_back(omega);
        yPower.push_back(S);
    }
}

void NuclearSystem::exportSynchrotronCSV(const std::string& fn, double E_GeV, double B_T) const {
    std::vector<double> xO, yP;
    computeSynchrotronSpectrum(E_GeV, B_T, m_e_MeV, xO, yP);
    std::ofstream f(fn);
    f << "omega_Hz,spectral_power_arb\n";
    for (size_t i = 0; i < xO.size(); ++i)
        f << xO[i] << "," << yP[i] << "\n";
}

// =====================================================================
//  49. COSMIC RAY SHOWERS
// =====================================================================

void NuclearSystem::computeHeitlerShower(double E0_GeV, double Ec_MeV,
    std::vector<double>& xDepth, std::vector<double>& yN) const {
    xDepth.clear(); yN.clear();
    double Ec_GeV = Ec_MeV / 1000.0;
    double X0 = 37.0;  // g/cm^2 for air
    double tMax = std::log(E0_GeV / Ec_GeV) / std::log(2.0);
    int N = 200;
    for (int i = 0; i <= N; ++i) {
        double t = 2.0 * tMax * i / N;
        double X = X0 * t;
        double Npart = std::pow(2.0, t) * std::exp(-(t - tMax) * (t - tMax) / (2.0 * tMax));
        xDepth.push_back(X);
        yN.push_back(Npart);
    }
}

void NuclearSystem::computeLateralDistribution(double E0_GeV, double Rm,
    std::vector<double>& xR, std::vector<double>& yDensity) const {
    xR.clear(); yDensity.clear();
    double Nmax = E0_GeV / 0.085; // Ec ~ 85 MeV
    int N = 200;
    for (int i = 1; i <= N; ++i) {
        double r = 5.0 * Rm * i / N;
        double rho = Nmax / (2.0 * PI * Rm * Rm)
                   * std::pow(r / Rm, -1.0) * std::pow(1.0 + r / Rm, -4.5);
        xR.push_back(r);
        yDensity.push_back(rho);
    }
}

void NuclearSystem::exportCosmicShowerCSV(const std::string& fn, double E0_GeV) const {
    std::vector<double> xD, yN;
    computeHeitlerShower(E0_GeV, 85.0, xD, yN);
    std::ofstream f(fn);
    f << "depth_gcm2,Nparticles\n";
    for (size_t i = 0; i < xD.size(); ++i)
        f << xD[i] << "," << yN[i] << "\n";
}

// =====================================================================
//  50. MONTE CARLO PARTICLE TRANSPORT
// =====================================================================

void NuclearSystem::computeExponentialAttenuation(double SigmaT, double xmax,
    std::vector<double>& xPos, std::vector<double>& yIntensity) const {
    xPos.clear(); yIntensity.clear();
    int N = 200;
    for (int i = 0; i <= N; ++i) {
        double x = xmax * i / N;
        xPos.push_back(x);
        yIntensity.push_back(std::exp(-SigmaT * x));
    }
}

void NuclearSystem::runSimpleMC(double SigmaT, double xmax, int nParticles,
    std::vector<double>& xBin, std::vector<double>& yCount) const {
    int nBins = 50;
    xBin.resize(nBins); yCount.resize(nBins, 0.0);
    double dx = xmax / nBins;
    for (int i = 0; i < nBins; ++i)
        xBin[i] = (i + 0.5) * dx;

    std::mt19937 rng(42);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    for (int p = 0; p < nParticles; ++p) {
        double x = 0;
        while (x < xmax) {
            double step = -std::log(uni(rng)) / SigmaT;
            x += step;
            if (x < xmax) {
                int bin = (int)(x / dx);
                if (bin >= 0 && bin < nBins) yCount[bin] += 1.0;
            }
        }
    }
    for (int i = 0; i < nBins; ++i)
        yCount[i] /= (nParticles * dx);
}

void NuclearSystem::exportMonteCarloCSV(const std::string& fn, double SigmaT, int nParticles) const {
    std::vector<double> xB, yC;
    runSimpleMC(SigmaT, 10.0, nParticles, xB, yC);
    std::ofstream f(fn);
    f << "x,interaction_density\n";
    for (size_t i = 0; i < xB.size(); ++i)
        f << xB[i] << "," << yC[i] << "\n";
}
