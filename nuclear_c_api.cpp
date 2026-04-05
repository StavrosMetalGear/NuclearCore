#include "nuclear_c_api.h"
#include "NuclearSystem.h"
#include <vector>
#include <algorithm>

static inline NuclearSystem* cast(NP_Handle h) { return reinterpret_cast<NuclearSystem*>(h); }

// ── Lifecycle ──────────────────────────────────────────────────────
NP_Handle np_create(void) { return reinterpret_cast<NP_Handle>(new NuclearSystem()); }
void np_destroy(NP_Handle h) { delete cast(h); }

// ── Scalar wrappers ────────────────────────────────────────────────
double np_binding_energy_semf(NP_Handle h, int Z, int A) { return cast(h)->bindingEnergySEMF(Z, A); }
double np_mass_excess(NP_Handle h, int Z, int A) { return cast(h)->massExcess(Z, A); }
double np_nuclear_radius(NP_Handle h, int A) { return cast(h)->nuclearRadius(A); }
double np_fermi_energy(NP_Handle h, int A) { return cast(h)->fermiEnergy(A); }
double np_symmetry_energy(NP_Handle h, int Z, int A) { return cast(h)->symmetryEnergy(Z, A); }
double np_pairing_delta(NP_Handle h, int A) { return cast(h)->pairingDelta(A); }
double np_level_density_bethe(NP_Handle h, int A, double E) { return cast(h)->levelDensityBethe(A, E); }
double np_alpha_half_life(NP_Handle h, int Z, int A, double Q) { return cast(h)->alphaHalfLife(Z, A, Q); }
double np_radiocarbon_age(NP_Handle h, double ratio) { return cast(h)->radiocarbonAge(ratio); }
double np_q_value(NP_Handle h, int Z1,int A1,int Z2,int A2,int Z3,int A3,int Z4,int A4) {
    return cast(h)->computeQValue(Z1,A1,Z2,A2,Z3,A3,Z4,A4);
}
double np_threshold_energy(NP_Handle h, double Q, double mp, double mt) {
    return cast(h)->thresholdEnergy(Q, mp, mt);
}
double np_four_factor(NP_Handle h, double eta, double f, double p, double eps) {
    return cast(h)->fourFactorFormula(eta, f, p, eps);
}
double np_moderation_xi(NP_Handle h, double A) { return cast(h)->moderationXi(A); }
double np_cherenkov_angle(NP_Handle h, double beta, double n) { return cast(h)->cherenkovAngle(beta, n); }
double np_quadrupole_moment(NP_Handle h, int Z, int A, double b2) { return cast(h)->quadrupoleMoment(Z, A, b2); }
double np_internal_conversion(NP_Handle h, int Z, int L, double Eg) { return cast(h)->internalConversionCoeff(Z, L, Eg); }

// ── Helpers to copy vectors to caller buffer ───────────────────────
static int copyVecs(const std::vector<double>& a, const std::vector<double>& b,
                    double* oA, double* oB, int bufLen) {
    int n = std::min((int)a.size(), bufLen);
    for (int i = 0; i < n; ++i) { oA[i] = a[i]; oB[i] = b[i]; }
    return n;
}

// ── Array-output wrappers ──────────────────────────────────────────
int np_compute_semf_curve(NP_Handle h, int Amax, double* oA, double* oBA, int buf) {
    std::vector<double> xA, yBA; cast(h)->computeSEMFvsA(Amax, xA, yBA);
    return copyVecs(xA, yBA, oA, oBA, buf);
}
int np_compute_binding_curve(NP_Handle h, double* oA, double* oBA, int buf) {
    std::vector<double> xA, yBA; cast(h)->computeBindingCurve(xA, yBA);
    return copyVecs(xA, yBA, oA, oBA, buf);
}
int np_compute_charge_density(NP_Handle h, int A, double* oR, double* oRho, int buf) {
    std::vector<double> xR, yRho; cast(h)->computeChargeDensity(A, xR, yRho);
    return copyVecs(xR, yRho, oR, oRho, buf);
}
int np_compute_beta_spectrum(NP_Handle h, int Z, double E0, double* oE, double* oN, int buf) {
    std::vector<double> xE, yN; cast(h)->computeBetaSpectrum(Z, E0, xE, yN);
    return copyVecs(xE, yN, oE, oN, buf);
}
int np_compute_rutherford(NP_Handle h, int Z1, int Z2, double E,
                          double* oT, double* oD, int buf) {
    std::vector<double> xT, yD; cast(h)->computeRutherford(Z1, Z2, E, xT, yD);
    return copyVecs(xT, yD, oT, oD, buf);
}
int np_compute_breit_wigner(NP_Handle h, double E0, double G, double GA, double GB,
                            double J, double s1, double s2,
                            double* oE, double* oS, int buf) {
    std::vector<double> xE, yS; cast(h)->computeBreitWigner(E0, G, GA, GB, J, s1, s2, xE, yS);
    return copyVecs(xE, yS, oE, oS, buf);
}
int np_compute_bethe_bloch(NP_Handle h, int Zp, double mp, int Zt, double At, double I,
                           double* oE, double* oD, int buf) {
    std::vector<double> xE, yD; cast(h)->computeBetheBloch(Zp, mp, Zt, At, I, xE, yD);
    return copyVecs(xE, yD, oE, oD, buf);
}
int np_compute_neutrino_osc(NP_Handle h, double dm2, double s2t, double L, double Emax,
                            double* oE, double* oP, int buf) {
    std::vector<double> xE, yP; cast(h)->computeNeutrinoOscillation(dm2, s2t, L, Emax, xE, yP);
    return copyVecs(xE, yP, oE, oP, buf);
}
int np_compute_exponential_atten(NP_Handle h, double ST, double xm,
                                 double* oX, double* oI, int buf) {
    std::vector<double> xP, yI; cast(h)->computeExponentialAttenuation(ST, xm, xP, yI);
    return copyVecs(xP, yI, oX, oI, buf);
}

// ── CSV exports ────────────────────────────────────────────────────
void np_export_semf_csv(NP_Handle h, const char* fn, int Amax) {
    cast(h)->exportSEMFCSV(fn, Amax);
}
void np_export_binding_curve_csv(NP_Handle h, const char* fn) {
    cast(h)->exportBindingCurveCSV(fn);
}
void np_export_alpha_decay_csv(NP_Handle h, const char* fn, int Z) {
    cast(h)->exportAlphaDecayCSV(fn, Z);
}
void np_export_beta_decay_csv(NP_Handle h, const char* fn, int Z, double E0) {
    cast(h)->exportBetaDecayCSV(fn, Z, E0);
}
void np_export_rutherford_csv(NP_Handle h, const char* fn, int Z1, int Z2, double E) {
    cast(h)->exportRutherfordCSV(fn, Z1, Z2, E);
}
void np_export_bethe_bloch_csv(NP_Handle h, const char* fn,
                               int Zp, double mp, int Zt, double At) {
    cast(h)->exportBetheBlochCSV(fn, Zp, mp, Zt, At);
}
