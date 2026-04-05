#pragma once
#include "NuclearExport.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef void* NP_Handle;

// ── Lifecycle ──────────────────────────────────────────────────────
NUC_API NP_Handle np_create(void);
NUC_API void      np_destroy(NP_Handle h);

// ── 1. SEMF ────────────────────────────────────────────────────────
NUC_API double np_binding_energy_semf(NP_Handle h, int Z, int A);
NUC_API double np_mass_excess(NP_Handle h, int Z, int A);
NUC_API double np_nuclear_radius(NP_Handle h, int A);

// ── 5. Fermi Gas ───────────────────────────────────────────────────
NUC_API double np_fermi_energy(NP_Handle h, int A);
NUC_API double np_symmetry_energy(NP_Handle h, int Z, int A);

// ── 10. Pairing ────────────────────────────────────────────────────
NUC_API double np_pairing_delta(NP_Handle h, int A);

// ── 11. Level Density ──────────────────────────────────────────────
NUC_API double np_level_density_bethe(NP_Handle h, int A, double E);

// ── 13. Alpha Decay ────────────────────────────────────────────────
NUC_API double np_alpha_half_life(NP_Handle h, int Z, int A, double Qalpha);

// ── 17. Radiocarbon ────────────────────────────────────────────────
NUC_API double np_radiocarbon_age(NP_Handle h, double ratio);

// ── 32. Q-Values ───────────────────────────────────────────────────
NUC_API double np_q_value(NP_Handle h, int Z1,int A1,int Z2,int A2,
                          int Z3,int A3,int Z4,int A4);
NUC_API double np_threshold_energy(NP_Handle h, double Q, double mProj, double mTgt);

// ── 43. Reactor ────────────────────────────────────────────────────
NUC_API double np_four_factor(NP_Handle h, double eta, double f, double p, double eps);
NUC_API double np_moderation_xi(NP_Handle h, double Amass);

// ── 47. Cherenkov ──────────────────────────────────────────────────
NUC_API double np_cherenkov_angle(NP_Handle h, double beta, double n);

// ── 9. Deformation ─────────────────────────────────────────────────
NUC_API double np_quadrupole_moment(NP_Handle h, int Z, int A, double beta2);

// ── 15. Internal Conversion ────────────────────────────────────────
NUC_API double np_internal_conversion(NP_Handle h, int Z, int L, double Egamma);

// ── Array-output helpers (caller allocates) ────────────────────────
NUC_API int  np_compute_semf_curve(NP_Handle h, int Amax,
                                   double* outA, double* outBA, int bufLen);
NUC_API int  np_compute_binding_curve(NP_Handle h,
                                      double* outA, double* outBA, int bufLen);
NUC_API int  np_compute_charge_density(NP_Handle h, int A,
                                       double* outR, double* outRho, int bufLen);
NUC_API int  np_compute_beta_spectrum(NP_Handle h, int Z, double E0,
                                      double* outE, double* outN, int bufLen);
NUC_API int  np_compute_rutherford(NP_Handle h, int Z1, int Z2, double E_MeV,
                                   double* outTheta, double* outDsDo, int bufLen);
NUC_API int  np_compute_breit_wigner(NP_Handle h,
                                     double E0, double Gamma, double GA, double GB,
                                     double J, double s1, double s2,
                                     double* outE, double* outSigma, int bufLen);
NUC_API int  np_compute_bethe_bloch(NP_Handle h,
                                    int Zp, double mp, int Zt, double At, double I_eV,
                                    double* outE, double* outDeDx, int bufLen);
NUC_API int  np_compute_neutrino_osc(NP_Handle h,
                                     double dm2, double sin2th, double L_km, double Emax,
                                     double* outE, double* outP, int bufLen);
NUC_API int  np_compute_exponential_atten(NP_Handle h, double SigmaT, double xmax,
                                          double* outX, double* outI, int bufLen);

// ── CSV exports ────────────────────────────────────────────────────
NUC_API void np_export_semf_csv(NP_Handle h, const char* fn, int Amax);
NUC_API void np_export_binding_curve_csv(NP_Handle h, const char* fn);
NUC_API void np_export_alpha_decay_csv(NP_Handle h, const char* fn, int Z);
NUC_API void np_export_beta_decay_csv(NP_Handle h, const char* fn, int Z, double E0);
NUC_API void np_export_rutherford_csv(NP_Handle h, const char* fn, int Z1, int Z2, double E);
NUC_API void np_export_bethe_bloch_csv(NP_Handle h, const char* fn,
                                       int Zp, double mp, int Zt, double At);

#ifdef __cplusplus
}
#endif
