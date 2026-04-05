#pragma once
#include <cmath>

namespace NucConst {

// ── Fundamental constants ──────────────────────────────────────────
constexpr double hbar_MeV_fm = 197.3269804;       // hbar*c  (MeV·fm)
constexpr double hbar_MeV_s  = 6.582119569e-22;   // hbar    (MeV·s)
constexpr double c_fm_per_s  = 2.99792458e23;     // c       (fm/s)
constexpr double c_m_per_s   = 2.99792458e8;      // c       (m/s)
constexpr double alpha_em    = 1.0 / 137.035999084;
constexpr double m_p_MeV     = 938.272046;         // proton mass
constexpr double m_n_MeV     = 939.565378;         // neutron mass
constexpr double m_e_MeV     = 0.510998950;        // electron mass
constexpr double m_mu_MeV    = 105.6583745;        // muon mass
constexpr double m_u_MeV     = 931.494;            // atomic mass unit
constexpr double e2_MeV_fm   = 1.4399764;          // e^2/(4pi eps0)
constexpr double m_alpha_MeV = 3727.379;           // alpha particle mass

// ── Nuclear-specific ───────────────────────────────────────────────
constexpr double r0_fm     = 1.2;        // radius parameter
constexpr double a_diffuse = 0.545;      // diffuseness
constexpr double aV = 15.56;            // volume  (SEMF)
constexpr double aS = 17.23;            // surface
constexpr double aC = 0.7;              // Coulomb
constexpr double aA = 23.285;           // asymmetry
constexpr double aP = 12.0;             // pairing

// ── Weak / electroweak ────────────────────────────────────────────
constexpr double G_F_MeV     = 1.1663787e-11;     // Fermi constant (MeV^-2)
constexpr double sin2_thetaW = 0.23122;            // Weinberg angle

// ── Thermodynamic / misc ──────────────────────────────────────────
constexpr double N_A       = 6.02214076e23;
constexpr double k_B_MeV   = 8.617333262e-11;     // Boltzmann (MeV/K)
constexpr double barn_fm2  = 100.0;                // 1 barn = 100 fm^2

// ── Math ──────────────────────────────────────────────────────────
constexpr double PI    = 3.14159265358979323846;
constexpr double TWOPI = 2.0 * PI;

} // namespace NucConst
