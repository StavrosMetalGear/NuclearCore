#include "NumericalSolverNuc.h"
#include "NuclearConstants.h"
#include <cmath>
#include <algorithm>
#include <numeric>
#include <fstream>
#include <stdexcept>

using namespace NucConst;

// =====================================================================
//  Potential generators
// =====================================================================

std::vector<double> NumericalSolverNuc::makeWoodsSaxonPotential(
    int nPts, double rMax, int A, double V0, double a) {
    std::vector<double> V(nPts, 0.0);
    double R = r0_fm * std::cbrt((double)A);
    double dr = rMax / (nPts - 1);
    for (int i = 0; i < nPts; ++i) {
        double r = i * dr;
        V[i] = -V0 / (1.0 + std::exp((r - R) / a));
    }
    return V;
}

std::vector<double> NumericalSolverNuc::makeHarmonicOscillatorPotential(
    int nPts, double rMax, double omega, double mass) {
    std::vector<double> V(nPts, 0.0);
    double dr = rMax / (nPts - 1);
    for (int i = 0; i < nPts; ++i) {
        double r = i * dr;
        V[i] = 0.5 * mass * omega * omega * r * r;
    }
    return V;
}

// =====================================================================
//  Tridiagonal QL algorithm (Numerical Recipes style)
// =====================================================================

void NumericalSolverNuc::tqli(std::vector<double>& d, std::vector<double>& e,
                               int n, std::vector<std::vector<double>>& z) {
    for (int i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0;

    for (int l = 0; l < n; ++l) {
        int iter = 0;
        int m;
        do {
            for (m = l; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(e[m]) + dd == dd) break;
            }
            if (m != l) {
                if (iter++ >= 100)
                    return; // bail out
                double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
                double r = std::sqrt(g * g + 1.0);
                g = d[m] - d[l] + e[l] / (g + (g >= 0 ? std::abs(r) : -std::abs(r)));
                double s = 1.0, c = 1.0, p = 0.0;
                int i;
                for (i = m - 1; i >= l; --i) {
                    double f = s * e[i];
                    double b = c * e[i];
                    r = std::sqrt(f * f + g * g);
                    e[i + 1] = r;
                    if (r == 0.0) { d[i + 1] -= p; e[m] = 0; break; }
                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;
                    for (int k = 0; k < n; ++k) {
                        f = z[k][i + 1];
                        z[k][i + 1] = s * z[k][i] + c * f;
                        z[k][i] = c * z[k][i] - s * f;
                    }
                }
                if (r == 0.0 && i >= l) continue;
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        } while (m != l);
    }
}

// =====================================================================
//  Solve Schrodinger with Woods-Saxon potential
// =====================================================================

void NumericalSolverNuc::solveWoodsSaxon(
    int A, double V0, double a, int nPts, double rMax,
    std::vector<double>& eigenvalues,
    std::vector<std::vector<double>>& eigenstates,
    const std::string& csvFile) {

    auto pot = makeWoodsSaxonPotential(nPts, rMax, A, V0, a);
    double mass = m_p_MeV; // nucleon mass
    solveSchrodingerNuclear(pot, nPts, rMax, mass, eigenvalues, eigenstates, csvFile);
}

// =====================================================================
//  General nuclear potential Schrodinger solver
// =====================================================================

void NumericalSolverNuc::solveSchrodingerNuclear(
    const std::vector<double>& potential,
    int nPts, double rMax, double mass,
    std::vector<double>& eigenvalues,
    std::vector<std::vector<double>>& eigenstates,
    const std::string& csvFile) {

    if (nPts < 3) return;
    double dr = rMax / (nPts - 1);
    double coeff = hbar_MeV_fm * hbar_MeV_fm / (2.0 * mass * dr * dr);

    // Build tridiagonal Hamiltonian (excluding boundaries)
    int n = nPts - 2;
    if (n < 2) return;
    std::vector<double> diag(n), offdiag(n, 0.0);
    for (int i = 0; i < n; ++i) {
        diag[i] = 2.0 * coeff + potential[i + 1];
        if (i < n - 1) offdiag[i + 1] = -coeff;
    }

    // Initialize eigenvector matrix to identity
    std::vector<std::vector<double>> z(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) z[i][i] = 1.0;

    // Diagonalize
    tqli(diag, offdiag, n, z);

    // Sort eigenvalues
    std::vector<int> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return diag[a] < diag[b]; });

    // Collect bound states (negative eigenvalues)
    eigenvalues.clear();
    eigenstates.clear();
    for (int k = 0; k < n; ++k) {
        int j = idx[k];
        if (diag[j] >= 0) break;
        eigenvalues.push_back(diag[j]);
        std::vector<double> psi(nPts, 0.0);
        for (int i = 0; i < n; ++i)
            psi[i + 1] = z[i][j];
        // Normalize
        double norm = 0;
        for (int i = 0; i < nPts; ++i) norm += psi[i] * psi[i] * dr;
        if (norm > 0) {
            double s = 1.0 / std::sqrt(norm);
            for (auto& v : psi) v *= s;
        }
        eigenstates.push_back(psi);
        if (eigenvalues.size() >= 20) break;
    }

    // Write CSV if requested
    if (!csvFile.empty()) {
        std::ofstream f(csvFile);
        f << "r_fm";
        for (size_t k = 0; k < eigenvalues.size(); ++k)
            f << ",psi_" << k << "(E=" << eigenvalues[k] << ")";
        f << "\n";
        for (int i = 0; i < nPts; ++i) {
            f << i * dr;
            for (size_t k = 0; k < eigenstates.size(); ++k)
                f << "," << eigenstates[k][i];
            f << "\n";
        }
    }
}
