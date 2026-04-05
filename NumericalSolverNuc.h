#pragma once
#include <vector>
#include <string>
#include <functional>

class NumericalSolverNuc {
public:
    // Potential generators
    static std::vector<double> makeWoodsSaxonPotential(int nPts, double rMax,
                                                       int A, double V0, double a);
    static std::vector<double> makeHarmonicOscillatorPotential(int nPts, double rMax,
                                                                double omega, double mass);

    // Solve radial Schrodinger with Woods-Saxon potential
    static void solveWoodsSaxon(int A, double V0, double a, int nPts, double rMax,
                                std::vector<double>& eigenvalues,
                                std::vector<std::vector<double>>& eigenstates,
                                const std::string& csvFile = "");

    // General nuclear potential solver
    static void solveSchrodingerNuclear(const std::vector<double>& potential,
                                        int nPts, double rMax, double mass,
                                        std::vector<double>& eigenvalues,
                                        std::vector<std::vector<double>>& eigenstates,
                                        const std::string& csvFile = "");
private:
    // Tridiagonal QL algorithm
    static void tqli(std::vector<double>& d, std::vector<double>& e, int n,
                     std::vector<std::vector<double>>& z);
};
