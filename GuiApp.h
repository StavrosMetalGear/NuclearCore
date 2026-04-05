#pragma once
#include "NuclearSystem.h"
#include <string>
#include <vector>

class GuiApp {
public:
    GuiApp();
    void render();

private:
    // ── Physics engine ─────────────────────────────────────────────
    NuclearSystem nuc;

    // ── Sidebar state ──────────────────────────────────────────────
    int  currentSim = 1;
    int  Z = 26;          // default nuclide: Fe-56
    int  A = 56;

    // ── Plot state ─────────────────────────────────────────────────
    struct Curve {
        std::string label;
        std::vector<double> x, y;
    };
    std::vector<Curve> curves;
    std::string plotTitle;
    std::string plotXLabel;
    std::string plotYLabel;
    std::string resultText;

    void clearPlot();
    void addCurve(const std::string& label,
                  const std::vector<double>& x,
                  const std::vector<double>& y);
    void renderPlot();

    // ── 50 render functions ────────────────────────────────────────
    void renderSim01();  void renderSim02();  void renderSim03();
    void renderSim04();  void renderSim05();  void renderSim06();
    void renderSim07();  void renderSim08();  void renderSim09();
    void renderSim10();  void renderSim11();  void renderSim12();
    void renderSim13();  void renderSim14();  void renderSim15();
    void renderSim16();  void renderSim17();  void renderSim18();
    void renderSim19();  void renderSim20();  void renderSim21();
    void renderSim22();  void renderSim23();  void renderSim24();
    void renderSim25();  void renderSim26();  void renderSim27();
    void renderSim28();  void renderSim29();  void renderSim30();
    void renderSim31();  void renderSim32();  void renderSim33();
    void renderSim34();  void renderSim35();  void renderSim36();
    void renderSim37();  void renderSim38();  void renderSim39();
    void renderSim40();  void renderSim41();  void renderSim42();
    void renderSim43();  void renderSim44();  void renderSim45();
    void renderSim46();  void renderSim47();  void renderSim48();
    void renderSim49();  void renderSim50();
};
