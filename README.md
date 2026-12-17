<a id="readme-top"></a>

# Race Planner

## Project Description

This repository is part of a semester project for the **ENG-270 (Computational Methods and Tools)** course taught at EPFL. Its purpose is to predict race finish times and determine the optimal pacing strategy for a given GPS track and runner profile, minimizing total race time while respecting both aerobic endurance limits and carbohydrate availability.

### From Model to Code Implementation

The program implements a three-layer semi-mechanistic bioenergetic model using a **hybrid MATLAB / C-MEX architecture** :

1. **Preprocessing & Runner Calibration (MATLAB — `src/`):**
   - `gpx2table.m` parses raw `.gpx` coordinates and discretizes the course into elevation segments (distance and decimal slope).
   - `run_model.m` configures the runner profile and calibrates physiological parameters from field inputs: initial accessible glycogen store $G_0$ (`compute_G0`) and aerobic endurance index $E$ (`compute_endurance_index`).
2. **Discrete Course Simulation & Dual-Constraint Optimization (C — `src/codeC/`):**
   - `model.c` implement the core physiological equations: graded running (RE3) and walking (LCDA) metabolic power, intensity-dependent carbohydrate oxidation fraction, exogenous carbohydrate ceiling, and logarithmic aerobic endurance decay.
   - On each segment, the solver selects the faster (energetically cheapest) gait, optionally applies a biomechanical downhill speed cap, and integrates elapsed time and glycogen mass balance.
   - Two 30-iteration bisection loops solve for the aerobic ceiling ($I_{\text{aero}}$) and the glycogen depletion limit ($I_{\text{glyco}}$), yielding the optimal iso-intensity $I_{\text{opt}} = \min(I_{\text{aero}}, I_{\text{glyco}})$ and identifying the active limiting factor.
3. **MEX Interface & Post-Processing (`src/codeC/mex_solver.c`, `main.m`):**
   - `mex_solver.c` wraps the C solver into a native MATLAB binary (`bin/mex_solver.*`), allowing `main.m` to run multi-strategy nutrition sweeps, parametric sensitivity analyses, CSV exports, and plotting in a single workflow.

| Physical quantity | Literature basis | Code function | File |
| :--- | :--- | :--- | :--- |
| Running metabolic power $\dot{M}_{\text{run}}(S,G)$ | RE3 (Looney et al., 2026) | `re3_run_power` | `src/codeC/model.c` |
| Walking metabolic power $\dot{M}_{\text{walk}}(S,G)$ | LCDA (Looney et al., 2019) | `lcda_walk_power` | `src/codeC/model.c` |
| Maximal aerobic power $M_{\max}$ | Flat RE3 at VMA (Looney et al., 2026) | `compute_M_max` | `src/codeC/model.c` |
| Carbohydrate fraction $f_c(I)$ | Romijn et al. (1993); Rapoport (2010) | `rapoport_cho_fraction` | `src/codeC/model.c` |
| Initial glycogen store $G_0$ | Anthropometric model (Rapoport, 2010) | `compute_G0` | `src/run_model.m` |
| Exogenous CHO oxidation $R_{\text{exo}}$ | Intestinal ceiling (Jeukendrup, 2014) | `jeukendrup_exo_rate` | `src/codeC/model.c` |
| Aerobic ceiling $I_{\max}(T)$ | Péronnet & Thibault (1989) | `peronnet_I_max` | `src/codeC/model.c` |
| Endurance index $E$ | Péronnet & Thibault (1989) | `compute_endurance_index` | `src/run_model.m` |

For full mathematical derivations, literature references, validation against official race results, and model limitations, please refer to the project report in [`docs/report.pdf`](docs/report.pdf).


### Input files

1. **Course track (`data/*.gpx`):**
   A `.gpx` file of the studied course containing latitude, longitude, and elevation coordinates for each GPS waypoint. All sample tracks are stored in `data/`.
2. **Runner profile (`run_model.m`):**
   Runner parameters are defined directly in the `runner` structure inside `run_model.m`:
   - **Required parameters:**
     - `mass` — Body mass `[kg]`
     - `vma` — Maximal aerobic speed on flat terrain `[km/h]`
     - Reference flat race distance `[m]` and time `[s]` (between 5 km and 21.1 km) used to calibrate `endurance_index`.
   - **Optional / configurable parameters:**
     - `Rin_h` — Hourly carbohydrate intake `[g/h]`
     - `Rmax_h` — Intestinal absorption ceiling (`60` g/h for single-source glucose; `90` g/h for glucose–fructose mix)
     - `loading_level` — Pre-race carbohydrate loading factor in `[0, 1]` passed to `compute_G0` (`0` = normal diet, `1` = maximal supercompensation)
     - `v_downhill_max` — Optional biomechanical downhill speed cap `[m/s]` (`0` disables the cap).

### Output files

All outputs are generated in `results/`:

- **Summary CSV table:** Total predicted finish time, optimal relative intensity `[%]`, final glycogen stock `[g]`, and active limiting factor (`aerobic` or `glycogen`) across the tested carbohydrate intake strategies.
- **MATLAB figures:**
  - **Figure 1:** Evolution of accessible glycogen stock over time for each carbohydrate intake strategy (*Glycogen stock [g] vs. Time*).
  - **Figure 2:** Parametric sensitivity analysis showing the relative impact of each input parameter on total finish time (*New time / Reference time vs. Parameter change [%]*).
  - **Figure 3:** Optimal pace profile along the course (*Pace [min/km] vs. Distance [km]*).
  - **Figure 4:** Optimal locomotion speed (*Speed [km/h] vs. Slope [%]*) and corresponding pace (*Pace [min/km] vs. Slope [%]*) as a function of terrain grade.

### Report

The final project report detailing the bioenergetic model, numerical validation, and analysis is located at `docs/report.pdf` (alongside its source files in `docs/`).

---

## Running the program

### Dependencies

- **Operating System:** Tested on the EPFL SIE Linux VDI (Ubuntu/Linux) and macOS; compatible with Windows provided a supported C compiler is configured.
- **MATLAB:** R2018a or newer.
- **C Compiler:** A MATLAB-supported C compiler (e.g., `gcc` on Linux, Xcode Command Line Tools on macOS, or MinGW-w64 on Windows) configured via `mex -setup C`.

### Build

The C solver is automatically compiled the first time the program runs (or whenever `force_rebuild = true` is set in the MATLAB script). To compile the MEX binary manually from MATLAB (or via terminal), run:

```bash
matlab -batch "mex -R2018a src/codeC/mex_solver.c src/codeC/model.c -Isrc/codeC -outdir bin"
```

This generates the compiled shared binary inside `bin/` (e.g., `bin/mex_solver.mexa64` on Linux).

### Execute

From the repository root, run the full pipeline in one command from a Bash terminal:

```bash
matlab -batch "main"
```

Alternatively, open the repository folder in the MATLAB desktop interface and execute `main.m`. All generated tables and plots are saved to `results/`.

---

## Contributors

- **Dylan Roland** ([@DLN-RLD](https://github.com/DLN-RLD))
- **Antoine Pochon** ([@antopoc](https://github.com/antopoc))

<a href="https://github.com/DLN-RLD/CMT-project_race-planner/graphs/contributors">
  <img src="https://contrib.rocks/image?repo=DLN-RLD/CMT-project_race-planner" alt="contrib.rocks image" />
</a>

## Acknowledgments

### Data sources

- **Physiological & bioenergetic models:** All model equations and reference constants are drawn from peer-reviewed sports science literature (Péronnet & Thibault 1989; Romijn et al. 1993; Rapoport 2010; Jeukendrup 2014; Looney et al. 2019, 2026). Complete bibliographic details and derivations are provided in [`docs/report.pdf`](docs/report.pdf).
- **GPX tracks & validation data:** Real-world course `.gpx` files and official race results used for validation are stored in `data/` and documented in Section 4 of [`docs/report.pdf`](docs/report.pdf).

### Code

- The bioenergetic solver, MEX wrapper, and MATLAB scripts were developed by the project contributors.
- **LLM assistance:** Google Gemini and Anthropic Claude were used as a support tool during development for code structuring and writing, C/MATLAB debugging, verification of literature equations, and drafting parts of the documentation (`README.md` and LaTeX report formatting).

### Code

The project architecture, modeling choices, and validation workflow were directed by the contributors, with substantial iterative assistance from LLMs (**Google Gemini** and **Anthropic Claude**) across three areas:

- **Model design & iterative refinement:** LLMs were used as a continuous sounding board to explore, compare, and challenge candidate bioenergetic formulations (e.g., transitioning from Minetti's polynomials to RE3/LCDA and adding the Péronnet–Thibault aerobic ceiling). This iterative back-and-forth enabled us to reach a more rigorous model than we would have designed alone, while every proposed equation, constant, and assumption was independently checked, corrected when necessary, and traced back to primary peer-reviewed literature.
- **Code architecture & implementation:** Starting from an initial structure designed manually by the team, we used LLMs to refine the codebase into a cleaner, more modular MATLAB/C-MEX layout. Most functions were drafted function-by-function by the LLMs based on our specifications and debugging feedback. However, every single line was manually reviewed, tested, modified, and re-verified by the contributors so that the entire codebase is fully understood and owned by the team.
- **Documentation & formatting:** LLMs were used to polish, structure, and format this `README.md` as well as parts of the LaTeX report (`docs/report.pdf`) from outlines, technical notes, and drafts written by the contributors.
  
<p align="right">(<a href="#readme-top">back to top</a>)</p>
