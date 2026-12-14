# LOSCAR Cenozoic CCD Scenario Package

This package contains the LOSCAR source code and Windows tools used to run the standard NADW/NPDW configurations and reproduce the manuscript's Figure 4, Figure S7, and Figure S8 scenarios.

The code and accompanying instructions are provided so that editors and reviewers can inspect and run the software during peer review, and so that readers can continue to use the released materials after publication.

Citations: cite the original LOSCAR model and the manuscript-specific methods. 
The model citations are 
Zeebe, R. E., Zachos, J. C. & Dickens, G. R. Carbon dioxide forcing alone insufficient to explain Palaeocene–Eocene Thermal Maximum warming. Nature Geosci 2, 576–580 (2009).
Zeebe, R. E. LOSCAR: long-term ocean-atmosphere-sediment CArbon cycle reservoir model v2.0.4. Geosci. Model Dev. 5, 149–166 (2012).
Komar, N. & Zeebe, R. E. Redox-controlled carbon and phosphorus burial: a mechanism for enhanced organic carbon sequestration during the PETM. Earth Planet. Sci. Lett. 479, 71–82 (2017).

## Contents

- `Loscar_NADW/`, `Loscar_NPDW/`: standard configurations.
- `Loscar_NADW_FSH/`, `Loscar_NPDW_FSH/`: configurations with the FSHLF evolution module.
- `run.bat`: interactive launcher for a user-selected code version and model scenario.
- `run_demo.bat`: short demo run using the included NADW input and restart dataset.
- `loscar_tools.ps1`: core runner for user-selected experiments. It prepares scenario inputs, patches a run-local source copy, compiles a separate executable, runs LOSCAR, and creates summary figures. It also contains the predefined main-figure scenario suite.
- `supplement_tools.ps1`: unified entry point for supplementary Figure S7 and S8 runs. Select S7, S8, or All; -SmokeTest runs shortened checks.
- `Figure4.ps1`, `FigureS7.ps1`, `FigureS8.ps1`: manuscript scenario reproduction entry points.
- `DemoData/`: an example input and its matching steady-state restart file.
- `README.md`
- `LICENSE`: MIT license for the project-authored runner and documentation only; upstream LOSCAR files are excluded.

The model directories retain the LOSCAR source notice and citation.

## System requirements

- Operating system: Windows 10 or 11, 64-bit. This package was tested on Windows 11 x64.
- PowerShell: Windows PowerShell `5.1.26100.9818` (included with Windows).
- Model version: LOSCAR `2.0.4.3`, with the project-specific modules and scenario changes.
- Build tools: GNU Make `4.4.1` and GCC `16.2.0`, available on `PATH`. The scenario runner recompiles a scenario-specific copy of the C sources.
- Hardware: a normal 64-bit desktop or laptop; no GPU or other special hardware is required. Runtime and output size depend on the selected experiments.
- No Python, MATLAB, R, or third-party plotting library is required.

The tested compiler was supplied by w64devkit. Other Windows GCC/Make distributions may work but were not tested here.

## Installation

1. Extract the ZIP to a writable folder. Keep the four model folders, PowerShell scripts, and BAT files together.
2. Install a Windows-compatible GNU Make/GCC toolchain and add its `bin` folder to `PATH`.
3. Double-click `run.bat` to select Standard or FSHLF code, then choose the model and forcing conditions.

On a desktop with the build tools already installed, extraction and setup take about 1–2 minutes. Installing a compiler toolchain is separate and typically takes 5–15 minutes, depending on the download and machine. The model run itself can take longer.

## Demo

Double-click `run_demo.bat`. It compiles and runs one NADW demonstration for 200 years with 20 output intervals, using the included model input and matching restart dataset. The launcher writes files under `results/W1.0-F0-PP-5%/NADW/` and a summary figure under `results/W1.0-F0-PP-5%/`.

Expected files include `pco2a.dat` (atmospheric pCO2), `ccdp.dat` (Pacific CCD), `ccda.dat` (Atlantic CCD), `model.log`, and `co2_ccd_difference_summary.svg`. The demo was run successfully on the system listed above. It takes 3–5 seconds in this verified environment, including scenario compilation when launched by `run_demo.bat`. The 200-year demo checks installation and execution; it does not reproduce the 1-Myr manuscript experiments.

The demo uses the same files as these standalone copies:

- `Loscar_NADW/Step1_NADW.inp`
- `Loscar_NADW/dat/Steady_NADW_NADW.dat`

`DemoData/` duplicates these small files for convenient inspection. The scenario runner reads the matching copies in `Loscar_NADW/` so it can build its run-specific input and restart paths.

These are a small real model input and the matching initial-state dataset supplied for this configuration.

## Running your own input

1. Copy an input template such as `Loscar_NADW/Step1_NADW.inp` and edit the parameter values for your experiment.
2. Prepare a restart file consistent with the input parameters. Set its path in the `RESTART` line. The model folders' `dat/` directories contain the supplied restart and forcing data.
3. Open PowerShell, change to the selected model folder, and run:

   ```powershell
   .\loscar.exe .\MyExperiment.inp
   ```

   LOSCAR writes its data and log outputs to the current working directory. To keep outputs separate, create a run folder, copy the input and required referenced data there, and run the executable by its full or relative path. Update paths in the input file to match the copied data.

For changes to hard-coded modules, compile from the selected model folder before running:

```powershell
make -B loscar WINDIR=1 'CFLAGS=-c -fcommon -std=gnu99'
```

The interactive runner performs scenario-specific source edits and builds in each run's `build/` subfolder; it does not overwrite the original model source files.

## Reproducing manuscript scenarios

From the package root, run one script in PowerShell:

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\Figure4.ps1
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\FigureS7.ps1
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\FigureS8.ps1
```

The scripts compile each scenario independently and write results under `results/Figure4`, `results/FigureS7`, or `results/FigureS8`. The simulations use the scenario definitions and initial conditions documented in the corresponding manuscript figure and the author-maintained scenario workbook; the workbook is not required to run the included scripts. Figure 4, S7, and S8 are separate workflows and may take substantially longer than the demo.

To use the shared supplementary runner instead of the individual wrappers:

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\supplement_tools.ps1 -Figure S7
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\supplement_tools.ps1 -Figure S8
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\supplement_tools.ps1 -Figure All
```

loscar_tools.ps1 is the shared implementation used by the figure wrappers. For a custom interactive experiment, run it directly:

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\loscar_tools.ps1
```

## Output and interpretation

Each run directory contains the actual input, parameter summary, build log, model logs, compiled executable/source copy, and LOSCAR `.dat` outputs. Summary SVGs show atmospheric pCO2 and Pacific/Atlantic CCD changes relative to each run's initial value. Time-dependent runs may be long; keep the console open until a completion message is displayed.

The batch scenario suite writes the numeric final-minus-initial summary to `scenario_summary.txt`.

## Software workflow

For each requested run, the launcher:

1. Selects the NADW or NPDW model folder and its matching `Step1` or SO input template.
2. Copies the input and required restart data into a run-specific output folder.
3. Applies the requested weatherability, FSHLF, circulation, biological-pump, and polar-amplification settings to the run input or copied C source.
4. Forces a fresh compile of the copied source using GNU Make/GCC.
5. Runs the compiled LOSCAR model, retains the logs and numerical `.dat`/`.out` files, and plots pCO2 and basin CCD differences from their initial values.
