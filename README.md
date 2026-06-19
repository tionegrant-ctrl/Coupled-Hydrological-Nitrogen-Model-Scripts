Coupled Pond Hydrology–Nitrogen Model

A MATLAB framework for simulating the water balance and nitrogen dynamics of a stormwater/wetland pond 
(Aarans Pond, Tampa, Florida). The repository contains two physically based models, an hourly hydrologic 
balance and a monthly nitrogen mass balance, together with scripts for calibration, validation,
and global sensitivity analysis.

Overview
The framework links two models in sequence:

Hydrologic model (HydroBal.m) — solves an hourly pond water balance from meteorological forcing and an initial 
pond elevation. It accounts for rainfall, Penman–Monteith evapotranspiration, SCS curve-number runoff, two stage-driven
inflows, broad-crested weir outflow, and Green–Ampt/Darcy bottom seepage, then converts storage to depth through a 
site-specific storage–depth relationship.

Nitrogen model (run_nitrogen_model.m) — a monthly box model (with internal daily sub-steps) that tracks ammonium (NH₄),
nitrate (NO₃), and organic nitrogen (ON) as mass. It represents mineralization, nitrification, denitrification, plant
uptake, settling, DNRA, and wet/dry atmospheric deposition, with temperature and dissolved-oxygen modifiers. 
It is driven by the monthly hydrology output plus observed boundary (inflow) concentrations.

Calibration, validation, and a coupled Sobol' sensitivity analysis sit on top of these two cores.

Repository structure
Core models
FileRoleHydroBal.m - Hourly pond hydrologic balance (function).run_nitrogen_model.mMonthly nitrogen mass-balance box 
                      model (function).

Driver scripts (run these to produce output)
System_Processing.m - Interactive driver for the hydrologic model. Prompts for a weather file, start date, run length,
and initial elevation; runs HydroBal; produces plots and writes HydroBal_Output_*.xlsx.Nitrogen_MassBal.mDriver for 
the nitrogen model. Loads monthly hydrology output and observed water quality, builds boundary conditions, 
runs run_nitrogen_model, and writes NitrogenBoxModel_Output_*.xlsx.

Calibration
Hydro_Calibration_script.m - Latin-hypercube Monte Carlo calibration of the 10 hydrologic parameters (Nsim = 15,000) 
                          against observed pond elevation; scores R², RMSE, NSE; saves HydroBal_calibration_results.mat.
                          
Nitrogen_Calibration_Script.m- Latin-hypercube calibration of the 13 nitrogen parameters (Nsim = 15,000) using a composite
                          normalized-RMSE objective; saves Nitrogen_calibration_results.mat, a ranked CSV, 
                          and a multi-sheet workbook; calls the sensitivity plotting routines.

Validation
Hydro_Validation.m - Compares modeled vs. observed pond elevation (R², RMSE, NSE); produces a seasonally shaded time series
                    and a 1:1 scatter plot; writes a validation workbook.

Nitrogen_Validation.m - Compares modeled vs. observed NH₄/NO₃/TKN/ON (R², RMSE, NSE, Bias, PBIAS) plus a shallow/deep 
                        observation envelope; produces box and scatter plots; writes a validation workbook.

Global sensitivity analysis
coupled_wrapper.m - Links HydroBal + run_nitrogen_model into a single function of a 23-element parameter vector 
                    returning a composite RMSE. Self-loads and caches all input data on first call.
                    
GSA_Sobol_Coupled.m - Sobol' variance-based GSA over all 23 coupled parameters using coupled_wrapper. 
                      Uses Saltelli/Jansen estimators with bootstrap confidence intervals; 
                      saves results and figures.

sensitivity_plots.m - Spearman-rank screening for one metric: tornado chart, scatter grid, and a normalized top-run boxplot.
sensitivity_tornado_grid.m - Tornado (Spearman ρ) panel per metric in one figure.
sensitivity_box_grid.m - Normalized top-run parameter boxplots, one panel per metric.
