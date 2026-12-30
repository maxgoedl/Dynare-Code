# Dynare-Code

A collection of Dynare mod-files for macro models. The primary goal is to provide transparent, self-contained replication files that document every modelling and calibration choice and can serve as a starting point for further model analysis and development. The secondary goal is to illustrate useful Dynare techniques.

### Replicability notes

Each mod-file has a header that states which results of the original paper are replicated. It also records where and why the implementation differs from the paper (e.g. continuous vs. discrete time, solution method) and any errors or inconsistencies found in the original.

### Compatibility

The mod-files have been tested with Dynare 7.0. Earlier Dynare versions may not support some features used here (e.g. `shocks(overwrite)` or macro-processor loops).

### Acknowledgements

Parts of the code and documentation in this repository were developed with the assistance of Claude (Anthropic). All model implementations were checked against the original papers by the author, who is responsible for any remaining errors.

### License

Some files build on templates from Johannes Pfeifer's [DSGE_mod](https://github.com/JohannesPfeifer/DSGE_mod) repository, which is released under the GNU General Public License v3. The mod-files in this repository are distributed under the same license.


# Content


## Acemoglu & Guerrieri 2008

Discrete-time version of Acemoglu, Daron and Guerrieri, Veronica (2008): "Capital Deepening and Nonbalanced Economic Growth", *Journal of Political Economy*, 116(3), pp. 467-498 (NBER Working Paper 12475, 2006/2007).

### AG_unbalanced_growth.mod

Replicates the benchmark calibration of Section 4: Table 1 (relative output, relative employment and the capital share, 1948 vs. 2004) and Figure 3 (λ, κ, r and σ_K over 3000 years for ε = 0.4, 0.5, 0.6). The 1948 values in Table 1 are matched exactly. The changes up to 2004 come out at about two thirds of the paper's. The interest rate path differs from Figure 3, most likely because of the polynomial approximation used in the paper (see the header for details).

This mod-file shows how to:
- simulate a model **without a balanced growth path** with the perfect-foresight solver, by normalising with the trend of the asymptotically dominant sector and putting the remaining non-stationary driver into an exogenous variable
- use a **conditional steady state** as an approximate terminal condition when the economy only converges asymptotically
- set **initial conditions from data** (1948 NIPA values) by backing out the technology levels


## Eric Sims' Lecture Notes

Mod-files based on Eric Sims's lecture notes for his PhD course "Graduate Macro Theory II" at the University of Notre Dame. The notes are available on [his teaching page](https://sites.nd.edu/esims/courses/ph-d-macro-theory-ii/).

### RBC_basic.mod

Contains the basic real business cycle model with log utility over consumption, Cobb-Douglas production and an AR(1) process for TFP, following "Business Cycle Facts and the Quantitative Performance of the RBC Model" (Spring 2024 version of the notes). Two specifications of the disutility of labor are implemented: log utility over leisure, θ·ln(1−N), and a constant Frisch elasticity, θ·N^(1+η)/(1+η) with η = 1. The specification is chosen with a macro switch: `dynare RBC_basic -Dfrisch_model=0` or `-Dfrisch_model=1`.

Replicates the model moments in Tables 4 and 5: standard deviation, relative standard deviation, correlation with output and autocorrelation of HP-filtered output, consumption, investment, hours, labor productivity, the real wage, the real interest rate and TFP. The data moments (Tables 1–3) are not replicated. The notes target steady-state hours of N = 0.33 but report θ = 1.71, which is the value implied by N = 1/3. The mod-file targets N = 1/3 in both specifications (see the header for details).

This mod-file shows how to:
- **calibrate parameters from steady-state targets** inside the `steady_state_model` block (θ from the hours target), so that both specifications share the same steady state
- compute **theoretical HP-filtered moments** in Dynare and assemble a **table of business cycle moments** from `oo_.var` and `oo_.autocorr`, instead of simulating and filtering in a separate MATLAB script

### RBC_extensions.mod

Contains common extensions of the basic real business cycle model following "Extensions of Basic RBC Framework" (Spring 2024 version of the notes). One model nests all extensions. Each extension is governed by a parameter.

Replicates the impulse response graphs in the lecture notes. The graphs for preference and investment shocks match an inverse Frisch elasticity of 0 (the notes state 1), and those for money growth shocks match ζ = 0.5 (the notes state 2). See the header for details.

This mod-file shows how to:
- **nest many extensions** in one model and switch them off by parameter values instead of macro switches
- run **all experiments in one loop** over a compact table of parameter values
- **detrend** a model with permanent productivity shocks and recover the impulse responses in levels

### RBC_fiscal.mod

Contains the RBC model with government spending and taxes, following "Fiscal Policy in the RBC Model" (Spring 2024 version of the notes). The file `store_irfs.m` must be in the same folder.

Replicates the impulse responses to government spending shocks and to labor and capital tax shocks in the two regimes with distortionary taxes. The impact government spending multipliers are matched exactly. Also computes the optimal long-run tax rates of Section 6. The notes report an optimal government spending share of ω = 0.1679. This is probably a typo: the reported tax rates and the government budget constraint imply ω = 0.1697.

This mod-file shows how to:
- implement **nested fiscal regimes** in one mod-file with the macro processor, with variables, shocks and equations that depend on the regime
- pin down a **tax rate from the steady-state government budget constraint** inside the `steady_state_model` block
- compute **optimal steady-state policy** by maximizing steady-state utility subject to the government budget constraint, with MATLAB code after the Dynare commands

### NK_basic.mod

Contains the basic New Keynesian model with Calvo pricing and money in the utility function, following "The Basic New Keynesian Model" (Spring 2024 version of the notes). Monetary policy follows either a money growth rule or a Taylor rule. The policy rule is chosen with a macro switch: `dynare NK_basic -Dtaylor_rule=0` or `-Dtaylor_rule=1`.

Replicates the impulse responses to productivity and monetary shocks in Figures 3–11: under the money growth rule (Figures 3–4), for different degrees of price stickiness (Figures 5–6) and different rates of trend inflation (Figures 7–8), and under the Taylor rule (Figures 9–11). All figures are matched. The figures are only reproduced with money demand m = ψ·C·(1+i)/i, whereas eq. (46) in the notes has C^σ. With C^σ and log utility from real balances, the nominal interest rate does not respond to productivity shocks under the money growth rule. The exponent is a parameter, so both versions can be run. The notes do not report the persistence and standard deviation of the Taylor rule shock; ρ_u = 0.5 and s_u = 0.01 reproduce Figures 9–11 (see the header for details).

This mod-file shows how to:
- switch between **alternative policy rules** in one mod-file with the macro processor, with the switch set from the command line
- report **impulse responses in log deviations**, by adding log variables in a macro loop
- **re-solve the model for different parameter values** (`set_param_value` and repeated `stoch_simul` calls in a macro loop) and plot the results in one figure, including IRFs that are zero and therefore not stored by Dynare

