// ------------------------------------------------------------------------
/* Basic New Keynesian Model based on Eric Sims's lecture notes
*
* Eric Sims's "Graduate Macro Theory II: The Basic New Keynesian Model",
* PhD class taught at the University of Notre Dame, Spring 2024.
*
* In the baseline specification, monetary policy follows an AR(1) rule for the
* growth rate of the nominal money supply, eq. (57), with mean gMbar; steady-state
* gross inflation is Pi = exp(gMbar). The code also implements the Taylor rule
* formulation of Section 6.5, eqs. (59)-(60), with phi_pi = 1.5, phi_y = 0.5 and
* an AR(1) policy shock u (rho_u = 0.5). Select the policy regime with the macro
* switch below, or from the command line:
*   dynare NK_basic -Dtaylor_rule=0   -> money growth rule, Figures 3-8
*   dynare NK_basic -Dtaylor_rule=1   -> Taylor rule,       Figures 9-11
*
*
* Additional variables not in the equilibrium conditions: flexible-price output Yf,
* the output gap X = Y/Yf, the real interest rate rr, lifetime utility U, the
* price level P (normalized to 1 in steady state, net of trend inflation) and the
* nominal money supply M = m*P (also net of trend). Under the Taylor rule, P and M
* contain a unit root.
*
* Notes:
* - Money demand: eq. (46) reads m = psi*C^sigma*(1+i)/i. The figures in the notes
*   (in particular the nominal interest rate responses under the money growth rule,
*   Figures 3-8) are only reproduced with m = psi*C*(1+i)/i, i.e. an exponent of one
*   on C. The exponent is the parameter sigma_m: sigma_m = 1 replicates the
*   figures, sigma_m = sigma is the model as written in eq. (46). Under the Taylor
*   rule, money demand only affects M and m (Figures 9-10 are unaffected).
* - The model is solved to first order.
* - The impulse responses in Eric's notes show log deviations for all variables
*   except the nominal interest rate (absolute deviation). The log variables
*   log_X = log(X) are added as ordinary endogenous variables so that their IRFs
*   are log deviations directly. M and P are log levels relative to steady state.
* - Figures 5-8 re-solve the model for different values of phi and gMbar. Each run
*   is stored before plotting; IRFs that are numerically zero (e.g. Y after a
*   monetary shock with phi = 0) are not stored by Dynare and are set to zero.
*
* (C) 2025 Max Gödl, University of the Bundeswehr Munich.
*/


@#ifndef taylor_rule
    @#define taylor_rule = 0
@#endif

// variables whose IRFs are plotted in log deviations
@#define logvars = ["Y", "Pi", "P", "M", "mc", "A", "N", "C"]

var C       ${C}$           (long_name='consumption')
    N       ${N}$           (long_name='labor')
    Y       ${Y}$           (long_name='output')
    Lam     ${\Lambda}$     (long_name='stochastic discount factor')
    i       ${i}$           (long_name='nominal interest rate')
    Pi      ${\Pi}$         (long_name='gross inflation')
    pstar   ${p^\#}$        (long_name='optimal relative reset price')
    x1      ${\hat{X}_1}$   (long_name='Calvo auxiliary variable 1')
    x2      ${\hat{X}_2}$   (long_name='Calvo auxiliary variable 2')
    mc      ${mc}$          (long_name='real marginal cost')
    w       ${w}$           (long_name='real wage')
    A       ${A}$           (long_name='technology')
    vp      ${v^P}$         (long_name='price dispersion')
    m       ${m}$           (long_name='real money balances')
    gM      ${g^M}$         (long_name='nominal money growth')
    P       ${P}$           (long_name='price level (net of trend)')
    M       ${M}$           (long_name='nominal money supply (net of trend)')
    Yf      ${Y^f}$         (long_name='flexible-price output')
    X       ${X}$           (long_name='output gap')
    rr      ${r}$           (long_name='real interest rate')
    U       ${U}$           (long_name='lifetime utility')
@#if taylor_rule == 1
    u       ${u}$           (long_name='monetary policy shock process')
@#endif
@#for v in logvars
    log_@{v}    ${\ln @{v}}$    (long_name='log of @{v}')
@#endfor
    ;

varexo eps_a    ${\varepsilon^A}$   (long_name='productivity shock')
       eps_m    ${\varepsilon^M}$   (long_name='monetary shock (money growth or Taylor rule)')
    ;

parameters betta sigma chi theta epsilon phi psi sigma_m gMbar
           rho_a rho_m s_a s_m phi_pi phi_y rho_u s_u;

//----------------------------------------------------------------------------
// Calibration, Section 6 "Impulse Responses" (p. 22) and Section 6.5 (p. 30)
//----------------------------------------------------------------------------
betta   = 0.99;
sigma   = 3;
chi     = 1;
theta   = 1;
phi     = 0.75;
epsilon = 11;
psi     = 1;
sigma_m = 1;        // exponent on C in money demand (see header); eq. (46): sigma_m = sigma
gMbar   = 0;        // steady-state money growth, Pi = exp(gMbar)
rho_a   = 0.9;
rho_m   = 0.5;
s_a     = 0.01;
s_m     = 0.01;
// Taylor rule (Section 6.5); rho_u and s_u are not reported in the notes,
// rho_u = 0.5 and s_u = 0.01 reproduce Figures 9-11
phi_pi  = 1.5;
phi_y   = 0.5;
rho_u   = 0.5;
s_u     = 0.01;


model;
    #Pibar = exp(gMbar);            // steady-state gross inflation
    #ibar  = Pibar/betta - 1;       // steady-state nominal rate

    [name='(44), Euler equation for bonds']
    1 = Lam(+1) * (1+i) / Pi(+1);
    [name='(45), labor supply']
    theta * N^chi = w * C^(-sigma);
    [name='(46), money demand (exponent sigma_m, see header)']
    m = psi * C^sigma_m * (1+i)/i;
    [name='(47), stochastic discount factor']
    Lam = betta * (C/C(-1))^(-sigma);
    [name='(48), evolution of inflation']
    1 = (1-phi) * pstar^(1-epsilon) + phi * Pi^(epsilon-1);
    [name='(49), optimal reset price']
    pstar = epsilon/(epsilon-1) * x1/x2;
    [name='(50), auxiliary variable (numerator)']
    x1 = mc*Y + phi * Lam(+1) * Pi(+1)^epsilon * x1(+1);
    [name='(51), auxiliary variable (denominator)']
    x2 = Y + phi * Lam(+1) * Pi(+1)^(epsilon-1) * x2(+1);
    [name='(52), real marginal cost']
    mc = w/A;
    [name='(53), aggregate resource constraint']
    Y = C;
    [name='(54), aggregate production function']
    A*N = Y*vp;
    [name='(55), price dispersion']
    vp = (1-phi) * pstar^(-epsilon) + phi * Pi^epsilon * vp(-1);
    [name='(56), productivity']
    ln(A) = rho_a * ln(A(-1)) + s_a * eps_a;
@#if taylor_rule == 0
    [name='(57), money growth rule']
    gM = (1-rho_m)*gMbar + rho_m*gM(-1) + s_m*eps_m;
@#else
    [name='(59), Taylor rule']
    i = ibar + phi_pi*(ln(Pi) - ln(Pibar)) + phi_y*(ln(Y) - ln(STEADY_STATE(Y))) + u;
    [name='(60), monetary policy shock']
    u = rho_u*u(-1) + s_u*eps_m;
@#endif
    [name='(58), money growth and real balances']
    gM = ln(m) - ln(m(-1)) + ln(Pi);

    // Additional variables
    [name='price level, net of trend inflation']
    P/P(-1) = Pi/Pibar;
    [name='nominal money supply, net of trend']
    M = m*P;
    [name='flexible-price output']
    Yf = ( (epsilon-1)/(theta*epsilon) )^(1/(sigma+chi)) * A^((1+chi)/(sigma+chi));
    [name='output gap']
    X = Y/Yf;
    [name='real interest rate']
    1 + rr = (1+i)/Pi(+1);
    [name='lifetime utility']
    U = C^(1-sigma)/(1-sigma) - theta*N^(1+chi)/(1+chi) + psi*ln(m) + betta*U(+1);
@#for v in logvars
    [name='log of @{v}']
    log_@{v} = ln(@{v});
@#endfor
end;


steady_state_model;
    A     = 1;
    Pi    = exp(gMbar);
    gM    = gMbar;
    Lam   = betta;
    i     = Pi/betta - 1;
    rr    = (1+i)/Pi - 1;
    pstar = ( (1 - phi*Pi^(epsilon-1)) / (1-phi) )^(1/(1-epsilon));
    mc    = (epsilon-1)/epsilon * pstar * (1 - phi*betta*Pi^epsilon) / (1 - phi*betta*Pi^(epsilon-1));
    w     = mc;
    vp    = (1-phi) * pstar^(-epsilon) / (1 - phi*Pi^epsilon);
    N     = ( vp^sigma * mc / theta )^(1/(sigma+chi));
    Y     = A*N/vp;
    C     = Y;
    m     = psi * C^sigma_m * (1+i)/i;
    x1    = mc*Y / (1 - phi*betta*Pi^epsilon);
    x2    = Y / (1 - phi*betta*Pi^(epsilon-1));
    P     = 1;
    M     = m;
    Yf    = ( (epsilon-1)/(theta*epsilon) )^(1/(sigma+chi)) * A^((1+chi)/(sigma+chi));
    X     = Y/Yf;
    U     = ( C^(1-sigma)/(1-sigma) - theta*N^(1+chi)/(1+chi) + psi*ln(m) ) / (1-betta);
@#if taylor_rule == 1
    u     = 0;
@#endif
@#for v in logvars
    log_@{v} = ln(@{v});
@#endfor
end;


steady;
check;

shocks;
    var eps_a = 1;
    var eps_m = 1;
end;


//----------------------------------------------------------------------------
// Helpers for storing and plotting IRFs
//----------------------------------------------------------------------------
plotvars = {'log_M','log_A','log_Y','log_Pi','log_P','i','log_mc'};
shocks_  = {'eps_a','eps_m'};
T_irf    = 20;
irfnames = {};
for jv = 1:numel(plotvars)
    for js = 1:numel(shocks_)
        irfnames{end+1} = [plotvars{jv} '_' shocks_{js}];
    end
end
styles   = {'k-','k--','k:'};

// panels: {variable, title}; the first panel is M for the monetary shock, A for the productivity shock
panels_m = {'log_M','M'; 'log_Y','Y'; 'log_Pi','\pi'; 'log_P','P'; 'i','i'; 'log_mc','mc'};
panels_a = {'log_A','A'; 'log_Y','Y'; 'log_Pi','\pi'; 'log_P','P'; 'i','i'; 'log_mc','mc'};


@#define stochsimul = "stoch_simul(order=1, irf=20, nograph, noprint, irf_plot_threshold=0) log_M log_A log_Y log_Pi log_P i log_mc;"

// stores oo_.irfs in a struct after each run, filling IRFs that Dynare dropped with zeros
@#define store_irfs = "S_ = oo_.irfs; for jf = 1:numel(irfnames), if ~isfield(S_, irfnames{jf}), S_.(irfnames{jf}) = zeros(1,T_irf); end, end"


//----------------------------------------------------------------------------
// Baseline
//----------------------------------------------------------------------------
oo_.irfs = struct();
@{stochsimul}
@{store_irfs}
base = S_;

@#if taylor_rule == 0

    //------------------------------------------------------------------------
    // Figures 3 and 4: money growth rule, baseline calibration
    //------------------------------------------------------------------------
    figure('Name','Figure 3: IRFs to a Monetary Shock');
    for k = 1:6
        subplot(2,3,k); plot(1:T_irf, base.([panels_m{k,1} '_eps_m']), 'k-', 'LineWidth', 2);
        title(panels_m{k,2}); xlim([0 T_irf]);
    end

    figure('Name','Figure 4: IRFs to a Productivity Shock');
    for k = 1:6
        subplot(2,3,k); plot(1:T_irf, base.([panels_a{k,1} '_eps_a']), 'k-', 'LineWidth', 2);
        title(panels_a{k,2}); xlim([0 T_irf]);
    end

    //------------------------------------------------------------------------
    // Figures 5 and 6: different degrees of price stickiness phi
    //------------------------------------------------------------------------
    runs_phi = {};
    @#for phival in ["0.75", "0", "0.9"]
        set_param_value('phi', @{phival});
        oo_.irfs = struct();
        @{stochsimul}
        @{store_irfs}
        runs_phi{end+1} = S_;
    @#endfor
    set_param_value('phi', 0.75);
    leg_phi = {'\phi = 0.75', '\phi = 0', '\phi = 0.9'};

    figure('Name','Figure 5: IRFs to a Monetary Shock, Different \phi');
    for k = 1:6
        subplot(2,3,k); hold on;
        for r = 1:3, plot(1:T_irf, runs_phi{r}.([panels_m{k,1} '_eps_m']), styles{r}, 'LineWidth', 2); end
        title(panels_m{k,2}); xlim([0 T_irf]); box on;
        if k == 6, legend(leg_phi, 'Location', 'northeast'); end
    end

    figure('Name','Figure 6: IRFs to a Productivity Shock, Different \phi');
    for k = 1:6
        subplot(2,3,k); hold on;
        for r = 1:3, plot(1:T_irf, runs_phi{r}.([panels_a{k,1} '_eps_a']), styles{r}, 'LineWidth', 2); end
        title(panels_a{k,2}); xlim([0 T_irf]); box on;
        if k == 6, legend(leg_phi, 'Location', 'southeast'); end
    end

    //------------------------------------------------------------------------
    // Figures 7 and 8: different steady-state money growth gMbar
    //------------------------------------------------------------------------
    runs_gM = {};
    @#for gMval in ["0", "-0.005", "0.005"]
        set_param_value('gMbar', @{gMval});
        oo_.irfs = struct();
        @{stochsimul}
        @{store_irfs}
        runs_gM{end+1} = S_;
    @#endfor
    set_param_value('gMbar', 0);
    leg_gM = {'g^M = 0', 'g^M = -0.005', 'g^M = 0.005'};

    figure('Name','Figure 7: IRFs to a Monetary Shock, Different g^M');
    for k = 1:6
        subplot(2,3,k); hold on;
        for r = 1:3, plot(1:T_irf, runs_gM{r}.([panels_m{k,1} '_eps_m']), styles{r}, 'LineWidth', 2); end
        title(panels_m{k,2}); xlim([0 T_irf]); box on;
        if k == 6, legend(leg_gM, 'Location', 'northeast'); end
    end

    figure('Name','Figure 8: IRFs to a Productivity Shock, Different g^M');
    for k = 1:6
        subplot(2,3,k); hold on;
        for r = 1:3, plot(1:T_irf, runs_gM{r}.([panels_a{k,1} '_eps_a']), styles{r}, 'LineWidth', 2); end
        title(panels_a{k,2}); xlim([0 T_irf]); box on;
        if k == 6, legend(leg_gM, 'Location', 'southeast'); end
    end

@#else

    //------------------------------------------------------------------------
    // Figures 9-11: Taylor rule
    //------------------------------------------------------------------------
    figure('Name','Figure 9: IRFs to a Monetary Shock, Taylor Rule');
    for k = 1:6
        subplot(2,3,k); plot(1:T_irf, base.([panels_m{k,1} '_eps_m']), 'k-', 'LineWidth', 2);
        title(panels_m{k,2}); xlim([0 T_irf]);
    end

    figure('Name','Figure 10: IRFs to a Productivity Shock, Taylor Rule');
    for k = 1:6
        subplot(2,3,k); plot(1:T_irf, base.([panels_a{k,1} '_eps_a']), 'k-', 'LineWidth', 2);
        title(panels_a{k,2}); xlim([0 T_irf]);
    end

    figure('Name','Figure 11: Endogenous Money Response to Productivity Shock, Taylor Rule');
    plot(1:T_irf, base.log_M_eps_a, 'k-', 'LineWidth', 2);
    title('M'); xlim([0 T_irf]);

@#endif
