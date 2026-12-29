// ------------------------------------------------------------------------
/* Fiscal Policy in the RBC Model based on Eric Sims's lecture notes

 Eric Sims's "Graduate Macro Theory II: Fiscal Policy in the RBC Model",
 PhD class taught at the University of Notre Dame, Spring 2024.

 RBC model with log utility over consumption, disutility of labor
 theta*N^(1+chi)/(1+chi), Cobb-Douglas production, an AR(1) process for log
 TFP and an AR(1) process for log government spending G (pure government
 consumption, steady-state share omega of output).
 Three fiscal regimes are implemented. Select them with the macro switch 
 below, or from the command line:
   dynare RBC_fiscal -Dfiscal_model=0  -> Section 4: lump-sum taxes only, eqs. (8)-(17),
                                      Figures: G shock, G shock for different rho_G
   dynare RBC_fiscal -Dfiscal_model=1  -> Section 5.1: distortionary taxes on labor and
                                      capital income with lump-sum finance,
                                      eqs. (31)-(40), Figures: G, tau_n, tau_k shocks
   dynare RBC_fiscal -Dfiscal_model=2  -> Section 5.2: no lump-sum taxes, debt-financed,
                                      tax rates respond to the debt-GDP ratio,
                                      eqs. (45)-(55), Figures: G, tau_n, tau_k shocks,
                                      plus the long-run optimal taxes of Section 6

 Notes:
 - Ricardian equivalence (Sections 2-3, 5.1): with lump-sum taxes, debt and
       lump-sum taxes do not enter the equilibrium conditions. Without loss of
       generality the file sets D = 0 and adds lump-sum taxes T (balanced budget,
       T = G - tax revenue) as an additional variable for fiscal_model = 0, 1.
 - Timing follows Dynare's end-of-period convention: K and D are the capital
       stock and government debt chosen in t; K(-1) and D(-1) are the stocks
       available at the start of t (K_t and D_t in the notes). Likewise r is the real
       rate on bonds issued in t, so the notes' r_{t-1} D_t is r(-1)*D(-1).
 - Tax rules (54)-(55): the debt-GDP ratio D_t/Y_t of the notes is implemented as
       d = D(-1)/Y, start-of-period debt over current output.
 - Calibration (Section 4.1): the notes list "rho_A = 0.97, rho_A = 0.95"; the
       second value is rho_G = 0.95. theta = 4 is set directly (no hours target).
       Section 5.1: steady-state tau_n = 0.2, tau_k = 0.1, rho_n = rho_k = 0.9, tax
       shock standard deviations 0.01. Section 5.2: D/Y = 0.5 (quarterly output),
       gamma_n = gamma_k = 0.025, and the steady-state capital tax is pinned down by
       the steady-state government budget constraint (42) given tau_n = 0.2
       (tau_k = 0.2152). This is the case the notes compare to in Section 6
       (U = -1.0923), and it is computed in the steady_state_model block.
 - Government spending multiplier on impact, as in the notes: impact response of
       log Y over impact response of log G, divided by the steady-state ratio
       G/Y = omega. It is printed next to the value reported in the notes.
 - Section 6 (fiscal_model = 2 only): steady-state utility
       ln C - theta*N^(1+chi)/(1+chi) + xi*ln G
       is maximized over (tau_k, tau_n) and over  (tau_k, tau_n, omega), 
       subject to the steady-state budget constraint (62) and
       non-negative tax rates. The notes report omega = 0.1679 for the second
       experiment, but tau_n = 0.2621 and (62) imply omega = 0.1697 (digits swapped).

 (C) 2026 Max Gödl, University of the Bundeswehr Munich.
*/


@#ifndef fiscal_model
    @#define fiscal_model = 0
@#endif

// variables whose IRFs are plotted in log deviations
@#if fiscal_model == 2
    @#define logvars = ["Y", "C", "I", "N", "K", "G", "w", "A", "D"]
@#else
    @#define logvars = ["Y", "C", "I", "N", "K", "G", "w", "A"]
@#endif

var Y       ${Y}$           (long_name='output')
    C       ${C}$           (long_name='consumption')
    I       ${I}$           (long_name='investment')
    N       ${N}$           (long_name='hours')
    K       ${K}$           (long_name='capital stock')
    A       ${A}$           (long_name='TFP')
    G       ${G}$           (long_name='government spending')
    w       ${w}$           (long_name='real wage')
    Rk      ${R^k}$         (long_name='rental rate of capital')
    r       ${r}$           (long_name='real interest rate')
@#if fiscal_model >= 1
    tau_n   ${\tau^n}$      (long_name='labor income tax rate')
    tau_k   ${\tau^k}$      (long_name='capital income tax rate')
@#endif
@#if fiscal_model <= 1
    T       ${T}$           (long_name='lump-sum taxes')
@#else
    D       ${D}$           (long_name='government debt (end of period)')
    d       ${D/Y}$         (long_name='debt-GDP ratio (start-of-period debt)')
@#endif
@#for v in logvars
    log_@{v}    ${\ln @{v}}$    (long_name='log of @{v}')
@#endfor
    ;

varexo eps_a    ${\varepsilon^A}$   (long_name='TFP shock')
       eps_g    ${\varepsilon^G}$   (long_name='government spending shock')
@#if fiscal_model >= 1
       eps_n    ${\varepsilon^n}$   (long_name='labor tax shock')
       eps_k    ${\varepsilon^k}$   (long_name='capital tax shock')
@#endif
    ;

parameters betta alpha delta theta chi omega Gbar rho_a rho_g s_a s_g
           taun_bar tauk_bar rho_n rho_k s_n s_k gamma_n gamma_k DYbar xi;

//----------------------------------------------------------------------------
// Calibration, Section 4.1 (p. 8), Section 5.1 (p. 12), Section 5.2 (p. 15),
// Section 6 (p. 18)
//----------------------------------------------------------------------------
betta    = 0.99;
alpha    = 1/3;
delta    = 0.025;
theta    = 4;
chi      = 1;
omega    = 0.2;       // steady-state G/Y
rho_a    = 0.97;
rho_g    = 0.95;      // listed as a second "rho_A" in the notes (see header)
s_a      = 0.01;
s_g      = 0.01;
Gbar     = 0.33;      // overwritten in steady_state_model: Gbar = omega*Y
// distortionary taxes (Section 5)
taun_bar = 0.2;
@#if fiscal_model == 1
tauk_bar = 0.1;
@#else
tauk_bar = 0;         // fiscal_model = 2: overwritten in steady_state_model, eq. (42)
@#endif
rho_n    = 0.9;
rho_k    = 0.9;
s_n      = 0.01;
s_k      = 0.01;
// debt feedback in the tax rules (Section 5.2)
gamma_n  = 0.025;
gamma_k  = 0.025;
DYbar    = 0.5;       // steady-state debt-GDP ratio (quarterly output)
// utility from government spending (Section 6), only used for welfare
xi       = 0.3;


model;
@#if fiscal_model == 0
    [name='(8), Euler equation for capital']
    1/C = betta * (1/C(+1)) * (Rk(+1) + 1 - delta);
@#else
    [name='(31)/(45), Euler equation for capital']
    1/C = betta * (1/C(+1)) * ((1-tau_k(+1))*Rk(+1) + 1 - delta);
@#endif
    [name='(9)/(32)/(46), Euler equation for bonds']
    1/C = betta * (1/C(+1)) * (1+r);
    [name='(10)/(33)/(47), labor demand']
    w = (1-alpha) * A * K(-1)^alpha * N^(-alpha);
    [name='(11)/(34)/(48), capital demand']
    Rk = alpha * A * K(-1)^(alpha-1) * N^(1-alpha);
@#if fiscal_model == 0
    [name='(12), labor supply']
    theta * N^chi = (1/C) * w;
@#else
    [name='(35)/(49), labor supply']
    theta * N^chi = (1/C) * (1-tau_n) * w;
@#endif
    [name='(13)/(36)/(50), production function']
    Y = A * K(-1)^alpha * N^(1-alpha);
    [name='(14)/(37)/(51), resource constraint']
    Y = C + I + G;
    [name='(15)/(38)/(52), capital accumulation']
    K = I + (1-delta)*K(-1);
    [name='(16), government spending']
    ln(G) = (1-rho_g)*ln(Gbar) + rho_g*ln(G(-1)) + s_g*eps_g;
    [name='(17), TFP']
    ln(A) = rho_a*ln(A(-1)) + s_a*eps_a;

@#if fiscal_model == 1
    [name='(39), capital tax rate']
    tau_k = (1-rho_k)*tauk_bar + rho_k*tau_k(-1) + s_k*eps_k;
    [name='(40), labor tax rate']
    tau_n = (1-rho_n)*taun_bar + rho_n*tau_n(-1) + s_n*eps_n;
@#endif

@#if fiscal_model <= 1
    // Additional variable: lump-sum taxes with D = 0 (Ricardian equivalence)
    [name='(6)/(29), government budget constraint with D = 0']
  @#if fiscal_model == 0
    G = T;
  @#else
    G = tau_k*Rk*K(-1) + tau_n*w*N + T;
  @#endif
@#else
    [name='(53), government budget constraint']
    G + r(-1)*D(-1) = tau_k*Rk*K(-1) + tau_n*w*N + D - D(-1);
    [name='debt-GDP ratio (start-of-period debt)']
    d = D(-1)/Y;
    [name='(54), capital tax rate']
    tau_k = (1-rho_k)*tauk_bar + rho_k*tau_k(-1) + (1-rho_k)*gamma_k*(d - DYbar) + s_k*eps_k;
    [name='(55), labor tax rate']
    tau_n = (1-rho_n)*taun_bar + rho_n*tau_n(-1) + (1-rho_n)*gamma_n*(d - DYbar) + s_n*eps_n;
@#endif

    // Additional variables
@#for v in logvars
    [name='log of @{v}']
    log_@{v} = ln(@{v});
@#endfor
end;


steady_state_model;
    A     = 1;
    r     = 1/betta - 1;
    // steady-state tax rates
@#if fiscal_model == 0
    tk_   = 0;
    tn_   = 0;
@#elseif fiscal_model == 1
    tk_   = tauk_bar;
    tn_   = taun_bar;
@#else
    // eq. (42): omega + (1/betta-1)*D/Y = alpha*tau_k + (1-alpha)*tau_n
    tauk_bar = (omega + (1/betta-1)*DYbar - (1-alpha)*taun_bar) / alpha;
    tk_   = tauk_bar;
    tn_   = taun_bar;
@#endif
    // ratios per unit of labor, eqs. (22)-(24) and (56)-(57)
    Rk    = (1/betta - (1-delta)) / (1-tk_);
    KN    = (alpha/Rk)^(1/(1-alpha));
    w     = (1-alpha) * KN^alpha;
    YN    = KN^alpha;
    CN    = (1-omega)*YN - delta*KN;
    // hours, eqs. (25) and (58)
    N     = ( (1-tn_)*w / (theta*CN) )^(1/(1+chi));
    K     = KN * N;
    Y     = YN * N;
    I     = delta * K;
    C     = CN * N;
    Gbar  = omega * Y;
    G     = Gbar;
@#if fiscal_model >= 1
    tau_k = tk_;
    tau_n = tn_;
@#endif
@#if fiscal_model <= 1
    T     = G - tk_*Rk*K - tn_*w*N;
@#else
    D     = DYbar * Y;
    d     = DYbar;
@#endif
@#for v in logvars
    log_@{v} = ln(@{v});
@#endfor
end;


steady;
check;

shocks;
    var eps_a = 1;
    var eps_g = 1;
@#if fiscal_model >= 1
    var eps_n = 1;
    var eps_k = 1;
@#endif
end;


//----------------------------------------------------------------------------
// Helpers for storing and plotting IRFs
//----------------------------------------------------------------------------
T_irf  = 40;
styles = {'k-','k--','k:'};
p_     = @(nm) M_.params(strcmp(M_.param_names, nm));

@#if fiscal_model == 2
    @#define stochsimul = "stoch_simul(order=1, irf=40, nograph, noprint, irf_plot_threshold=0) log_G log_Y log_C log_I log_N r log_D tau_n tau_k;"
    // panels: {variable, title}; the first panel is the shocked variable
    panels   = {'', ''; 'log_Y','Y'; 'log_C','C'; 'log_I','I'; 'log_N','N'; 'r','r'; 'log_D','D'; 'tau_n','\tau^n'; 'tau_k','\tau^k'};
    nrow = 3;
@#elseif fiscal_model == 1
    @#define stochsimul = "stoch_simul(order=1, irf=40, nograph, noprint, irf_plot_threshold=0) log_G log_Y log_C log_I log_N r tau_n tau_k;"
    panels   = {'', ''; 'log_Y','Y'; 'log_C','C'; 'log_I','I'; 'log_N','N'; 'r','r'};
    nrow = 2;
@#else
    @#define stochsimul = "stoch_simul(order=1, irf=40, nograph, noprint, irf_plot_threshold=0) log_G log_Y log_C log_I log_N r;"
    panels   = {'', ''; 'log_Y','Y'; 'log_C','C'; 'log_I','I'; 'log_N','N'; 'r','r'};
    nrow = 2;
@#endif
npan = size(panels, 1);

// first panel for each shock: {shock, variable, title}
@#if fiscal_model >= 1
    shock_list = {'eps_g','log_G','G'; 'eps_n','tau_n','\tau^n'; 'eps_k','tau_k','\tau^k'};
@#else
    shock_list = {'eps_g','log_G','G'};
@#endif

// stores oo_.irfs in a struct after each run, filling IRFs that Dynare dropped with zeros
//@#define store_irfs = "S_ = oo_.irfs; for js = 1:size(shock_list,1), for jp = 1:npan, nm_ = panels{jp,1}; if jp == 1, nm_ = shock_list{js,2}; end, fn_ = [nm_ '_' shock_list{js,1}]; if ~isfield(S_, fn_), S_.(fn_) = zeros(1,T_irf); end, end, end"

// impact government spending multiplier dY/dG, see header
mult_ = @(S) S.log_Y_eps_g(1) / S.log_G_eps_g(1) / p_('omega');


//----------------------------------------------------------------------------
// Baseline
//----------------------------------------------------------------------------
oo_.irfs = struct();
@{stochsimul}
S_ = store_irfs(oo_.irfs, shock_list, panels, T_irf);
base = S_;

@#if fiscal_model == 0
    fig_g = 'IRFs to a Government Spending Shock, Lump-Sum Taxes (Section 4.1)';
    mult_notes = 0.3237;
@#elseif fiscal_model == 1
    fig_g = 'IRFs to a Government Spending Shock, Distortionary Taxes and Lump-Sum Finance (Section 5.1)';
    mult_notes = 0.3256;
@#else
    fig_g = 'IRFs to a Government Spending Shock, No Lump-Sum Taxes (Section 5.2)';
    mult_notes = 0.3131;
@#endif

for js = 1:size(shock_list,1)
    if js == 1
        fig_name = fig_g;
    else
        fig_name = ['IRFs to a ' shock_list{js,3} ' Shock' fig_g(strfind(fig_g, ','):end)];
    end
    figure('Name', fig_name);
    for k = 1:npan
        nm_ = panels{k,1}; tt_ = panels{k,2};
        if k == 1, nm_ = shock_list{js,2}; tt_ = shock_list{js,3}; end
        subplot(nrow,3,k); plot(1:T_irf, base.([nm_ '_' shock_list{js,1}]), 'k-', 'LineWidth', 2);
        title(tt_); xlim([0 T_irf]);
    end
end

fprintf('\nImpact government spending multiplier dY/dG: %6.4f   | notes: %6.4f\n', mult_(base), mult_notes);


@#if fiscal_model == 0

    //------------------------------------------------------------------------
    // Section 4.1: different persistence of government spending rho_G
    //------------------------------------------------------------------------
    runs_rho = {};
    @#for rhoval in ["0.95", "0.7", "0.99"]
        set_param_value('rho_g', @{rhoval});
        oo_.irfs = struct();
        @{stochsimul}
        S_ = store_irfs(oo_.irfs, shock_list, panels, T_irf);
        runs_rho{end+1} = S_;
    @#endfor
    set_param_value('rho_g', 0.95);
    leg_rho = {'\rho_g = 0.95', '\rho_g = 0.7', '\rho_g = 0.99'};

    figure('Name','IRFs to a Government Spending Shock, Different \rho_G (Section 4.1)');
    for k = 1:npan
        nm_ = panels{k,1}; tt_ = panels{k,2};
        if k == 1, nm_ = 'log_G'; tt_ = 'G'; end
        subplot(nrow,3,k); hold on;
        for jr = 1:3, plot(1:T_irf, runs_rho{jr}.([nm_ '_eps_g']), styles{jr}, 'LineWidth', 2); end
        title(tt_); xlim([0 T_irf]); box on;
        if k == 4, legend(leg_rho, 'Location', 'southeast'); end
    end

    fprintf('Impact multipliers for rho_G = 0.95, 0.7, 0.99: %6.4f %6.4f %6.4f (not reported in the notes)\n', ...
        mult_(runs_rho{1}), mult_(runs_rho{2}), mult_(runs_rho{3}));

@#endif


@#if fiscal_model == 2

    //------------------------------------------------------------------------
    // Section 6: optimal tax rates in the long run
    //------------------------------------------------------------------------
    // steady state as a function of (tau_k, tau_n, omega), eqs. (56)-(61)
    a_ = p_('alpha'); b_ = p_('betta'); de_ = p_('delta'); th_ = p_('theta');
    ch_ = p_('chi'); xi_ = p_('xi'); DY_ = p_('DYbar'); om_ = p_('omega');

    KN_  = @(tk) ((1-tk)*a_ / (1/b_ - (1-de_)))^(1/(1-a_));
    CN_  = @(tk,om) (1-om)*KN_(tk)^a_ - de_*KN_(tk);
    N_   = @(tk,tn,om) ((1-tn)*(1-a_)*KN_(tk)^a_ / (th_*CN_(tk,om)))^(1/(1+ch_));
    U_   = @(tk,tn,om) log(CN_(tk,om)*N_(tk,tn,om)) - th_*N_(tk,tn,om)^(1+ch_)/(1+ch_) ...
                       + xi_*log(om*KN_(tk)^a_*N_(tk,tn,om));
    // eq. (62) solved for tau_n
    tn_bc = @(tk,om) (om + (1/b_-1)*DY_ - a_*tk) / (1-a_);

    // benchmark: tau_n = 0.2, tau_k from (62), as in Section 5.2
    tk0 = (om_ + (1/b_-1)*DY_ - (1-a_)*p_('taun_bar')) / a_;
    U0  = U_(tk0, p_('taun_bar'), om_);

    // Experiment 1: choose tau_k >= 0 (tau_n from (62), tau_n >= 0), omega fixed
    tk_max = (om_ + (1/b_-1)*DY_) / a_;
    obj1   = @(tk) -U_(tk, tn_bc(tk,om_), om_);
    tk1    = fminbnd(obj1, 0, tk_max, optimset('TolX', 1e-10));
    if obj1(0) <= obj1(tk1), tk1 = 0; end        // corner solution
    tn1    = tn_bc(tk1, om_);
    U1     = -obj1(tk1);

    // Experiment 2: choose tau_k >= 0 and omega, tau_k = x(1)^2 enforces non-negativity
    obj2   = @(x) -U_(x(1)^2, tn_bc(x(1)^2,x(2)), x(2)) + 1e6*(tn_bc(x(1)^2,x(2)) < 0);
    x2     = fminsearch(obj2, [0.3 0.2], optimset('TolX', 1e-10, 'TolFun', 1e-12, 'MaxFunEvals', 1e5, 'MaxIter', 1e5));
    tk2    = x2(1)^2; om2 = x2(2);
    if obj2([0 om2]) <= obj2(x2), tk2 = 0; end   // corner solution
    tn2    = tn_bc(tk2, om2);
    U2     = U_(tk2, tn2, om2);

    fprintf('\nSection 6: optimal steady-state tax rates (D/Y = %4.2f, xi = %4.2f)\n', DY_, xi_);
    fprintf('%-38s %8s %8s %8s %10s   %s\n', '', 'tau_n', 'tau_k', 'omega', 'U', '| notes');
    fprintf('%-38s %8.4f %8.4f %8.4f %10.4f   | %8.4f %8.4f %8.4f %10.4f\n', 'tau_n = 0.2, tau_k from (62)', p_('taun_bar'), tk0, om_, U0, 0.2, NaN, 0.2, -1.0923);
    fprintf('%-38s %8.4f %8.4f %8.4f %10.4f   | %8.4f %8.4f %8.4f %10.4f\n', 'optimal tau_n, tau_k', tn1, tk1, om_, U1, 0.3076, 0, 0.2, -1.0349);
    fprintf('%-38s %8.4f %8.4f %8.4f %10.4f   | %8.4f %8.4f %8.4f %10.4f\n', 'optimal tau_n, tau_k, omega', tn2, tk2, om2, U2, 0.2621, 0, 0.1679, -1.0291);
    fprintf('(The notes report omega = 0.1679; tau_n = 0.2621 and (62) imply omega = 0.1697.)\n');

@#endif
