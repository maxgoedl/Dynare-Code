// ------------------------------------------------------------------------
/* Extensions of the Basic RBC Model based on Eric Sims's lecture notes

 Eric Sims's "Graduate Macro Theory II: Extensions of Basic RBC Framework",
 University of Notre Dame, Spring 2024.

 One model nests all extensions. Each one is governed by a parameter.
 At the values in the calibration block, all extensions
 are off and the model is the basic RBC model (RBC_basic.mod):

   Section  Extension                           Parameter      Off
   2.1      indivisible labor                   chi            0.5  (on: 0)
   2.2.1    KPR preferences                     sigma          1
   2.2.1    GHH preferences                     ghh            0    (on: 1)
   2.2.2    habit formation, internal           h              0
   2.2.2    habit formation, external           h_ext          0
   2.3      capital adjustment costs            phi_k          0
   2.3      investment adjustment costs         phi_i          0
   2.4      permanent productivity shocks       s_g            0
   2.5      variable capital utilization        phi_u          0
   2.6      preference shocks                   s_psi, s_nu    0
   2.7      investment shocks                   s_z            0
   2.8      money growth shocks                 s_m            0
   2.8.3    cash in advance                     cia            0    (on: 1)

 Notes:
 - Preferences: with X = C - h*C(-1) - h_ext*C(-1) - ghh*V and
   V = nu*theta*N^(1+chi)/(1+chi), period utility is
   psi*( X*exp(-(1-ghh)*V) )^(1-sigma)/(1-sigma), or its log if sigma = 1.
   ghh = 0 is KPR (separable if sigma = 1), ghh = 1 is GHH. Set ghh to 0 or 1 only.
 - Labor: the notes switch between theta*ln(1-N) and theta*N^(1+chi)/(1+chi).
   To first order only the Frisch elasticity matters, so chi covers both:
   chi = 0.5 is equivalent to theta*ln(1-N) at N = 1/3 (elasticity (1-N)/N = 2),
   chi = 0 is indivisible labor, and chi = 1 is used in Section 2.3. For Sections
   2.6 and 2.7 the notes state chi = 1, but their figures match chi = 0, so both
   are plotted.
 - Utilization: phi_u = 1/phi_2 in the notes, so phi_u = 0 fixes u = 1. The notes'
   phi_1 is pinned down by u = 1 in steady state (Rkbar below).
 - Permanent shocks: g is the gross growth rate of the permanent component of TFP
   (mean growth is zero), and gy = g^(1/(1-alpha)) that of the trend in Y, C, I, w,
   K and m, which are detrended. s_g is the long-run effect on TFP. GHH preferences
   and money in the utility function are assumed to scale with the trend.
 - Money: with cia = 0, money is in the utility function and has no effect on the
   real variables. With cia = 1, the cash-in-advance constraint always binds.
   Do not combine cia = 1 with strong habits: the equilibrium is indeterminate
   (Blanchard-Kahn fails) at, e.g., h = 0.2 or h_ext = 0.5. The notes state
   zeta = 2, but their figures match zeta = 0.5 (irrelevant for real variables).
 - Timing follows Dynare's end-of-period convention: K(-1) is used in t.

 (C) 2026 Max Gödl, University of the Bundeswehr Munich.
*/


// variables that are also reported in logs
@#define logvars = ["Y", "C", "I", "N", "K", "w", "TFP", "g"]

var Y       ${Y}$           (long_name='output')
    C       ${C}$           (long_name='consumption')
    I       ${I}$           (long_name='investment')
    N       ${N}$           (long_name='hours')
    K       ${K}$           (long_name='capital stock')
    u       ${u}$           (long_name='capital utilization')
    w       ${w}$           (long_name='real wage')
    Rk      ${R^k}$         (long_name='rental rate of capital services')
    r       ${r}$           (long_name='real interest rate')
    q       ${q}$           (long_name='relative price of capital')
    UX      ${U_X}$         (long_name='marginal utility of X')
    lam     ${\lambda}$     (long_name='multiplier on budget constraint')
    TFP     ${\hat{A}}$     (long_name='measured TFP')
    A       ${A}$           (long_name='transitory TFP')
    g       ${g}$           (long_name='gross growth rate of permanent TFP')
    psi     ${\psi}$        (long_name='intertemporal preference shock')
    nu      ${\nu}$         (long_name='intratemporal preference shock')
    Z       ${Z}$           (long_name='investment shock')
    mu      ${\mu}$         (long_name='multiplier on cash-in-advance constraint')
    m       ${m}$           (long_name='real money balances')
    Pi      ${\Pi}$         (long_name='gross inflation')
    i       ${i}$           (long_name='nominal interest rate')
    gM      ${g^M}$         (long_name='nominal money growth')
@#for v in logvars
    log_@{v}    ${\ln @{v}}$    (long_name='log of @{v}')
@#endfor
    ;

varexo eps_a    ${\varepsilon^A}$       (long_name='transitory TFP shock')
       eps_g    ${\varepsilon^g}$       (long_name='permanent TFP shock')
       eps_psi  ${\varepsilon^\psi}$    (long_name='intertemporal preference shock')
       eps_nu   ${\varepsilon^\nu}$     (long_name='intratemporal preference shock')
       eps_z    ${\varepsilon^Z}$       (long_name='investment shock')
       eps_m    ${\varepsilon^M}$       (long_name='money growth shock');

parameters betta alpha delta theta Nbar chi sigma ghh h h_ext phi_k phi_i phi_u
           cia psi_m zeta gMbar rho_a rho_g rho_psi rho_nu rho_z rho_m
           s_a s_g s_psi s_nu s_z s_m;

//----------------------------------------------------------------------------
// Calibration: basic RBC model, all extensions off
//----------------------------------------------------------------------------
betta   = 0.99;
alpha   = 1/3;
delta   = 0.02;
Nbar    = 1/3;      // steady-state hours target
theta   = 3;        // overwritten in steady_state_model
rho_a   = 0.979;
s_a     = 0.009;
// preferences
chi     = 0.5;      // inverse Frisch elasticity
sigma   = 1;
ghh     = 0;
h       = 0;
h_ext   = 0;
// capital
phi_k   = 0;
phi_i   = 0;
phi_u   = 0;
// money
cia     = 0;
psi_m   = 1;
zeta    = 0.5;      // the notes say 2, but their figures imply 0.5 (see header)
gMbar   = 0;        // steady-state money growth = inflation
// additional shocks
rho_g   = 0;        s_g     = 0;
rho_psi = 0.9;      s_psi   = 0;
rho_nu  = 0.9;      s_nu    = 0;
rho_z   = 0.9;      s_z     = 0;
rho_m   = 0.5;      s_m     = 0;


model;
    #Rkbar = 1/betta - (1-delta);                   // steady-state rental rate
    #gy    = g^(1/(1-alpha));                       // trend growth
    #sdf   = betta * lam(+1)/lam * g(+1)^(-sigma/(1-alpha));
    #V     = nu * theta * N^(1+chi)/(1+chi);
    #X     = C - (h+h_ext)*C(-1)/gy - ghh*V;
    #ik    = I / (K(-1)/gy);                        // investment-capital ratio
    #ik1   = I(+1) / (K/g(+1)^(1/(1-alpha)));
    #x     = I/I(-1) * gy;                          // investment growth
    #x1    = I(+1)/I * g(+1)^(1/(1-alpha));
    // depreciation delta(u) with phi_2 = 1/phi_u, using the FOC for utilization
    #du    = delta + (Rkbar + Rk/q)/2 * (u-1);
    #du1   = delta + (Rkbar + Rk(+1)/q(+1))/2 * (u(+1)-1);

    // Households
    [name='marginal utility of X']
    UX = psi * X^(-sigma) * exp(-(1-ghh)*(1-sigma)*V);
    [name='marginal utility of consumption, internal habit and cash in advance']
    lam + mu = UX - betta*h * UX(+1) * g(+1)^(-sigma/(1-alpha));
    [name='labor supply']
    UX * nu*theta*N^chi * (ghh + (1-ghh)*X) = lam * w;
    [name='Euler equation for bonds']
    1 = sdf * (1+r);
    [name='Euler equation for capital']
    q = sdf * ( Rk(+1)*u(+1) + q(+1)*( 1 - du1 + phi_k*(ik1-delta)*ik1 - phi_k/2*(ik1-delta)^2 ) );
    [name='investment']
    1 = q * ( Z*(1 - phi_i/2*(x-1)^2 - phi_i*(x-1)*x) - phi_k*(ik-delta) )
        + sdf * q(+1) * Z(+1) * phi_i*(x1-1)*x1^2;
    [name='capital utilization']
    u - 1 = phi_u * (Rk/q - Rkbar);
    [name='capital accumulation']
    K = Z*(1 - phi_i/2*(x-1)^2)*I + (1 - du - phi_k/2*(ik-delta)^2) * K(-1)/gy;

    // Firms and market clearing
    [name='production function']
    Y = A * (u*K(-1)/gy)^alpha * N^(1-alpha);
    [name='labor demand']
    w = (1-alpha) * Y/N;
    [name='capital demand']
    Rk = alpha * Y/(u*K(-1)/gy);
    [name='resource constraint']
    Y = C + I;
    [name='measured TFP (relative to permanent component)']
    TFP = A * u^alpha;

    // Money
    [name='money demand']
    lam = betta * (lam(+1)+mu(+1))/Pi(+1) * g(+1)^(-sigma/(1-alpha)) + (1-cia)*psi_m*m^(-zeta);
    [name='cash-in-advance constraint (cia = 1) or mu = 0 (cia = 0)']
    cia*(m(-1)/(Pi*gy) - C) + (1-cia)*mu = 0;
    [name='Fisher equation']
    1 = sdf * (1+i)/Pi(+1);
    [name='money growth and real balances']
    gM = ln(m) - ln(m(-1)) + ln(Pi) + ln(gy);

    // Exogenous processes
    [name='transitory TFP']
    ln(A) = rho_a*ln(A(-1)) + s_a*eps_a;
    [name='permanent TFP, long-run effect s_g']
    ln(g) = rho_g*ln(g(-1)) + (1-rho_g)*s_g*eps_g;
    [name='intertemporal preference shock']
    ln(psi) = rho_psi*ln(psi(-1)) + s_psi*eps_psi;
    [name='intratemporal preference shock']
    ln(nu) = rho_nu*ln(nu(-1)) + s_nu*eps_nu;
    [name='investment shock']
    ln(Z) = rho_z*ln(Z(-1)) + s_z*eps_z;
    [name='money growth rule']
    gM = (1-rho_m)*gMbar + rho_m*gM(-1) + s_m*eps_m;

@#for v in logvars
    [name='log of @{v}']
    log_@{v} = ln(@{v});
@#endfor
end;


steady_state_model;
    A     = 1;
    g     = 1;
    psi   = 1;
    nu    = 1;
    Z     = 1;
    u     = 1;
    q     = 1;
    TFP   = 1;
    r     = 1/betta - 1;
    Rk    = 1/betta - (1-delta);
    N     = Nbar;
    K     = N * (alpha/Rk)^(1/(1-alpha));
    Y     = K^alpha * N^(1-alpha);
    I     = delta*K;
    C     = Y - I;
    w     = (1-alpha)*Y/N;
    gM    = gMbar;
    Pi    = exp(gMbar);
    i     = Pi/betta - 1;
    // lam/UX: habit, and the wedge 1/(1+i) from the cash-in-advance constraint
    lamUX = (1-betta*h) * (1 - cia*i/(1+i));
    // theta from the hours target (ghh = 0 or 1)
    theta = lamUX*w / ( N^chi * (ghh + (1-ghh)*(1-h-h_ext)*C) );
    V_    = theta*N^(1+chi)/(1+chi);
    UX    = ((1-h-h_ext)*C - ghh*V_)^(-sigma) * exp(-(1-ghh)*(1-sigma)*V_);
    lam   = lamUX*UX;
    mu    = (1-betta*h)*UX - lam;
    m     = cia*C*Pi + (1-cia)*( psi_m/lam*(1+i)/i )^(1/zeta);
@#for v in logvars
    log_@{v} = ln(@{v});
@#endfor
end;


steady;
check;

// standard deviations are s_a, s_g, etc.
shocks;
    var eps_a   = 1;
    var eps_g   = 1;
    var eps_psi = 1;
    var eps_nu  = 1;
    var eps_z   = 1;
    var eps_m   = 1;
end;


//----------------------------------------------------------------------------
// Experiments in the notes: each row is one figure, each value one line
//----------------------------------------------------------------------------
// {title, shock, other parameters that differ from the calibration, parameter, values}
experiments = {
    '2.1 Indivisible labor',             'eps_a',   {},                    'chi',     [0.5 0];
    '2.2.1 KPR preferences',             'eps_a',   {},                    'sigma',   [1 2 4];
    '2.2.1 GHH preferences',             'eps_a',   {'chi',1},             'ghh',     [0 1];
    '2.2.2 Habit formation',             'eps_a',   {},                    'h',       [0 0.9];
    '2.3 Capital adjustment costs',      'eps_a',   {'chi',1},             'phi_k',   [0 2 4];
    '2.3 Investment adjustment costs',   'eps_a',   {'chi',1},             'phi_i',   [0 2 4];
    '2.4 Transitory TFP shock',          'eps_a',   {'s_a',0.01},          'rho_a',   0.979;
    '2.4 Permanent TFP shock',           'eps_g',   {'s_g',0.01},          'rho_g',   [0 0.33];
    '2.5 Variable capital utilization',  'eps_a',   {},                    'phi_u',   [0 10 100];
    '2.6 Intertemporal preference shock','eps_psi', {'s_psi',0.01},        'chi',     [1 0];
    '2.6 Intratemporal preference shock','eps_nu',  {'s_nu',0.01},         'chi',     [1 0];
    '2.7 Investment shock',              'eps_z',   {'s_z',0.01},          'chi',     [1 0];
    '2.8 Money growth shock',            'eps_m',   {'s_m',0.01},          'cia',     [0 1]};

// {variable, title, loading on the permanent component of TFP}
ty_    = 1/(1-get_param_by_name('alpha'));
panels = {'log_Y','Y',ty_; 'log_C','C',ty_; 'log_I','I',ty_; 'log_N','N',0; ...
          'log_w','w',ty_; 'r','r',0; 'log_K','K',ty_; 'q','q',0; 'u','u',0; ...
          'log_TFP','measured TFP',1; 'Pi','\Pi',0; 'i','i',0};
styles  = {'k-','k--','k:'};
params0 = M_.params;

fprintf('\nHP-filtered moments, TFP shocks only\n%-46s %8s %12s %8s\n', '', 'sd(Y)', 'sd(N)/sd(Y)', 'sd(TFP)');

for jx = 1:size(experiments,1)
    [name_, shock_, fixed_, par_, vals_] = experiments{jx,:};
    figure('Name', name_);
    for jv = 1:numel(vals_)
        M_.params = params0;
        for jf = 1:2:numel(fixed_),
            set_param_value(fixed_{jf}, fixed_{jf+1});
        end
        set_param_value(par_, vals_(jv));
        oo_.irfs = struct();
        stoch_simul(order=1, irf=40, nograph, noprint, irf_plot_threshold=0, hp_filter=1600)
            log_Y log_N log_TFP log_C log_I log_w log_K log_g r q u Pi i;

        // IRFs in levels: add back the permanent component of TFP
        for jp = 1:size(panels,1)
            irf_ = zeros(1,40);
            if isfield(oo_.irfs, [panels{jp,1} '_' shock_]), irf_ = oo_.irfs.([panels{jp,1} '_' shock_]); end
            if strcmp(shock_, 'eps_g'), irf_ = irf_ + panels{jp,3}*cumsum(oo_.irfs.log_g_eps_g); end
            irf_(abs(irf_) < 1e-10) = 0;
            subplot(3,4,jp); hold on; box on;
            plot(1:40, irf_, styles{jv}, 'LineWidth', 1.5); title(panels{jp,2}); xlim([1 40]);
        end

        label_ = sprintf('%s = %g', par_, vals_(jv));
        if strcmp(shock_, 'eps_a')
            sd_ = sqrt(diag(oo_.var));
            fprintf('%-34s %-11s %8.4f %12.2f %8.4f\n', name_, label_, sd_(1), sd_(2)/sd_(1), sd_(3));
        end
    end
    subplot(3,4,1); legend(arrayfun(@(v_) sprintf('%s = %g', par_, v_), vals_, 'UniformOutput', false), 'Interpreter', 'none');
end
M_.params = params0;

// Moments reported in the notes, sd(Y) and sd(N)/sd(Y):
//   2.1    chi = 0.5: 0.017, 0.43      chi = 0:  0.022, 0.69
//   2.2.1  ghh = 0:   0.015, 0.33      ghh = 1:  0.0176, 0.5
//   2.5    phi_u = 0: 0.017, 0.43      10: 0.019, -      100: 0.027, 0.49
//          sd(TFP): 0.0117, 0.0131, 0.0184 (the notes use phi_2 = 100, 0.1, 0.01)
