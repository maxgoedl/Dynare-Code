// ------------------------------------------------------------------------
/* Basic Real Business Cycle Model based on Eric Sims's lecture notes
*
* Eric Sims's "Business Cycle Facts and the Quantitative Performance of the RBC
* Model", Graduate Macro Theory II, University of Notre Dame, Spring 2024.
*
* The model has log utility over consumption, Cobb-Douglas production, and an
* AR(1) process for log TFP.
* Two specifications of the disutility of labor are implemented. Select them 
* with the macro switch below, or from the command line:
*   dynare RBC_basic -Dfrisch_model=0  -> theta*ln(1-N), labor supply eq. (12),
*                                         Table 4 (Frisch elasticity (1-N)/N = 2
*                                         in steady state)
*   dynare RBC_basic -Dfrisch_model=1  -> -theta*N^(1+eta)/(1+eta), labor supply
*                                         eq. (34), Section 5.1, Table 5 (Frisch
*                                         elasticity 1/eta = 1)
*
* Replicates the model moments in Tables 4 and 5: standard deviation, standard
* deviation relative to output, correlation with output and first-order
* autocorrelation of HP-filtered (lambda = 1600) output, consumption, investment,
* hours, average labor productivity, the real wage, the real interest rate and
* TFP. The data moments (Tables 1-3) are not replicated.
*
* Notes:
* - Moments are theoretical moments of the first-order solution, HP-filtered in
*   the frequency domain (stoch_simul with hp_filter=1600 and no periods option),
*   as in Eric's Dynare code. All variables except the real interest rate are in
*   logs; the real interest rate is in levels (absolute deviations).
* - Calibration: the notes target N = 0.33 in Section 3 but report theta = 1.71,
*   which is the value implied by N = 1/3 (N = 0.33 implies theta = 1.74).
*   Section 5.1 targets N = 1/3. This file targets N = 1/3 in both
*   specifications (parameter Nbar). theta is computed in the steady_state_model
*   block from the target, eqs. (30) and (36).
* - Average labor productivity Y/N is proportional to the real wage, so the two
*   rows of the tables coincide.
* - At the end of the file, the moments are printed next to the values reported
*   in the notes.
*
* (C) 2026 Max Gödl, University of the Bundeswehr Munich.
*/


@#ifndef frisch_model
    @#define frisch_model = 0
@#endif

// variables whose moments are reported in logs
@#define logvars = ["Y", "C", "I", "N", "ALP", "w", "A", "K"]

var Y       ${Y}$           (long_name='output')
    C       ${C}$           (long_name='consumption')
    I       ${I}$           (long_name='investment')
    N       ${N}$           (long_name='hours')
    K       ${K}$           (long_name='capital stock')
    A       ${A}$           (long_name='TFP')
    w       ${w}$           (long_name='real wage')
    Rk      ${R^k}$         (long_name='rental rate of capital')
    r       ${r}$           (long_name='real interest rate')
    ALP     ${Y/N}$         (long_name='average labor productivity')
@#for v in logvars
    log_@{v}    ${\ln @{v}}$    (long_name='log of @{v}')
@#endfor
    ;

varexo eps_a    ${\varepsilon^A}$   (long_name='TFP shock');

parameters betta alpha delta theta eta Nbar rho_a s_a;

//----------------------------------------------------------------------------
// Calibration, Section 3 (pp. 7-10) and Section 5.1
//----------------------------------------------------------------------------
betta   = 0.99;
alpha   = 1/3;
delta   = 0.02;
Nbar    = 1/3;      // steady-state hours target (see header)
eta     = 1;        // inverse Frisch elasticity, only used if frisch_model = 1
rho_a   = 0.979;
s_a     = 0.009;
theta   = 1.71;     // overwritten in steady_state_model, eq. (30) or (36)


model;
    [name='(11), Euler equation for capital']
    1/C = betta * (1/C(+1)) * (Rk(+1) + 1 - delta);
@#if frisch_model == 0
    [name='(12), labor supply, theta*ln(1-N)']
    theta/(1-N) = (1/C) * w;
@#else
    [name='(34), labor supply, theta*N^(1+eta)/(1+eta)']
    theta * N^eta = (1/C) * w;
@#endif
    [name='(13), capital accumulation']
    K = I + (1-delta)*K(-1);
    [name='(14), TFP process']
    ln(A) = rho_a * ln(A(-1)) + s_a * eps_a;
    [name='(15), production function']
    Y = A * K(-1)^alpha * N^(1-alpha);
    [name='(16), resource constraint']
    Y = C + I;
    [name='(17), Euler equation for risk-free bonds']
    1/C = betta * (1/C(+1)) * (1+r);
    [name='(18), labor demand']
    w = (1-alpha) * A * K(-1)^alpha * N^(-alpha);
    [name='(19), capital demand']
    Rk = alpha * A * K(-1)^(alpha-1) * N^(1-alpha);

    // Additional variables
    [name='average labor productivity']
    ALP = Y/N;
@#for v in logvars
    [name='log of @{v}']
    log_@{v} = ln(@{v});
@#endfor
end;


steady_state_model;
    A     = 1;
    r     = 1/betta - 1;
    Rk    = 1/betta - (1-delta);
    // ratios per unit of labor, eqs. (20)-(29)
    KN    = (alpha/Rk)^(1/(1-alpha));
    YN    = KN^alpha;
    w     = (1-alpha) * KN^alpha;
    IN    = delta * KN;
    CN    = YN - IN;
    // levels, given the hours target
    N     = Nbar;
    K     = KN * N;
    Y     = YN * N;
    I     = IN * N;
    C     = CN * N;
    ALP   = Y/N;
@#if frisch_model == 0
    // eq. (30): theta/(1-N) = w/C
    theta = w/C * (1-N);
@#else
    // eq. (36): theta*N^eta = w/C
    theta = w/C / N^eta;
@#endif
@#for v in logvars
    log_@{v} = ln(@{v});
@#endfor
end;


steady;
check;

shocks;
    var eps_a = 1;
end;


//----------------------------------------------------------------------------
// Theoretical HP-filtered moments
//----------------------------------------------------------------------------
// the order of the variable list determines the rows of the table below
stoch_simul(order=1, irf=0, nograph, noprint, hp_filter=1600, ar=1)
    log_Y log_C log_I log_N log_ALP log_w r log_A;


//----------------------------------------------------------------------------
// Tables 4 and 5
//----------------------------------------------------------------------------
row_labels = {'Output', 'Consumption', 'Investment', 'Hours', ...
              'Avg. Labor Productivity', 'Wage', 'Real Rate', 'TFP'};

// oo_.var and oo_.autocorr follow the order of the variable list in stoch_simul
sd_     = sqrt(diag(oo_.var));
rel_sd  = sd_ / sd_(1);
corr_y  = oo_.var(:,1) ./ (sd_ * sd_(1));
acorr   = diag(oo_.autocorr{1});
moments = [sd_, rel_sd, corr_y, acorr];

// values reported in the notes, same rows and columns
@#if frisch_model == 0
    table_no = 4;
    moments_notes = [0.0164 1.0000 1.0000 0.7230;
                     0.0063 0.3839 0.9549 0.7708;
                     0.0533 3.2514 0.9924 0.7148;
                     0.0070 0.4291 0.9842 0.7136;
                     0.0096 0.5827 0.9915 0.7394;
                     0.0096 0.5827 0.9915 0.7394;
                     0.0005 0.0282 0.9715 0.7141;
                     0.0117 0.7147 0.9993 0.7197];
@#else
    table_no = 5;
    moments_notes = [0.0148 1.0000 1.0000 0.7239;
                     0.0059 0.3969 0.9602 0.7676;
                     0.0474 3.1994 0.9925 0.7159;
                     0.0047 0.3144 0.9843 0.7147;
                     0.0103 0.6928 0.9968 0.7330;
                     0.0103 0.6928 0.9968 0.7330;
                     0.0004 0.0284 0.9723 0.7150;
                     0.0117 0.7905 0.9987 0.7197];
@#endif

fprintf('\nTable %d: HP-filtered model moments (theta = %6.4f)\n', table_no, M_.params(strcmp(M_.param_names,'theta')));
fprintf('%-25s %10s %14s %12s %10s   %s\n', '', 'Std. Dev.', 'Rel. Std. Dev.', 'Corr w/ y_t', 'Autocorr', '| notes');
for k = 1:numel(row_labels)
    fprintf('%-25s %10.4f %14.4f %12.4f %10.4f   | %7.4f %7.4f %7.4f %7.4f\n', ...
        row_labels{k}, moments(k,:), moments_notes(k,:));
end
fprintf('Max. absolute difference to the notes: %8.2e\n', max(abs(moments(:) - moments_notes(:))));
