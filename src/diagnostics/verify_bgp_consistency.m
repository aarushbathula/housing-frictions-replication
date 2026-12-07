%% =========================================================================
%%  verify_bgp_consistency.m — Verify all BGP equations at calibrated values
%% =========================================================================
%%  Not part of the canonical replication run. Not reported in the dissertation.
%%  Checks that calibrate_bgp_targets() produces values satisfying every
%%  structural model equation from Chapter 2 / Appendix A to machine precision,
%%  independently of Dynare.
%%
%%  A maximum residual below 1e-6 confirms internal consistency of the
%%  calibration. Any residual above 1e-6 indicates a coding error.
%%
%%  Inputs: none. Outputs: none returned; prints a residual table to the console.
%%  Paper exhibit: none; internal-consistency check on calibrate_bgp_targets.m.
%% =========================================================================

cfg = params();
p   = cfg.calibration;
bgp = cfg.bgp;
iv  = cfg.initval;   % holds all SS value-function levels

%% -----------------------------------------------------------------------
%% Convenience aliases
%% -----------------------------------------------------------------------
s      = bgp.s;       H      = bgp.H;      V      = bgp.V;
u      = bgp.u;       theta  = bgp.theta;  M_val  = bgp.M;
q      = bgp.q;       pi_m   = bgp.pi_m;   iota   = bgp.iota;
I_val  = bgp.I;       g_val  = bgp.g;      beta_g = bgp.beta_g;
W_R    = bgp.W_R;     W_S    = bgp.W_S;

W_U    = iv.W_U;      r_t    = iv.r_tilde;
J_F    = iv.J_F;      J_V    = iv.J_V;
Y_t    = iv.Y_tilde;  C_t    = iv.C_tilde; W_agg  = iv.W_agg;

kappa_I = p.kappa_I_bar;
gamma_V = p.gamma_V_bar;
rho     = beta_g * (1 - p.delta_h);

% Matching probability at calibrated theta (log_mu = 0 at SS)
m_theta = matching_probability(theta, p);

%% -----------------------------------------------------------------------
%% Equation residuals — all should be ~0
%% -----------------------------------------------------------------------
R = struct();

% --- Market clearing / definitions ---
R.V_identity    = V - (H - s);
R.u_identity    = u - (iota + p.lambda_d * s);
R.theta_def     = theta - V / u;
R.M_matching    = M_val - u * m_theta;
R.q_def         = q - M_val / V;
R.pi_m_def      = pi_m - M_val / u;

% --- BGP laws of motion (s(+1)=s => M = lambda_d*s; H(+1)=H => I = delta_h*H) ---
R.s_law_bgp     = M_val - p.lambda_d * s;
R.H_law_bgp     = I_val - p.delta_h * H;

% --- Growth ---
R.g_def         = g_val - p.nu * s^p.xi;

% --- Bellman equations (BGP: all value functions are stationary) ---
R.W_R_bgp       = W_R * (1 - beta_g) - 1;
R.W_S_entry     = W_S - W_R;
R.W_S_bellman   = W_S - ((1 - p.chi_tilde) ...
                    + beta_g * (pi_m * W_U + (1 - pi_m) * W_S));
R.W_U_bellman   = W_U - (p.z0 * s^p.psi - r_t - p.phi0 * s ...
                    + beta_g * ((1 - p.lambda_d) * W_U + p.lambda_d * W_S));
R.J_F_bellman   = J_F - (r_t + rho * ((1 - p.delta) * J_F + p.delta * J_V));
R.J_V_bellman   = J_V - (-gamma_V + rho * (q * J_F + (1 - q) * J_V));

% --- Nash bargaining ---
R.nash          = p.phi * (J_F - J_V) - (1 - p.phi) * (W_U - W_S);

% --- Investment FOC ---
R.inv_foc       = kappa_I * I_val - beta_g * J_V;

% --- Aggregates ---
R.Y_def         = Y_t - ((1 - s) + p.z0 * s^(1 + p.psi));
R.C_def         = C_t - (Y_t - 0.5 * kappa_I * I_val^2 - gamma_V * V);
R.W_agg_def     = W_agg - (C_t - p.chi_tilde * u - p.phi0 * s^2);

%% -----------------------------------------------------------------------
%% Report
%% -----------------------------------------------------------------------
names     = fieldnames(R);
max_resid = 0;

fprintf('\nBGP CONSISTENCY CHECK\n');
fprintf('%-22s  %14s\n', 'Equation', 'Abs. residual');
fprintf('%s\n', repmat('-', 1, 40));
for i = 1:numel(names)
    resid     = abs(R.(names{i}));
    max_resid = max(max_resid, resid);
    flag      = '';
    if resid > 1e-6, flag = '  <<< LARGE'; end
    fprintf('%-22s  %14.3e%s\n', names{i}, resid, flag);
end
fprintf('%s\n', repmat('-', 1, 40));
fprintf('Max absolute residual: %.3e\n\n', max_resid);

if max_resid < 1e-6
    fprintf('PASS — all BGP equations satisfied to < 1e-6.\n\n');
else
    fprintf('FAIL — one or more residuals exceed 1e-6.\n\n');
end
