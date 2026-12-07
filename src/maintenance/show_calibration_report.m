%% show_calibration_report.m — Print the full BGP calibration report to the console.
%  Maintenance utility; not part of the canonical replication run.
%  Useful for spot-checking calibrated values against Chapter 4 (tab:params_cal,
%  tab:params_targets) without regenerating all output tables.
%
%  Inputs: none. Outputs: none returned; prints the report to the console.
%  Paper exhibit: none directly; cross-checks Chapter 4 tables.

cfg = params();

fprintf('\nEXPLICIT BGP CALIBRATION REPORT\n');
fprintf('===============================\n\n');

fprintf('Target moments\n');
fprintf('  Urban share s*:          %.4f\n', cfg.targets.s_star);
fprintf('  Vacancy share V/H:       %.4f\n', cfg.targets.vacancy_share);
fprintf('  Market tightness theta*: %.4f\n\n', cfg.targets.theta_star);

fprintf('Externally set parameters\n');
fprintf('  beta:                    %.6f\n', cfg.calibration.beta);
fprintf('  delta_h:                 %.6f\n', cfg.calibration.delta_h);
fprintf('  delta:                   %.6f\n', cfg.calibration.delta);
fprintf('  eta:                     %.6f\n', cfg.calibration.eta);
fprintf('  phi:                     %.6f\n', cfg.calibration.phi);
fprintf('  psi:                     %.6f\n', cfg.calibration.psi);
fprintf('  nu:                      %.6f\n', cfg.calibration.nu);
fprintf('  xi:                      %.6f\n', cfg.calibration.xi);
fprintf('  tilde gamma_V:           %.6f\n', cfg.calibration.gamma_V_bar);
fprintf('  tilde chi:               %.6f\n', cfg.calibration.chi_tilde);
fprintf('  tilde phi_0:             %.6f\n\n', cfg.calibration.phi0);

fprintf('Recovered internal parameters\n');
fprintf('  z0:                      %.6f\n', cfg.calibration.z0);
fprintf('  mu:                      %.6f\n', cfg.calibration.mu_bar);
fprintf('  kappa_I:                 %.6f\n\n', cfg.calibration.kappa_I_bar);

fprintf('Implied BGP objects\n');
fprintf('  lambda:                  %.6f\n', cfg.calibration.lambda_d);
fprintf('  H*:                      %.6f\n', cfg.bgp.H);
fprintf('  V*:                      %.6f\n', cfg.bgp.V);
fprintf('  u*:                      %.6f\n', cfg.bgp.u);
fprintf('  M*:                      %.6f\n', cfg.bgp.M);
fprintf('  q*:                      %.6f\n', cfg.bgp.q);
fprintf('  pi*:                     %.6f\n', cfg.bgp.pi_m);
fprintf('  I*:                      %.6f\n', cfg.bgp.I);
fprintf('  g*:                      %.6f\n', cfg.bgp.g);
fprintf('  beta*:                   %.6f\n', cfg.bgp.beta_g);
fprintf('  rho:                     %.6f\n\n', cfg.bgp.rho);

fprintf('Diagnostics\n');
fprintf('  Vacancy elasticity eps:  %.6f\n', cfg.calibration_diagnostics.hosios_epsilon);
fprintf('  Searcher Hosios share:   %.6f\n', cfg.calibration_diagnostics.hosios_searcher_share);
fprintf('  Hosios gap phi-(1-eps):  %.6f\n', cfg.calibration_diagnostics.hosios_gap);
fprintf('  Invest./output share:    %.6f\n', cfg.calibration_diagnostics.investment_output_share);
fprintf('  Omega^g = beta*nu*xi*s^(xi-1)*V*: %.6f\n', cfg.calibration_diagnostics.omega_g);
fprintf('  Urban value gap WU-WS:   %.6f\n', cfg.calibration_diagnostics.urban_value_gap);
