%% =========================================================================
%%  Housing Search, Urban Growth, and Under-Urbanisation
%%  Dynare .mod file — Locked Out of the City
%% =========================================================================
%%
%%  Model: discrete-time search-and-matching model of urban housing with
%%  endogenous entry, Nash-bargained rents, developer investment, and an
%%  urban scale externality on frontier productivity growth.
%%
%%  Reference: dissertation Chapter 2 (The Model) and Appendix A.
%%
%%  Timing convention:
%%    s_t and H_t are PREDETERMINED (cannot jump on impact).
%%    Dynare declaration: predetermined_variables s H;
%%
%%  This implementation hard-codes the interior-entry, unconstrained-matching
%%  benchmark used in the calibration and welfare code.
%%  All value functions and rents are in efficiency (detrended) units.
%%
%%  Inputs:  params_generated.inc, initval_generated.inc (written by
%%           sync_dynare_params.m from src/config/params.m; @#include'd below).
%%           Staged into interim/ and run from there by run_dynare_model.m.
%%  Outputs: interim/housing_search/Output/housing_search_results.mat (oo_, M_),
%%           read back by run_dynare_model.m. stoch_simul below also produces
%%           IRFs for the listed variables at order=1.
%%  Paper exhibit: Chapter 2 (The Model) and Appendix A; the decentralised
%%           equilibrium solved here underlies every IRF and welfare exhibit
%%           produced via run_dynare_model.m.
%% =========================================================================

var
    s           $s_t$           (long_name='housed urban population share')
    H           $H_t$           (long_name='housing capacity')
    V           $V_t$           (long_name='vacancies')
    u           $u_t$           (long_name='searcher pool')
    theta       $\theta_t$      (long_name='market tightness V/u')
    M           $M_t$           (long_name='matches')
    q           $q_t$           (long_name='vacancy fill rate')
    pi_m        $\pi_t$         (long_name='per-searcher match probability')
    iota        $\iota_t$       (long_name='entry mass')
    I           $I_t$           (long_name='housing investment')
    r_tilde     $\tilde{r}_t$   (long_name='rent in efficiency units')
    W_R         $\tilde{W}^R_t$ (long_name='rural value, detrended')
    W_S         $\tilde{W}^S_t$ (long_name='searcher value, detrended')
    W_U         $\tilde{W}^U_t$ (long_name='housed urban value, detrended')
    J_F         $\tilde{J}^F_t$ (long_name='filled unit value, detrended')
    J_V         $\tilde{J}^V_t$ (long_name='vacant unit value, detrended')
    Y_tilde     $\tilde{Y}_t$   (long_name='aggregate output, detrended')
    C_tilde     $\tilde{C}_t$   (long_name='aggregate consumption, detrended')
    g           $g_t$           (long_name='productivity growth rate')
    W_agg       $\tilde{W}_t$   (long_name='aggregate welfare flow, detrended')
    log_mu      $\log \mu_t$    (long_name='log matching-efficiency state')
    log_kI      $\log \kappa_{I,t}$ (long_name='log construction-cost state')
    log_gV      $\log \gamma_{V,t}$ (long_name='log vacancy-cost state')
;

predetermined_variables s H;

varexo
    eps_mu      $\varepsilon^{\mu}$   (long_name='matching efficiency shock')
    eps_kI      $\varepsilon^{\kappa_I}$ (long_name='construction cost shock')
    eps_gV      $\varepsilon^{\gamma_V}$ (long_name='vacancy cost shock')
;

parameters
    beta        $\beta$
    delta_h     $\delta_h$
    delta       $\delta$
    eta         $\eta$
    phi         $\phi$
    psi         $\psi$
    nu          $\nu$
    xi          $\xi$
    z0          $z_0$
    mu_bar      $\bar{\mu}$
    kappa_I_bar $\bar{\kappa}_I$
    gamma_V_bar $\bar{\gamma}_V$
    chi_tilde   $\tilde{\chi}$
    phi0        $\tilde{\phi}_0$
    lambda_d    $\lambda$
    rho_mu      $\rho_{\mu}$
    rho_kI      $\rho_{\kappa_I}$
    rho_gV      $\rho_{\gamma_V}$
;

%% Keep params_generated.inc in sync with params.m via sync_dynare_params.
@#include "params_generated.inc"

model;
    % Local (non-stored) auxiliary expressions: current-period shocked
    % parameters, the growth-adjusted discount factor, and the exponential
    % matching function pi(theta) = 1 - exp(-mu_t*theta^(1-eta)).
    #mu_t      = mu_bar * exp(log_mu);
    #kappa_I_t = kappa_I_bar * exp(log_kI);
    #gamma_V_t = gamma_V_bar * exp(log_gV);
    #beta_g    = beta * (1 + g);
    #m_theta   = 1 - exp( -mu_t * theta^(1 - eta) );

    % Exogenous AR(1) shock processes (matching efficiency, construction
    % cost, vacancy carrying cost).
    log_mu = rho_mu * log_mu(-1) + eps_mu;
    log_kI = rho_kI * log_kI(-1) + eps_kI;
    log_gV = rho_gV * log_gV(-1) + eps_gV;

    % Matching block and urban-share law of motion. iota is entry mass net
    % of exogenous outflow lambda_d*s, so u (searcher pool) always includes
    % the constant replacement flow lambda_d*s even at iota = 0.
    V = H - s;
    u = iota + lambda_d * s;
    theta = V / u;
    M = u * m_theta;
    q    = M / V;
    pi_m = M / u;
    s(+1) = (1 - lambda_d) * s + M;

    % Frontier productivity growth as a power function of the urban share
    % (the agglomeration externality channel), Chapter 2.
    g = nu * s^xi;

    % Bellman equations for the rural outside option, searcher, and housed
    % urban resident, followed by the free-entry condition W_S = W_R that
    % pins down the number of searchers in equilibrium (this is what makes
    % entry endogenous rather than the population split being exogenous).
    W_R = 1 + beta_g * W_R(+1);
    W_S = (1 - chi_tilde) + beta_g * ( pi_m * W_U(+1) + (1 - pi_m) * W_S(+1) );
    W_U = z0 * s^psi - r_tilde - phi0 * s + beta_g * ( (1 - lambda_d) * W_U(+1) + lambda_d * W_S(+1) );
    W_S = W_R;

    % Landlord Bellmans (filled- and vacant-unit values) and the Nash
    % bargaining split of the match surplus between landlord (J_F - J_V) and
    % tenant (W_U - W_S), with bargaining weight phi on the landlord side.
    J_F = r_tilde + beta_g * (1 - delta_h) * ( (1 - delta) * J_F(+1) + delta * J_V(+1) );
    J_V = -gamma_V_t + beta_g * (1 - delta_h) * ( q * J_F(+1) + (1 - q) * J_V(+1) );
    phi * (J_F - J_V) = (1 - phi) * (W_U - W_S);

    % Housing capacity law of motion and the developer's investment
    % first-order condition (marginal cost of investment = discounted
    % marginal value of an additional vacant unit).
    H(+1) = (1 - delta_h) * H + I;
    kappa_I_t * I = beta_g * J_V(+1);

    % Aggregate resource constraint and the welfare-flow identity used
    % throughout Chapter 3 (Wflow = C - chi*u - phi0*s^2).
    Y_tilde = (1 - s) + z0 * s^(1 + psi);
    C_tilde = Y_tilde - (kappa_I_t / 2) * I^2 - gamma_V_t * V;
    W_agg = C_tilde - chi_tilde * u - phi0 * s^2;
end;

initval;
    @#include "initval_generated.inc"
end;

steady;
check;

shocks;
    var eps_mu;  stderr 0.01;
    var eps_kI;  stderr 0.01;
    var eps_gV;  stderr 0.01;
end;

stoch_simul(order=1, irf=40, nograph)
    s H V theta q pi_m iota I r_tilde g
    W_R W_U J_F J_V Y_tilde C_tilde W_agg
    log_mu log_kI log_gV;
