function eq = locate_ce_equilibria(p, s_lo, s_hi, n_grid)
%LOCATE_CE_EQUILIBRIA All CE BGP equilibria on [s_lo, s_hi], including corners.
%   Free entry is a complementary-slackness condition on the searcher
%   inflow iota in [0, 1-s]:
%       W_S = W_R   if 0 < iota < 1-s,
%       W_S >= W_R  if iota = 1-s   (the whole rural pool searches).
%   (iota = 0 would need pi = 1, which no matching form here allows.)
%   Matching is M = min{u*m(theta), V}, so the cap binds for theta <= theta_bar.
%   That gives four regimes:
%
%     'interior'       theta > theta_bar, FOC holds, W_S = W_R, iota interior.
%     'pool_corner'    theta > theta_bar, FOC holds, iota = 1-s, W_S >= W_R.
%     'rationing'      theta <= theta_bar (q = 1, V = M). The FOC is then
%                      independent of theta and pins s by itself; W_S = W_R
%                      pins pi = theta; iota interior.
%     'rationing_pool' as 'rationing', but iota = 1-s and W_S >= W_R.
%
%   v1 solved only the 'interior' regime and treated every other point as
%   infeasible. Near the calibration (q* = 0.917, iota* = 0.124 against
%   1-s* = 0.15) both bounds are close, so moderate shocks moved the
%   high-urbanisation equilibrium into an unsolved regime and only the
%   low-s root was reported.
%
%   Inputs:  p — parameter struct. s_lo, s_hi, n_grid — optional scan
%            settings (defaults 0.05, 0.98, 800).
%   Outputs: eq — struct array sorted by s, one element per equilibrium,
%            each a bgp_state struct plus field 'regime'.
%   Paper exhibit: none directly; used by solve_ce_equilibrium and the
%            equilibrium diagnostics.

if nargin < 2 || isempty(s_lo), s_lo = 0.05; end
if nargin < 3 || isempty(s_hi), s_hi = 0.98; end
if nargin < 4 || isempty(n_grid), n_grid = 800; end

if ~isfield(p, 'matching_form') || isempty(p.matching_form)
    p.matching_form = 'exponential';
end

opts = optimset('TolX', 1e-12, 'Display', 'off');
theta_bar = matching_cap_threshold(p);
s_grid = linspace(s_lo, s_hi, n_grid);

% The uncapped FOC path theta(s) ends where it reaches theta_bar. Past that
% point it is extended with the capped state at theta_bar, which is
% continuous with it, so that a root lying between the last uncapped grid
% point and the end of the path is still bracketed. Roots found on the
% extension are discarded below (they are not equilibria).
fe = nan(size(s_grid));     % W_S - W_R along the (extended) FOC path
slack = nan(size(s_grid));  % (1-s) - iota along the (extended) FOC path
foc_cap = nan(size(s_grid));% FOC residual with the cap binding
for i = 1:n_grid
    st = extended_path(s_grid(i), p, theta_bar);
    if st.ok
        fe(i) = st.free_entry_residual;
        slack(i) = (1 - s_grid(i)) - st.iota;
    end
    sc = bgp_state(s_grid(i), theta_bar, p);
    if sc.ok
        foc_cap(i) = sc.foc_residual;
    end
end

eq = struct([]);

for i = 1:(n_grid - 1)
    a = s_grid(i);
    b = s_grid(i + 1);

    % Interior: W_S = W_R with iota inside the pool.
    if bracketed(fe, i)
        s_r = fzero(@(x) path_value(x, p, theta_bar, 'fe'), [a, b], opts);
        st = interior_path(s_r, p);
        if st.ok && st.pool_feasible && abs(st.free_entry_residual) < 1e-8
            eq = add_eq(eq, st, 'interior');
        end
    end

    % Pool corner: iota reaches 1-s with W_S >= W_R.
    if bracketed(slack, i)
        s_r = fzero(@(x) path_value(x, p, theta_bar, 'slack'), [a, b], opts);
        st = interior_path(s_r, p);
        if st.ok && abs((1 - s_r) - st.iota) < 1e-8 ...
                && st.free_entry_residual >= -1e-10 && st.iota >= -1e-8
            eq = add_eq(eq, st, 'pool_corner');
        end
    end

    % Cap binding: FOC pins s on its own.
    if bracketed(foc_cap, i)
        s_r = fzero(@(x) cap_foc(x, p, theta_bar), [a, b], opts);
        sc = bgp_state(s_r, theta_bar, p);
        if ~sc.ok
            continue;
        end
        % W_S - W_R is affine in pi when q = 1 (r_tilde, W_U do not depend
        % on theta), so free entry gives pi in closed form.
        pi_fe = (sc.W_R - (1 - p.chi_tilde) - sc.beta_s * sc.W_R) ...
            / (sc.beta_s * (sc.W_U - sc.W_R));
        if pi_fe > 0 && pi_fe <= theta_bar
            st = bgp_state(s_r, pi_fe, p);
            if st.ok && st.pool_feasible
                eq = add_eq(eq, st, 'rationing');
            end
        end
        % Pool corner under the cap: u = lambda_d*s + (1-s), pi = theta = M/u.
        theta_c = sc.M / (sc.M + (1 - s_r));
        if theta_c <= theta_bar
            st = bgp_state(s_r, theta_c, p);
            if st.ok && st.free_entry_residual >= -1e-10
                eq = add_eq(eq, st, 'rationing_pool');
            end
        end
    end
end

if ~isempty(eq)
    [~, order] = sort([eq.s]);
    eq = eq(order);
    keep = [true, abs(diff([eq.s])) > 1e-8];
    eq = eq(keep);
end
end

function st = interior_path(s, p)
[theta, found] = ce_interior_theta(s, p);
if ~found
    st = struct('ok', false);
    return;
end
st = bgp_state(s, theta, p);
end

function st = extended_path(s, p, theta_bar)
st = interior_path(s, p);
if ~st.ok
    st = bgp_state(s, theta_bar, p);
end
end

function v = path_value(s, p, theta_bar, what)
st = extended_path(s, p, theta_bar);
if ~st.ok
    v = NaN;
    return;
end
switch what
    case 'fe'
        v = st.free_entry_residual;
    case 'slack'
        v = (1 - s) - st.iota;
end
end

function v = cap_foc(s, p, theta_bar)
sc = bgp_state(s, theta_bar, p);
if sc.ok
    v = sc.foc_residual;
else
    v = NaN;
end
end

function tf = bracketed(v, i)
tf = isfinite(v(i)) && isfinite(v(i + 1)) && v(i) * v(i + 1) <= 0 ...
    && ~(v(i) == 0 && v(i + 1) == 0);
end

function eq = add_eq(eq, st, regime)
st.regime = regime;
if isempty(eq)
    eq = st;
else
    eq(end + 1) = orderfields(st, eq(1));
end
end
