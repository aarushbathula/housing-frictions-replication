function [theta, found_root] = ce_interior_theta(s, p)
%CE_INTERIOR_THETA Uncapped tightness solving the investment FOC at urban share s.
%   Solves kappa_I_bar*I - beta_s*J_V = 0 over theta in (theta_bar, 20], the
%   region where the matching cap does not bind (q < 1). Returns the
%   lowest-theta root on a 300-point log grid, refined with fzero.
%
%   v1 scanned a 200-point linear grid on [0.01, 8] and discarded points with
%   q >= 1. Near the cap the grid point below the root was discarded, so the
%   bracket was lost and roots with q close to 1 went unreported. Starting
%   the grid at theta_bar fixes that.
%
%   For theta <= theta_bar the cap binds and the FOC no longer depends on
%   theta; that case is handled by locate_ce_equilibria.
%
%   Inputs:  s — urban share. p — parameter struct.
%   Outputs: theta — root (NaN if none); found_root — logical.
%   Paper exhibit: none directly; used by solve_bgp_for_s and locate_ce_equilibria.

theta = NaN;
found_root = false;

theta_lo = matching_cap_threshold(p) * (1 + 1e-9);
grid = exp(linspace(log(theta_lo), log(20), 300));
values = nan(size(grid));
for i = 1:numel(grid)
    values(i) = foc_at(grid(i), s, p);
end

opts = optimset('TolX', 1e-12, 'Display', 'off');
for i = 1:(numel(grid) - 1)
    f1 = values(i);
    f2 = values(i + 1);
    if ~isfinite(f1) || ~isfinite(f2)
        continue;
    end
    if f1 == 0
        theta = grid(i);
        found_root = true;
        return;
    end
    if f1 * f2 < 0
        theta = fzero(@(x) foc_at(x, s, p), [grid(i), grid(i + 1)], opts);
        found_root = isfinite(theta);
        return;
    end
end
end

function r = foc_at(theta, s, p)
st = bgp_state(s, theta, p);
if st.ok
    r = st.foc_residual;
else
    r = NaN;
end
end
