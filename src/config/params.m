function cfg = params()
%PARAMS Shared calibration and runtime settings for the housing-search model.
%   MATLAB-side source of truth for all calibration values, steady-state guesses,
%   and output paths. Externally set parameters correspond to Chapter 4 (Calibration),
%   Table 4.1 (tab:params_cal). Internally calibrated parameters (z0, mu_bar,
%   kappa_I_bar) are recovered from the BGP targets in Table 4.2 (tab:params_targets)
%   via calibrate_bgp_targets. Shock AR(1) persistence (rho = 0.80) is set here
%   alongside calibration because it is not part of the BGP inversion.
%   Generated Dynare include files live under src/generated/.
%
%   Inputs:  none (no arguments; all values are literals set inside this file).
%   Outputs: cfg — struct consumed by every other script in this package
%            (calibration, runtime paths, Dynare staging).
%   Paper exhibit: none directly; feeds every exhibit in the package.

config_dir = fileparts(mfilename('fullpath'));
src_dir = fileparts(config_dir);
root_dir = fileparts(src_dir);
outputs_dir = fullfile(root_dir, 'outputs');
interim_dir = fullfile(root_dir, 'interim');
generated_dir = fullfile(src_dir, 'generated');

calibrated = calibrate_bgp_targets();

cfg.targets = calibrated.targets;
cfg.calibration = calibrated.calibration;
cfg.bgp = calibrated.bgp;
cfg.calibration_diagnostics = calibrated.diagnostics;
cfg.initval = calibrated.initval;

cfg.runtime = struct( ...
    'root_dir', root_dir, ...
    'src_dir', src_dir, ...
    'config_dir', config_dir, ...
    'generated_dir', generated_dir, ...
    'dynare_dir', fullfile(src_dir, 'dynare'), ...
    'interim_dir', interim_dir, ...
    'outputs_dir', outputs_dir, ...
    'irf_horizon', 40, ...
    'irf_dir', fullfile(outputs_dir, 'irfs'), ...
    'welfare_dir', fullfile(outputs_dir, 'welfare'), ...
    'calibration_dir', fullfile(outputs_dir, 'calibration'));

cfg.calibration.rho_mu = 0.80;
cfg.calibration.rho_kI = 0.80;
cfg.calibration.rho_gV = 0.80;

cfg.initval.log_mu = 0.0;
cfg.initval.log_kI = 0.0;
cfg.initval.log_gV = 0.0;
end
