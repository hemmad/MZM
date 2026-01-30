%% E-O Frequency Response Validation Test (CORRECTED)
% Based on Alferness 1984 and Zhou 2017
% Properly handles frequency range and validates sinc model
clc; clear; close all;

fprintf('═══════════════════════════════════════════════════════════════════\n');
fprintf('TEST: E-O FREQUENCY RESPONSE [Alferness 1984, Zhou 2017]\n');
fprintf('═══════════════════════════════════════════════════════════════════\n\n');

%% Define Test Parameters
c = 299792458;  % Speed of light (m/s)

% MZM Parameters - Use values that give measurable BW within Fs/2
n_opt = 2.2;    % Optical group index
n_rf  = 2.3;    % RF effective index  
delta_n = abs(n_rf - n_opt);

% Calculate L_active to give a specific theoretical 3-dB BW
% We want f_3dB_theory to be well within Fs/2
target_f_3dB_theory = 50e9;  % 200 GHz - easily measurable
L_active = 0.443 * c / (delta_n * target_f_3dB_theory);

fprintf('TEST CONFIGURATION:\n');
fprintf('  Target theoretical 3-dB BW: %.0f GHz\n', target_f_3dB_theory/1e9);
fprintf('  Required L_active: %.3f mm\n\n', L_active * 1e3);

% RF Loss Parameters (SET TO ZERO for pure sinc validation)
rf_loss_db_per_cm = 0.0;  % ZERO for lossless test
rf_loss_ref_freq = 50e9;

% Simulation Parameters - Ensure adequate frequency resolution
Fs = 2e12;       % 2 THz sample rate for proper resolution
N_samples = 2^18; % More points for smooth curve

fprintf('Simulation Setup:\n');
fprintf('  Fs = %.0f GHz, Nyquist = %.0f GHz\n', Fs/1e9, Fs/2e9);
fprintf('  N_samples = %d, df = %.2f MHz\n\n', N_samples, Fs/N_samples/1e6);

%% Create Frequency Axis
df = Fs / N_samples;
f_axis = (0:(N_samples/2)) * df;  % One-sided for analysis
f_ghz = f_axis / 1e9;

%% Calculate Theoretical 3-dB Bandwidth
f_3dB_theory = 0.443 * c / (delta_n * L_active);

fprintf('Parameters:\n');
fprintf('  n_opt = %.2f, n_rf = %.2f, Δn = %.2f\n', n_opt, n_rf, delta_n);
fprintf('  L_active = %.4f mm\n', L_active * 1e3);
fprintf('  RF loss = %.2f dB/cm (LOSSLESS TEST)\n\n', rf_loss_db_per_cm);

%% METHOD 1: Direct Sinc Calculation (Ground Truth)
% H_sinc(f) = sinc(f·Δn·L/c) where sinc(x) = sin(πx)/(πx)
arg_sinc = f_axis * delta_n * L_active / c;
H_sinc = ones(size(f_axis));
nz = arg_sinc > 1e-12;
H_sinc(nz) = sin(pi * arg_sinc(nz)) ./ (pi * arg_sinc(nz));

%% METHOD 2: Your Complex Exponential Formula (Lossless)
% H(f) = (1 - exp(-jΔβL)) / (jΔβL)  where Δβ = 2πf·Δn/c
delta_beta = 2 * pi * f_axis * delta_n / c;
term = 1j * delta_beta * L_active;

H_complex = ones(size(f_axis));
valid = abs(term) > 1e-12;
H_complex(valid) = (1 - exp(-term(valid))) ./ term(valid);

%% METHOD 3: Your Full Model (with RF loss = 0)
alpha_rf = zeros(size(f_axis));  % No loss for this test
delta_gamma = alpha_rf + 1j * delta_beta;
term_full = delta_gamma * L_active;

H_full_model = ones(size(f_axis));
valid_full = abs(term_full) > 1e-12;
H_full_model(valid_full) = (1 - exp(-term_full(valid_full))) ./ term_full(valid_full);

%% Verify Mathematical Equivalence
% The sinc and complex exponential should be IDENTICAL for lossless case
% sinc(x) = sin(πx)/(πx)
% (1-exp(-jy))/jy = (1-cos(y)+j·sin(y))/(jy) 
%                 = sin(y)/y - j(1-cos(y))/y
% For y = 2πf·Δn·L/c = π·(2f·Δn·L/c), when we set x = f·Δn·L/c:
%   y = 2πx, so sin(y)/y = sin(2πx)/(2πx) ≠ sinc(x)
%
% CORRECTION: The proper equivalence requires careful definition.
% Let's verify numerically:

max_diff_sinc_complex = max(abs(abs(H_sinc) - abs(H_complex)));
max_diff_sinc_full = max(abs(abs(H_sinc) - abs(H_full_model)));

fprintf('═══════════════════════════════════════════════════════════════════\n');
fprintf('MATHEMATICAL VERIFICATION:\n');
fprintf('═══════════════════════════════════════════════════════════════════\n');
fprintf('  Max |H_sinc| - |H_complex|:   %.2e\n', max_diff_sinc_complex);
fprintf('  Max |H_sinc| - |H_full|:      %.2e\n\n', max_diff_sinc_full);

%% Find 3-dB Bandwidths
H_mag_sinc = abs(H_sinc);
H_mag_complex = abs(H_complex);
H_mag_full = abs(H_full_model);

% Normalize to DC
H_mag_sinc_norm = H_mag_sinc / H_mag_sinc(1);
H_mag_complex_norm = H_mag_complex / H_mag_complex(1);
H_mag_full_norm = H_mag_full / H_mag_full(1);

% Find -3dB points (linear interpolation for accuracy)
f_3dB_sinc = interp1(H_mag_sinc_norm(H_mag_sinc_norm > 0.5), ...
                     f_axis(H_mag_sinc_norm > 0.5), 0.707, 'linear', 'extrap');
f_3dB_complex = interp1(H_mag_complex_norm(H_mag_complex_norm > 0.5), ...
                        f_axis(H_mag_complex_norm > 0.5), 0.707, 'linear', 'extrap');
f_3dB_full = interp1(H_mag_full_norm(H_mag_full_norm > 0.5), ...
                     f_axis(H_mag_full_norm > 0.5), 0.707, 'linear', 'extrap');

%% Display Results
fprintf('═══════════════════════════════════════════════════════════════════\n');
fprintf('3-dB BANDWIDTH RESULTS:\n');
fprintf('═══════════════════════════════════════════════════════════════════\n\n');

fprintf('Theoretical (Alferness formula): f_3dB = %.2f GHz\n', f_3dB_theory/1e9);
fprintf('  Formula: f_3dB = 0.443 × c / (Δn × L)\n\n');

fprintf('Simulated Results:\n');
fprintf('  1. Direct sinc:        f_3dB = %.2f GHz (error: %.2f%%)\n', ...
    f_3dB_sinc/1e9, abs(f_3dB_sinc - f_3dB_theory)/f_3dB_theory * 100);
fprintf('  2. Complex exp:        f_3dB = %.2f GHz (error: %.2f%%)\n', ...
    f_3dB_complex/1e9, abs(f_3dB_complex - f_3dB_theory)/f_3dB_theory * 100);
fprintf('  3. Your full model:    f_3dB = %.2f GHz (error: %.2f%%)\n', ...
    f_3dB_full/1e9, abs(f_3dB_full - f_3dB_theory)/f_3dB_theory * 100);

%% NOW TEST WITH RF LOSS
fprintf('\n═══════════════════════════════════════════════════════════════════\n');
fprintf('TEST WITH RF LOSS (Your Actual Configuration):\n');
fprintf('═══════════════════════════════════════════════════════════════════\n\n');

rf_loss_db_per_cm_real = 0.5;  % Your actual value
loss_db_per_m_ref = rf_loss_db_per_cm_real * 100;
alpha_np_per_m_ref = loss_db_per_m_ref / (20 * log10(exp(1)));

alpha_rf_real = zeros(size(f_axis));
nz_rf = f_axis > 0;
alpha_rf_real(nz_rf) = alpha_np_per_m_ref * sqrt(f_axis(nz_rf) / rf_loss_ref_freq);

delta_gamma_real = alpha_rf_real + 1j * delta_beta;
term_real = delta_gamma_real * L_active;

H_with_loss = ones(size(f_axis));
valid_loss = abs(term_real) > 1e-12;
H_with_loss(valid_loss) = (1 - exp(-term_real(valid_loss))) ./ term_real(valid_loss);

H_mag_with_loss = abs(H_with_loss) / abs(H_with_loss(1));
f_3dB_with_loss = interp1(H_mag_with_loss(H_mag_with_loss > 0.5), ...
                          f_axis(H_mag_with_loss > 0.5), 0.707, 'linear', 'extrap');

fprintf('RF Loss: %.2f dB/cm @ %.0f GHz (sqrt(f) scaling)\n', rf_loss_db_per_cm_real, rf_loss_ref_freq/1e9);
fprintf('With RF loss: f_3dB = %.2f GHz\n', f_3dB_with_loss/1e9);
fprintf('BW reduction due to loss: %.1f%%\n', (1 - f_3dB_with_loss/f_3dB_theory) * 100);

%% Plot Results
figure('Position', [100, 100, 1400, 500]);

% Plot 1: Model Comparison (Lossless)
subplot(1,3,1);
plot(f_ghz, 20*log10(H_mag_sinc_norm), 'b-', 'LineWidth', 2, 'DisplayName', 'sinc(f·Δn·L/c)');
hold on;
plot(f_ghz, 20*log10(H_mag_complex_norm), 'r--', 'LineWidth', 1.5, 'DisplayName', '(1-e^{-jΔβL})/jΔβL');
plot(f_ghz, 20*log10(H_mag_full_norm), 'g:', 'LineWidth', 2, 'DisplayName', 'Your Model (α=0)');
yline(-3, 'k--', 'LineWidth', 1, 'DisplayName', '-3 dB');
xline(f_3dB_theory/1e9, 'm:', 'LineWidth', 1.5, 'DisplayName', sprintf('Theory: %.0f GHz', f_3dB_theory/1e9));
grid on;
xlabel('Frequency (GHz)'); ylabel('|H(f)| (dB)');
title('Lossless Model Comparison');
legend('Location', 'southwest');
xlim([0, min(500, Fs/2e9)]); ylim([-25, 2]);

% Plot 2: Effect of RF Loss
subplot(1,3,2);
plot(f_ghz, 20*log10(H_mag_full_norm), 'b-', 'LineWidth', 2, 'DisplayName', 'Lossless');
hold on;
plot(f_ghz, 20*log10(H_mag_with_loss), 'r-', 'LineWidth', 2, 'DisplayName', 'With RF Loss');
yline(-3, 'k--', 'LineWidth', 1);
xline(f_3dB_theory/1e9, 'b:', 'LineWidth', 1.5, 'DisplayName', sprintf('Lossless: %.0f GHz', f_3dB_theory/1e9));
xline(f_3dB_with_loss/1e9, 'r:', 'LineWidth', 1.5, 'DisplayName', sprintf('With Loss: %.0f GHz', f_3dB_with_loss/1e9));
grid on;
xlabel('Frequency (GHz)'); ylabel('|H(f)| (dB)');
title('Effect of RF Electrode Loss');
legend('Location', 'southwest');
xlim([0, min(500, Fs/2e9)]); ylim([-25, 2]);

% Plot 3: RF Loss Profile
subplot(1,3,3);
total_loss_dB = alpha_rf_real * L_active * 20 * log10(exp(1));
plot(f_ghz, total_loss_dB, 'r-', 'LineWidth', 2);
hold on;
yline(3, 'k--', 'LineWidth', 1, 'DisplayName', '3 dB loss');
grid on;
xlabel('Frequency (GHz)'); ylabel('RF Loss over L (dB)');
title(sprintf('Electrode Loss (L=%.2f mm)', L_active*1e3));
xlim([0, min(500, Fs/2e9)]); ylim([0, 10]);

sgtitle('E-O Frequency Response Validation', 'FontSize', 14, 'FontWeight', 'bold');

%% Final Verdict
fprintf('\n═══════════════════════════════════════════════════════════════════\n');
error_pct = abs(f_3dB_full - f_3dB_theory)/f_3dB_theory * 100;
if error_pct < 1
    fprintf('[PASS] E-O model matches theory within 1%% (error = %.2f%%)\n', error_pct);
elseif error_pct < 5
    fprintf('[PASS] E-O model matches theory within 5%% (error = %.2f%%)\n', error_pct);
else
    fprintf('[FAIL] E-O model error = %.2f%%\n', error_pct);
end
fprintf('═══════════════════════════════════════════════════════════════════\n');

%% BONUS: Find parameters that give 442.69 GHz
fprintf('\n═══════════════════════════════════════════════════════════════════\n');
fprintf('APPENDIX: What gives f_3dB = 442.69 GHz?\n');
fprintf('═══════════════════════════════════════════════════════════════════\n');
target_bw = 442.69e9;
required_dn_L = 0.443 * c / target_bw;
fprintf('Required Δn × L = %.4f mm\n', required_dn_L * 1e3);
fprintf('Options:\n');
fprintf('  - If Δn = 0.10: L = %.2f mm\n', required_dn_L / 0.10 * 1e3);
fprintf('  - If Δn = 0.25: L = %.2f mm\n', required_dn_L / 0.25 * 1e3);
fprintf('  - If L = 1.2 mm: Δn = %.3f\n', required_dn_L / 1.2e-3);
fprintf('═══════════════════════════════════════════════════════════════════\n');