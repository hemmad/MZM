%% recreate_abraham_fig5.m
% Recreates Figure 5 from Abraham et al. (2016):
% "Optimization of Silicon MZM Fabrication Parameters for High Speed Short
% Reach Interconnects at 1310 nm", Appl. Sci. 2016, 6, 395.
%
% Figure 5: MZM electrical modulation bandwidth vs. electrode length.
% Uses a transmission line equivalent circuit model for a traveling-wave
% electrode driving a carrier depletion silicon MZM.
%
% Author: [Your Name]
% Date: 2025

clear; clc; close all;

%% ========================================================================
%  PHYSICAL PARAMETERS (from Abraham et al. 2016)
% =========================================================================
% Coplanar waveguide (CPW) geometry:
%   - Ground width:       200 µm
%   - Signal width:       10 µm
%   - Gap (signal-ground): 22.5 µm
%   - Substrate height:   800 µm
%   - BOX (buried oxide): 2 µm
%   - Rib (waveguide):    300 nm
%   - Metal thickness:    1.3 µm
%   - Doping (p and n):   2.5e17 cm^-3
%   - Bias voltage:       -2.4 V (reverse bias)

% --- Constants ---
c0 = 299792458;           % Speed of light [m/s]
eps_0 = 8.854e-12;        % Vacuum permittivity [F/m]
mu_0 = 4*pi*1e-7;         % Vacuum permeability [H/m]

% --- Electrode lengths to simulate ---
L_mm = linspace(0.5, 6, 50);   % Electrode length [mm]
L_m = L_mm * 1e-3;             % Convert to [m]

% --- Transmission line model parameters ---
% These are representative values for a silicon photonic MZM CPW electrode.
% In Abraham et al., frequency-dependent R_metal and L_metal are used (skin effect).

% Junction capacitance per unit length (depends on doping, bias, waveguide geometry)
% Typical values: 0.2-0.5 pF/mm for depletion-mode Si MZM at -2V bias
C_junction_per_mm = 0.35;     % [pF/mm] - PN junction capacitance
C_junction_per_m = C_junction_per_mm * 1e-9;  % [F/m]

% Access resistance per unit length (doped silicon regions)
R_access_per_mm = 5;          % [Ohm·mm] - total access resistance × length
% This gives R_access = R_access_per_mm / L_mm for the total device

% Metal resistance (DC + skin effect)
R_metal_dc_per_mm = 0.5;      % [Ohm/mm] DC resistance
R_skin_factor = 0.15;         % Skin effect coefficient [Ohm/mm/sqrt(GHz)]

% Metal inductance per unit length
L_metal_per_mm = 0.4;         % [nH/mm]
L_metal_per_m = L_metal_per_mm * 1e-6;  % [H/m]

% Parasitic capacitances (substrate, BOX, metal overlap)
C_parasitic_per_mm = 0.08;    % [pF/mm]
C_parasitic_per_m = C_parasitic_per_mm * 1e-9;  % [F/m]

% Total capacitance per unit length
C_total_per_m = C_junction_per_m + C_parasitic_per_m;

% Characteristic impedance target
Z0_target = 50;               % [Ohm]

% Effective microwave refractive index (from C and L per unit length)
n_rf = 3.4;                   % Typical for silicon CPW

%% ========================================================================
%  BANDWIDTH CALCULATION MODEL
% =========================================================================
% The 3-dB electrical bandwidth is limited by:
%   1. RC time constant (lumped model, dominant for short electrodes)
%   2. Microwave attenuation (dominant for long electrodes)
%   3. Impedance mismatch
%
% For a traveling-wave MZM, Abraham et al. use a lossy dispersive transmission
% line (LDTL) model cascaded to represent the full electrode length.

% --- Frequency sweep for S21 calculation ---
f_vec = linspace(0.1e9, 80e9, 1000);  % 0.1 - 80 GHz

% --- Storage for 3-dB bandwidth results ---
BW_3dB_GHz = zeros(size(L_m));

for idx = 1:length(L_m)
    L = L_m(idx);
    L_mm_val = L_mm(idx);
    
    % --- Frequency-dependent transmission line parameters ---
    % R_metal(f) = R_dc + R_skin * sqrt(f)  (skin effect)
    R_metal_f = R_metal_dc_per_mm * L_mm_val + ...
                R_skin_factor * L_mm_val * sqrt(f_vec / 1e9);  % [Ohm]
    
    % L_metal (approximately constant, slight frequency dependence ignored)
    L_metal = L_metal_per_m * L;  % [H]
    
    % Total capacitance
    C_total = C_total_per_m * L;  % [F]
    
    % Access resistance (scales inversely with length for parallel segments)
    R_access = R_access_per_mm / L_mm_val;  % [Ohm]
    
    % --- Simplified S21 model ---
    % For the electrode bandwidth, we model the RF loss and RC loading.
    % 
    % The electrode can be approximated as a lossy transmission line.
    % Attenuation constant: alpha(f) = alpha_c * sqrt(f) + alpha_d * f
    %   - alpha_c: conductor loss (skin effect)
    %   - alpha_d: dielectric loss (usually small for Si substrate)
    
    % Conductor loss coefficient [Np/m/sqrt(Hz)]
    alpha_c = R_skin_factor * 1e3 / (2 * Z0_target) * sqrt(1e-9);  % Convert units
    
    % Propagation constant (simplified)
    gamma_f = alpha_c * sqrt(f_vec) + 1j * 2 * pi * f_vec * n_rf / c0;
    
    % Transmission line S21 (simplified, matched load)
    % |S21|^2 = exp(-2 * Re(gamma) * L)
    S21_TL = exp(-real(gamma_f) * L);
    
    % RC loading at input (junction capacitance with access resistance)
    % This creates a low-pass filter effect
    omega = 2 * pi * f_vec;
    Z_junction = R_access + 1 ./ (1j * omega * C_junction_per_m * L + 1e-20);
    
    % Input impedance looking into the loaded transmission line
    % For simplicity, combine TL loss with RC loading
    H_RC = 1 ./ (1 + 1j * omega * R_access * C_junction_per_m * L);
    
    % Combined response
    S21_total = abs(S21_TL .* H_RC);
    S21_dB = 20 * log10(S21_total + 1e-20);
    
    % Normalize to DC
    S21_dB_norm = S21_dB - S21_dB(1);
    
    % Find 3-dB bandwidth
    idx_3dB = find(S21_dB_norm <= -3, 1, 'first');
    if isempty(idx_3dB)
        BW_3dB_GHz(idx) = f_vec(end) / 1e9;
    else
        % Linear interpolation for better accuracy
        if idx_3dB > 1
            f1 = f_vec(idx_3dB - 1);
            f2 = f_vec(idx_3dB);
            s1 = S21_dB_norm(idx_3dB - 1);
            s2 = S21_dB_norm(idx_3dB);
            BW_3dB_GHz(idx) = (f1 + (f2 - f1) * (-3 - s1) / (s2 - s1)) / 1e9;
        else
            BW_3dB_GHz(idx) = f_vec(idx_3dB) / 1e9;
        end
    end
end

%% ========================================================================
%  POLYNOMIAL FIT (as in Abraham et al.)
% =========================================================================
% Fit a polynomial to the bandwidth vs. length data
% BW = p(1)*L^n + p(2)*L^(n-1) + ... (where L is in mm)

poly_order = 4;
p_fit = polyfit(L_mm, BW_3dB_GHz, poly_order);
BW_fit = polyval(p_fit, L_mm);

% Display polynomial coefficients
fprintf('Polynomial fit coefficients (highest power first):\n');
fprintf('  BW(GHz) = ');
for k = 1:length(p_fit)
    power = poly_order - k + 1;
    if k == 1
        fprintf('%.4e * L^%d', p_fit(k), power);
    elseif p_fit(k) >= 0
        fprintf(' + %.4e * L^%d', p_fit(k), power);
    else
        fprintf(' - %.4e * L^%d', abs(p_fit(k)), power);
    end
end
fprintf('\n  (L in mm)\n\n');

%% ========================================================================
%  APPROXIMATE DATA POINTS FROM ABRAHAM ET AL. FIGURE 5
% =========================================================================
% Extracted from the figure for comparison (visual estimation)
L_abraham_mm = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0];
BW_abraham_GHz = [78, 52, 38, 30, 24, 20, 17, 15, 13, 12, 11, 10];

%% ========================================================================
%  PLOTTING - RECREATE FIGURE 5
% =========================================================================
figure('Position', [100, 100, 700, 500], 'Color', 'w');

% Plot simulation results (symbols) and polynomial fit (line)
plot(L_mm, BW_3dB_GHz, 'ko', 'MarkerSize', 6, 'MarkerFaceColor', 'w', ...
     'DisplayName', 'Simulation Results');
hold on;
plot(L_mm, BW_fit, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Polynomial Fit');

% Plot Abraham et al. reference data (for comparison)
plot(L_abraham_mm, BW_abraham_GHz, 'r^', 'MarkerSize', 8, ...
     'MarkerFaceColor', 'r', 'DisplayName', 'Abraham et al. (2016)');

% Formatting
xlabel('Electrode Length $l_{\mathrm{MZM}}$ (mm)', 'Interpreter', 'latex', 'FontSize', 12);
ylabel('MZM Electrode S21 3dB BW (GHz)', 'Interpreter', 'latex', 'FontSize', 12);
title('MZM Electrical Modulation Bandwidth vs. Electrode Length', 'FontSize', 14);
legend('Location', 'northeast', 'FontSize', 10);
grid on;
xlim([0, 6.5]);
ylim([0, 80]);
set(gca, 'FontSize', 11, 'LineWidth', 1);

% Add annotation
text(3.5, 65, sprintf('Bias: -2.4 V\nDoping: 2.5×10^{17} cm^{-3}'), ...
     'FontSize', 10, 'BackgroundColor', 'w', 'EdgeColor', 'k');

hold off;

%% ========================================================================
%  SAVE FIGURE
% =========================================================================
% Uncomment to save
% print('abraham_fig5_recreation', '-dpng', '-r300');
% savefig('abraham_fig5_recreation.fig');

%% ========================================================================
%  ADDITIONAL: CALCULATE BANDWIDTH USING YOUR MZM E/O RESPONSE FUNCTION
% =========================================================================
% This section uses the calculate_mzm_eo_response function from your codebase
% to compute the E/O bandwidth for comparison.

fprintf('=== E/O Bandwidth Calculation using MZM Model ===\n\n');

% Sampling parameters
Fs = 200e9;                  % Sampling frequency [Hz]
N_samples = 2^14;            % Number of samples
f_axis_fft = (0:N_samples-1) * Fs / N_samples;
f_axis_fft(f_axis_fft > Fs/2) = f_axis_fft(f_axis_fft > Fs/2) - Fs;

% MZM parameters structure (matching your define_mzm_params.m)
mzm_params_base = struct();
mzm_params_base.c = c0;
mzm_params_base.n_opt = 2.2;          % Optical group index (Si waveguide)
mzm_params_base.n_rf = 3.4;           % RF effective index (CPW on Si)
mzm_params_base.rf_loss_db_per_cm_at_ghz = 1.5;  % RF loss [dB/cm at ref freq]
mzm_params_base.rf_loss_ref_freq = 40e9;         % Reference frequency [Hz]

% Calculate E/O bandwidth for different lengths
L_test_mm = [1, 2, 3, 4, 5];
BW_EO_GHz = zeros(size(L_test_mm));

figure('Position', [150, 150, 800, 400], 'Color', 'w');

for k = 1:length(L_test_mm)
    mzm_params = mzm_params_base;
    mzm_params.L_active = L_test_mm(k) * 1e-3;  % [m]
    
    % Calculate E/O response using your function
    H_eo = calculate_mzm_eo_response(f_axis_fft, mzm_params);
    
    % Get positive frequency response
    f_pos = f_axis_fft(f_axis_fft >= 0);
    H_pos = H_eo(f_axis_fft >= 0);
    
    % Convert to dB
    H_dB = 20 * log10(abs(H_pos) + 1e-20);
    H_dB_norm = H_dB - H_dB(1);
    
    % Find 3-dB E/O bandwidth
    idx_3dB = find(H_dB_norm <= -3, 1, 'first');
    if ~isempty(idx_3dB) && idx_3dB > 1
        f1 = f_pos(idx_3dB - 1);
        f2 = f_pos(idx_3dB);
        s1 = H_dB_norm(idx_3dB - 1);
        s2 = H_dB_norm(idx_3dB);
        BW_EO_GHz(k) = (f1 + (f2 - f1) * (-3 - s1) / (s2 - s1)) / 1e9;
    else
        BW_EO_GHz(k) = f_pos(end) / 1e9;
    end
    
    % Plot frequency response
    subplot(1, 2, 1);
    plot(f_pos/1e9, H_dB_norm, 'LineWidth', 1.5, ...
         'DisplayName', sprintf('L = %d mm', L_test_mm(k)));
    hold on;
    
    fprintf('  L = %d mm: E/O 3-dB BW = %.1f GHz\n', L_test_mm(k), BW_EO_GHz(k));
end

subplot(1, 2, 1);
yline(-3, 'k--', 'LineWidth', 1, 'DisplayName', '-3 dB');
xlabel('Frequency (GHz)', 'FontSize', 11);
ylabel('Normalized E/O Response (dB)', 'FontSize', 11);
title('MZM E/O Frequency Response', 'FontSize', 12);
legend('Location', 'southwest', 'FontSize', 9);
grid on;
xlim([0, 60]);
ylim([-15, 1]);
hold off;

subplot(1, 2, 2);
plot(L_test_mm, BW_EO_GHz, 'bs-', 'MarkerSize', 8, 'MarkerFaceColor', 'b', ...
     'LineWidth', 1.5, 'DisplayName', 'E/O Model');
hold on;
plot(L_abraham_mm, BW_abraham_GHz, 'r^', 'MarkerSize', 8, ...
     'MarkerFaceColor', 'r', 'DisplayName', 'Abraham et al.');
xlabel('Electrode Length (mm)', 'FontSize', 11);
ylabel('3-dB Bandwidth (GHz)', 'FontSize', 11);
title('Bandwidth vs. Length Comparison', 'FontSize', 12);
legend('Location', 'northeast', 'FontSize', 10);
grid on;
xlim([0, 6]);
ylim([0, 80]);
hold off;

sgtitle('MZM E/O Response Analysis', 'FontSize', 14);

%% ========================================================================
%  LOCAL FUNCTION: E/O RESPONSE CALCULATION
% =========================================================================
function H_eo = calculate_mzm_eo_response_local(f_axis, mzm_params)
    % Calculates the MZM Electro-Optic (E/O) frequency response.
    % Models velocity mismatch and RF attenuation effects.
    
    L = mzm_params.L_active;
    c = mzm_params.c;
    
    % RF attenuation: alpha(f) = alpha_ref * sqrt(|f|/f_ref)
    loss_db_per_m_ref = mzm_params.rf_loss_db_per_cm_at_ghz * 100;
    alpha_np_per_m_ref = loss_db_per_m_ref / (20 * log10(exp(1)));
    
    alpha_rf_f = zeros(size(f_axis));
    nz = f_axis ~= 0;
    alpha_rf_f(nz) = alpha_np_per_m_ref * sqrt(abs(f_axis(nz)) / mzm_params.rf_loss_ref_freq);
    
    % Velocity mismatch: delta_beta(f) = 2*pi*f*(n_rf - n_opt)/c
    delta_beta_f = 2 * pi * f_axis * (mzm_params.n_rf - mzm_params.n_opt) / c;
    
    % Complex propagation mismatch
    delta_gamma = alpha_rf_f + 1j * delta_beta_f;
    
    % E/O transfer function: H(f) = (1 - exp(-delta_gamma*L)) / (delta_gamma*L)
    term = delta_gamma * L;
    H_eo = ones(size(f_axis));
    idx = abs(term) > 1e-12;
    H_eo(idx) = (1 - exp(-term(idx))) ./ term(idx);
end