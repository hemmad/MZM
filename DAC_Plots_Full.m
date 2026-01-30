%% DAC Model Validation Plots
% Reproduces key figures from Varughese et al. 2018:
% "Frequency Dependent ENoB Requirements for M-QAM Optical Links"
%
% This script generates validation plots comparing theoretical ENOB
% with the implemented DAC model.
%
% Author: Validated against Varughese et al. 2018
% =========================================================================

clear; close all; clc;

%% ========================================================================
%  FIGURE 1: ENOB vs Frequency for Different Jitter Values
%  (Similar to Fig. 6 in the paper)
% =========================================================================

fprintf('Generating Figure 1: ENOB vs Frequency (Theory vs Model)...\n');

% Parameters matching paper's Fig. 6
Fs = 92e9;                      % 92 GS/s (as in paper)
ENOB_DC = 6.5;                  % DC ENOB = 6.5 bits
BW = 22e9;                      % 22 GHz bandwidth
jitter_values = [1e-15, 400e-15, 800e-15];  % 1fs, 400fs, 800fs
jitter_labels = {'1 fs', '400 fs', '800 fs'};
colors = {'b', 'r', 'g'};

% Frequency axis
f = linspace(0.1e9, 25e9, 500);  % 0.1 to 25 GHz

figure('Name', 'ENOB vs Frequency', 'Position', [100 100 900 600]);

hold on;
for i = 1:length(jitter_values)
    sigma_tj = jitter_values(i);
    
    % ---- Theoretical ENOB (Equation 3 from paper) ----
    % ENOB(f) = ENOB_DC - 0.5*log2(1 + (2*pi*f*sigma_tj)^2 * 2^(2*ENOB_DC))
    jitter_term = (2*pi*f*sigma_tj).^2 * 2^(2*ENOB_DC);
    ENOB_theory = ENOB_DC - 0.5 * log2(1 + jitter_term);
    
    % Apply bandwidth effect (simple model: ENOB drops where filter attenuates)
    H_f = exp(-log(sqrt(2)) * (f/BW).^(2*10));  % 10th order Gaussian
    % Bandwidth reduces signal but also filters noise - net effect on ENOB
    % For simplicity, we show the jitter-limited ENOB
    
    % Plot theoretical
    plot(f/1e9, ENOB_theory, [colors{i} '--'], 'LineWidth', 2, ...
         'DisplayName', ['Theory (\sigma_{tj} = ' jitter_labels{i} ')']);
end

% ---- Simulated ENOB using our model ----
% Generate a test signal and run through DAC model
N_samples = 8192;
t = (0:N_samples-1) / Fs;

for i = 1:length(jitter_values)
    sigma_tj = jitter_values(i);
    
    % Calculate ENOB at different frequencies using sinusoidal test
    test_freqs = linspace(1e9, 24e9, 20);
    ENOB_simulated = zeros(size(test_freqs));
    
    for k = 1:length(test_freqs)
        f_test = test_freqs(k);
        
        % Generate sinusoid
        test_signal = 0.5 + 0.4*sin(2*pi*f_test*t);  % Centered at 0.5, amplitude 0.4
        
        % DAC parameters
        dac_params.bits = round(ENOB_DC + 1);  % Hardware bits > ENOB_DC
        dac_params.bw = BW;
        dac_params.v_min = 0;
        dac_params.v_max = 1;
        dac_params.jitter_rms = sigma_tj;
        
        % Run DAC model
        [dac_out, ~, ~] = simulate_dac_stage(test_signal(:), Fs, dac_params);
        
        % Calculate SINAD
        signal_power = 0.4^2 / 2;  % Sinusoid power
        noise_power = mean((dac_out(:) - test_signal(:)).^2);
        SINAD_dB = 10*log10(signal_power / noise_power);
        ENOB_simulated(k) = (SINAD_dB - 1.76) / 6.02;
    end
    
    % Plot simulated
    plot(test_freqs/1e9, ENOB_simulated, [colors{i} 'o'], 'MarkerSize', 8, ...
         'LineWidth', 1.5, 'MarkerFaceColor', colors{i}, ...
         'DisplayName', ['Simulated (\sigma_{tj} = ' jitter_labels{i} ')']);
end

hold off;
xlabel('Frequency (GHz)', 'FontSize', 12);
ylabel('ENOB (bits)', 'FontSize', 12);
title('ENOB vs Frequency: Theory vs Simulation (Varughese 2018 Fig. 6)', 'FontSize', 14);
legend('Location', 'southwest', 'FontSize', 9);
grid on;
xlim([0 25]);
ylim([0 8]);
set(gca, 'FontSize', 11);

%% ========================================================================
%  FIGURE 2: Noise PSD Comparison (Quantization vs Jitter)
% =========================================================================

fprintf('Generating Figure 2: Noise PSD Components...\n');

figure('Name', 'Noise PSD Components', 'Position', [100 100 900 500]);

% Parameters
N_bits = 8;
V_range = 1;
LSB = V_range / (2^N_bits - 1);
P_signal = 0.5;  % Normalized signal power
sigma_tj = 500e-15;  % 500 fs jitter

f_psd = linspace(0.1e9, 50e9, 1000);

% Quantization noise PSD (flat/white)
P_quant = LSB^2 / 12;
PSD_quant = ones(size(f_psd)) * P_quant;

% Jitter noise PSD (proportional to f^2)
PSD_jitter = P_signal * (2*pi*f_psd*sigma_tj).^2;

% Total noise PSD
PSD_total = PSD_quant + PSD_jitter;

subplot(1,2,1);
semilogy(f_psd/1e9, PSD_quant, 'b-', 'LineWidth', 2, 'DisplayName', 'Quantization (flat)');
hold on;
semilogy(f_psd/1e9, PSD_jitter, 'r-', 'LineWidth', 2, 'DisplayName', 'Jitter (∝ f²)');
semilogy(f_psd/1e9, PSD_total, 'k--', 'LineWidth', 2, 'DisplayName', 'Total');
hold off;
xlabel('Frequency (GHz)', 'FontSize', 12);
ylabel('Noise PSD (V²/Hz)', 'FontSize', 12);
title('Noise Power Spectral Density', 'FontSize', 13);
legend('Location', 'northwest', 'FontSize', 10);
grid on;
xlim([0 50]);

subplot(1,2,2);
% Show crossover frequency where jitter dominates
f_crossover = sqrt(P_quant / (P_signal * (2*pi*sigma_tj)^2));

area(f_psd/1e9, PSD_quant ./ PSD_total * 100, 'FaceColor', [0.3 0.5 0.8], ...
     'FaceAlpha', 0.7, 'EdgeColor', 'none', 'DisplayName', 'Quantization-limited');
hold on;
area(f_psd/1e9, PSD_jitter ./ PSD_total * 100, 'FaceColor', [0.8 0.3 0.3], ...
     'FaceAlpha', 0.7, 'EdgeColor', 'none', 'DisplayName', 'Jitter-limited');
xline(f_crossover/1e9, 'k--', 'LineWidth', 2);
text(f_crossover/1e9 + 1, 50, sprintf('Crossover\n%.1f GHz', f_crossover/1e9), 'FontSize', 10);
hold off;
xlabel('Frequency (GHz)', 'FontSize', 12);
ylabel('Contribution to Total Noise (%)', 'FontSize', 12);
title('Quantization vs Jitter Dominance', 'FontSize', 13);
legend('Location', 'east', 'FontSize', 10);
grid on;
xlim([0 50]);
ylim([0 100]);

sgtitle(sprintf('Noise Analysis: %d-bit DAC, \\sigma_{tj} = %d fs', N_bits, sigma_tj*1e15), ...
        'FontSize', 14, 'FontWeight', 'bold');

%% ========================================================================
%  FIGURE 3: ENOB Degradation for Different Bit Resolutions
% =========================================================================

fprintf('Generating Figure 3: ENOB vs Jitter for Different Resolutions...\n');

figure('Name', 'ENOB vs Jitter', 'Position', [100 100 800 600]);

ENOB_DC_values = [4, 5, 6, 7, 8];  % Different DC ENOB values
sigma_tj_range = linspace(10e-15, 1000e-15, 100);  % 10 fs to 1000 fs
f_signal = 20e9;  % 20 GHz signal frequency

colors_map = lines(length(ENOB_DC_values));

hold on;
for i = 1:length(ENOB_DC_values)
    ENOB_DC = ENOB_DC_values(i);
    
    % Calculate ENOB at 20 GHz for each jitter value
    jitter_term = (2*pi*f_signal*sigma_tj_range).^2 * 2^(2*ENOB_DC);
    ENOB_at_f = ENOB_DC - 0.5 * log2(1 + jitter_term);
    
    plot(sigma_tj_range*1e15, ENOB_at_f, '-', 'LineWidth', 2, ...
         'Color', colors_map(i,:), 'DisplayName', sprintf('ENOB_{DC} = %d bits', ENOB_DC));
end
hold off;

xlabel('RMS Timing Jitter (fs)', 'FontSize', 12);
ylabel('ENOB at 20 GHz (bits)', 'FontSize', 12);
title('ENOB Degradation vs Jitter at f = 20 GHz', 'FontSize', 14);
legend('Location', 'northeast', 'FontSize', 10);
grid on;
xlim([0 1000]);
ylim([0 9]);
set(gca, 'FontSize', 11);

% Add annotation
text(600, 7, sprintf('Higher ENOB_{DC}\n→ More sensitive\nto jitter'), ...
     'FontSize', 10, 'BackgroundColor', 'w');

%% ========================================================================
%  FIGURE 4: Eye Diagrams with Different Jitter Levels
%  (Similar to Fig. 5 in the paper)
% =========================================================================

fprintf('Generating Figure 4: Eye Diagrams...\n');

figure('Name', 'Eye Diagrams', 'Position', [100 100 1200 400]);

% Generate PAM-4 signal
Rs = 32e9;  % 32 GBaud
Fs = 128e9; % 128 GS/s
SpS = round(Fs/Rs);
Nsym = 2000;

rng(123);
symbols = randi([0 3], Nsym, 1);
pam4_levels = [0, 1/3, 2/3, 1];
baseband = pam4_levels(symbols + 1)';
signal_in = repelem(baseband, SpS);
signal_in = signal_in(:);

jitter_test = [0, 200e-15, 600e-15];  % 0, 200fs, 600fs
titles_eye = {'No Jitter', '\sigma_{tj} = 200 fs', '\sigma_{tj} = 600 fs'};

for i = 1:3
    subplot(1,3,i);
    
    % Clear dac_params for each iteration to avoid field conflicts
    clear dac_params_eye;
    dac_params_eye.bits = 8;
    dac_params_eye.bw = 40e9;
    dac_params_eye.v_min = 0;
    dac_params_eye.v_max = 1;
    
    if jitter_test(i) > 0
        % Use jitter-based noise model
        dac_params_eye.jitter_rms = jitter_test(i);
    else
        % Use SNR-based noise model (very high SNR = minimal noise)
        dac_params_eye.snr_db = 60;
    end
    
    [dac_out, ~, ~] = simulate_dac_stage(signal_in, Fs, dac_params_eye);
    
    % Plot eye diagram
    plot_eye(dac_out, SpS, 2);
    title(titles_eye{i}, 'FontSize', 12);
    xlabel('Time (UI)');
    ylabel('Amplitude');
end

sgtitle('PAM-4 Eye Diagrams: Effect of Timing Jitter (32 GBaud)', ...
        'FontSize', 14, 'FontWeight', 'bold');

%% ========================================================================
%  FIGURE 5: Summary - ENOB Surface Plot
% =========================================================================

fprintf('Generating Figure 5: ENOB Surface Plot...\n');

figure('Name', 'ENOB Surface', 'Position', [100 100 800 600]);

% Create meshgrid
f_range = linspace(1e9, 40e9, 50);
jitter_range = linspace(50e-15, 800e-15, 50);
[F, J] = meshgrid(f_range, jitter_range);

ENOB_DC = 6;  % 6 bits DC ENOB

% Calculate ENOB surface
jitter_term = (2*pi*F.*J).^2 * 2^(2*ENOB_DC);
ENOB_surface = ENOB_DC - 0.5 * log2(1 + jitter_term);

surf(F/1e9, J*1e15, ENOB_surface, 'EdgeColor', 'none', 'FaceAlpha', 0.9);
colormap(jet);
colorbar;
xlabel('Frequency (GHz)', 'FontSize', 12);
ylabel('RMS Jitter (fs)', 'FontSize', 12);
zlabel('ENOB (bits)', 'FontSize', 12);
title(sprintf('ENOB(f, \\sigma_{tj}) Surface for ENOB_{DC} = %d bits', ENOB_DC), 'FontSize', 14);
view(45, 30);
grid on;

% Add contour lines
hold on;
contour3(F/1e9, J*1e15, ENOB_surface, [3 4 5], 'k-', 'LineWidth', 1.5);
hold off;

%% ========================================================================
%  HELPER FUNCTION: Eye Diagram Plotting
% =========================================================================
function plot_eye(signal, SpS, num_UI)
    signal = signal(:);
    samples_per_trace = num_UI * SpS;
    num_traces = floor(length(signal) / SpS) - num_UI;
    num_traces = min(num_traces, 300);  % Limit traces
    
    t_eye = linspace(0, num_UI, samples_per_trace);
    
    hold on;
    for k = 1:num_traces
        start_idx = (k-1) * SpS + 1;
        end_idx = start_idx + samples_per_trace - 1;
        if end_idx <= length(signal)
            plot(t_eye, signal(start_idx:end_idx), 'b-', 'LineWidth', 0.3, ...
                 'Color', [0 0 0.8 0.15]);
        end
    end
    hold off;
    xlim([0 num_UI]);
    grid on;
end

