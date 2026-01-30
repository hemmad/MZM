%% TEST SCRIPT: DAC

clear; close all; clc;

%% =====================================================================
%  SIMULATION PARAMETERS
% =====================================================================

% Signal parameters
Fs = 224e9;          % Sampling frequency: 224 GS/s
Rs = 56e9;           % Symbol rate: 56 GBaud
SpS = round(Fs / Rs);% Samples per symbol (must be integer)
Fs = Rs * SpS;       % Adjust Fs to ensure exact integer SpS
Nsym = 1024*4;         % Number of symbols
N = Nsym * SpS;      % Total samples

fprintf('Simulation Parameters:\n');
fprintf('  Sample Rate: %.2f GS/s\n', Fs/1e9);
fprintf('  Symbol Rate: %.2f GBaud\n', Rs/1e9);
fprintf('  Samples per Symbol: %d\n', SpS);
fprintf('  Total Symbols: %d\n', Nsym);
fprintf('  Total Samples: %d\n\n', N);

% Generate a PAM-4 test signal
rng(42);  % For reproducibility
symbols = randi([0 3], Nsym, 1);
pam4_levels = [0, 1/3, 2/3, 1];  % Normalized PAM-4 levels
baseband_symbols = pam4_levels(symbols + 1)';

% Upsample (simple sample-and-hold)
signal_in = repelem(baseband_symbols, SpS);
signal_in = signal_in(:);  % Ensure column vector

%% =====================================================================
%  DAC PARAMETERS
% =====================================================================

% Common parameters
dac_params.bits = 8;           % 8-bit DAC
dac_params.bw = 50e9;          % 50 GHz 3dB bandwidth
dac_params.v_min = 0;          % Output voltage range
dac_params.v_max = 1;

% For DAC model (frequency-independent)
dac_params_original = dac_params;
dac_params_original.snr_db = 38;  % Equivalent to ~6 ENOB

% For DAC model (frequency-dependent with jitter)
dac_params_improved = dac_params;
dac_params_improved.jitter_rms = 100e-15;  % 100 femtoseconds RMS jitter

%% =====================================================================
%  RUN BOTH DAC MODELS
% =====================================================================

fprintf('Running DAC simulations...\n');

% Frequency Independent
[dac_out_original, dac_quant_original, info_original] = ...
    simulate_dac_stage(signal_in, Fs, dac_params_original);

% Frequency Dependent
[dac_out_improved, dac_quant_improved, info_improved] = ...
    simulate_dac_stage(signal_in, Fs, dac_params_improved);

fprintf('Done!\n\n');

%% =====================================================================
%  PLOT RESULTS
% =====================================================================

figure('Name', 'DAC Model Comparison', 'Position', [100 100 1400 900]);

% --- Subplot 1: ENOB vs Frequency ---
subplot(2, 3, 1);
f_ghz_orig = info_original.freq_axis / 1e9;
f_ghz_impr = info_improved.freq_axis / 1e9;

% Only plot positive frequencies
pos_idx_orig = f_ghz_orig >= 0;
pos_idx_impr = f_ghz_impr >= 0;

plot(f_ghz_orig(pos_idx_orig), info_original.enob_vs_freq(pos_idx_orig), 'b-', 'LineWidth', 2);
hold on;
plot(f_ghz_impr(pos_idx_impr), info_improved.enob_vs_freq(pos_idx_impr), 'r-', 'LineWidth', 2);
xline(dac_params.bw/1e9, 'k--', 'LineWidth', 1.5);
xline(Rs/2/1e9, 'm--', 'LineWidth', 1.5);

xlabel('Frequency (GHz)');
ylabel('ENOB (bits)');
title('ENOB vs Frequency');
legend('DAC (freq-independent)', 'DAC (freq-dependent)', ...
       'DAC 3dB BW', 'Signal Nyquist', 'Location', 'southwest');
xlim([0, Fs/2/1e9]);
ylim([0, dac_params.bits + 1]);
grid on;

% --- Subplot 2: Time Domain Comparison ---
subplot(2, 3, 2);
t_us = (0:999) / Fs * 1e6;  % First 1000 samples in microseconds
plot(t_us, signal_in(1:1000), 'k-', 'LineWidth', 1);
hold on;
plot(t_us, dac_out_original(1:1000), 'b-', 'LineWidth', 1);
plot(t_us, dac_out_improved(1:1000), 'r-', 'LineWidth', 1);
xlabel('Time (\mus)');
ylabel('Amplitude');
title('Time Domain Output (First 1000 samples)');
legend('Input', 'Freq Ind', 'Freq Depend', 'Location', 'best');
grid on;

% --- Subplot 3: Noise Spectrum Comparison ---
subplot(2, 3, 3);

% Calculate noise by subtracting quantized+BW-limited signal
noise_original = dac_out_original - dac_quant_original;
noise_improved = dac_out_improved - dac_quant_improved;

% Apply BW limitation to quantized for fair comparison
[dac_quant_bw, ~, ~] = supergaussian_lpf(Fs, dac_params.bw, 4, dac_quant_original);
noise_original_corrected = dac_out_original - dac_quant_bw;
noise_improved_corrected = dac_out_improved - dac_quant_bw;

% Compute PSDs
[psd_orig, f_psd] = pwelch(noise_original_corrected, hanning(1024), 512, 1024, Fs);
[psd_impr, ~] = pwelch(noise_improved_corrected, hanning(1024), 512, 1024, Fs);

plot(f_psd/1e9, 10*log10(psd_orig), 'b-', 'LineWidth', 1.5);
hold on;
plot(f_psd/1e9, 10*log10(psd_impr), 'r-', 'LineWidth', 1.5);
xlabel('Frequency (GHz)');
ylabel('PSD (dB/Hz)');
title('Noise Power Spectral Density');
legend('Frequency Independent (flat)', 'Frequency Dependent (f^2 shape)', 'Location', 'northwest');
xlim([0, Fs/2/1e9]);
grid on;

% --- Subplot 4: Eye Diagram - Freq Independent ---
subplot(2, 3, 4);
plot_eye_diagram(dac_out_original, SpS, 'Frequency Independent DAC Model');

% --- Subplot 5: Eye Diagram - Freq Dependent ---
subplot(2, 3, 5);
plot_eye_diagram(dac_out_improved, SpS, 'Frequency Dependent DAC Model');

% --- Subplot 6: Summary Statistics ---
subplot(2, 3, 6);
axis off;

% Calculate statistics
snr_orig = 10*log10(var(dac_quant_bw) / var(noise_original_corrected));
snr_impr = 10*log10(var(dac_quant_bw) / var(noise_improved_corrected));
enob_orig = (snr_orig - 1.76) / 6.02;
enob_impr = (snr_impr - 1.76) / 6.02;

text_str = {
    '========== DAC MODEL COMPARISON ==========', ...
    '', ...
    sprintf('DAC Resolution: %d bits', dac_params.bits), ...
    sprintf('DAC Bandwidth: %.1f GHz', dac_params.bw/1e9), ...
    sprintf('Sample Rate: %.1f GS/s', Fs/1e9), ...
    sprintf('Symbol Rate: %.1f GBaud', Rs/1e9), ...
    '', ...
    '--- DAC Model (Freq-Independent) ---', ...
    sprintf('  Noise Model: SNR = %.1f dB', dac_params_original.snr_db), ...
    sprintf('  Measured SNR: %.2f dB', snr_orig), ...
    sprintf('  Effective ENOB: %.2f bits', enob_orig), ...
    '', ...
    '--- DAC Model (Freq-Dependent) ---', ...
    sprintf('  Jitter RMS: %.0f fs', dac_params_improved.jitter_rms*1e15), ...
    sprintf('  Measured SNR: %.2f dB', snr_impr), ...
    sprintf('  Effective ENOB: %.2f bits', enob_impr), ...
    sprintf('  ENOB @ DC: %.2f bits', max(info_improved.enob_vs_freq)), ...
    sprintf('  ENOB @ Nyquist: %.2f bits', info_improved.enob_vs_freq(end)), ...
    '', ...
    '==========================================', ...
};

text(0.05, 0.95, text_str, 'FontName', 'FixedWidth', 'FontSize', 9, ...
     'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');

sgtitle('DAC Model Comparison: Frequency Independent vs. Independent', 'FontSize', 14, 'FontWeight', 'bold');

%% =====================================================================
%  HELPER FUNCTION: Simple Eye Diagram
% =====================================================================
function plot_eye_diagram(signal, SpS, title_str)
    % Simple eye diagram plotting
    num_traces = min(200, floor(length(signal) / (2*SpS)));
    
    t_eye = linspace(0, 2, 2*SpS);
    
    hold on;
    for k = 1:num_traces
        start_idx = (k-1) * SpS + 1;
        end_idx = start_idx + 2*SpS - 1;
        if end_idx <= length(signal)
            plot(t_eye, signal(start_idx:end_idx), 'b-', 'LineWidth', 0.3, 'Color', [0 0 1 0.1]);
        end
    end
    hold off;
    
    xlabel('Time (UI)');
    ylabel('Amplitude');
    title(title_str);
    xlim([0, 2]);
    grid on;
end

%% =====================================================================
%  HELPER FUNCTION: Super-Gaussian LPF 
% =====================================================================
function [filtered_signal, H, f] = supergaussian_lpf(Fs, bw, n, signal)
    N = length(signal);
    df = Fs / N;
    
    if mod(N, 2) == 0
        f = (-N/2:N/2-1) * df;
    else
        f = (-(N-1)/2:(N-1)/2) * df;
    end
    
    H = exp(-log(sqrt(2)) * (abs(f) / bw).^(2 * n));
    
    signal_freq = fftshift(fft(signal));
    filtered_signal_freq = signal_freq .* H(:);
    filtered_signal = real(ifft(ifftshift(filtered_signal_freq)));
end