%% MEMORY AMPLIFIER ANALYSIS PLOTS FOR END-TO-END LINK
% Add this section after the driver amplifier stage in Main_Hybrid_Advanced_Method3.m
% or run as standalone after the main simulation
%
% Insert after line: primary_drive_signal = apply_amplifier_stage_memory_poly(...)

%% ========================================================================
% MEMORY AMPLIFIER DETAILED ANALYSIS
% ========================================================================
fprintf('\n========== MEMORY AMPLIFIER ANALYSIS ==========\n');

amp_params.memory_K_order = 5;
amp_params.memory_M_branches = 5;
amp_params.p1db_in = 0.5;
amp_params.ip3_in = 0.8;  

% Store input to amplifier for analysis
amp_input_signal = dac_output_signal;
amp_output_signal = primary_drive_signal;

%% ------------------------------------------------------------------------
% FIGURE: AM/AM and AM/PM Characteristics
% ------------------------------------------------------------------------
figure('Name', 'Memory Amplifier: AM/AM and AM/PM', 'Position', [50 50 1400 600]);

% Compute instantaneous magnitudes
input_mag = abs(amp_input_signal);
output_mag = abs(amp_output_signal);

% For phase, use Hilbert transform
input_analytic = hilbert(amp_input_signal);
output_analytic = hilbert(amp_output_signal);
phase_diff = angle(output_analytic) - angle(input_analytic);
phase_diff_deg = unwrap(phase_diff) * 180/pi;
phase_diff_deg = phase_diff_deg - mean(phase_diff_deg);  % Remove DC offset

% AM/AM Plot
subplot(1,2,1);
scatter(input_mag(1:10:end), output_mag(1:10:end), 8, 'b', 'filled', 'MarkerFaceAlpha', 0.3);
hold on;

% Fit and plot ideal linear reference
valid_idx = input_mag > 0.01 * max(input_mag);
p_fit = polyfit(input_mag(valid_idx), output_mag(valid_idx), 1);
x_fit = linspace(0, max(input_mag), 100);
plot(x_fit, p_fit(1)*x_fit + p_fit(2), 'r-', 'LineWidth', 2);
plot(x_fit, amp_params.gain * x_fit, 'k--', 'LineWidth', 1.5);

xlabel('Input Amplitude (V)', 'FontSize', 12);
ylabel('Output Amplitude (V)', 'FontSize', 12);
title('AM/AM Characteristic (Dynamic)', 'FontSize', 14, 'FontWeight', 'bold');
legend('Samples', sprintf('Linear Fit (G=%.2f)', p_fit(1)), ...
       sprintf('Ideal (G=%.1f)', amp_params.gain), 'Location', 'northwest');
grid on;

% Add text annotation for spread
spread_metric = std(output_mag - p_fit(1)*input_mag - p_fit(2));
text(0.05*max(input_mag), 0.9*max(output_mag), ...
    sprintf('Spread (Memory) = %.4f V', spread_metric), 'FontSize', 11, 'BackgroundColor', 'w');

% AM/PM Plot
subplot(1,2,2);
scatter(input_mag(1:10:end), phase_diff_deg(1:10:end), 8, 'r', 'filled', 'MarkerFaceAlpha', 0.3);
xlabel('Input Amplitude (V)', 'FontSize', 12);
ylabel('Phase Shift (degrees)', 'FontSize', 12);
title('AM/PM Characteristic (Dynamic)', 'FontSize', 14, 'FontWeight', 'bold');
grid on;

% Add phase spread annotation
phase_spread = std(phase_diff_deg(valid_idx));
text(0.05*max(input_mag), max(phase_diff_deg)*0.8, ...
    sprintf('Phase Spread = %.2f°', phase_spread), 'FontSize', 11, 'BackgroundColor', 'w');

sgtitle(sprintf('Memory Amplifier: \\tau=%.0f ps, Strength=%.0f%%, K=%d, M=%d', ...
    amp_params.memory_tau_sec*1e12, amp_params.memory_strength*100, ...
    amp_params.memory_K_order, amp_params.memory_M_branches), ...
    'FontSize', 14, 'FontWeight', 'bold');

%% ------------------------------------------------------------------------
% FIGURE: Spectrum Comparison (Input vs Output)
% ------------------------------------------------------------------------
figure('Name', 'Memory Amplifier: Spectral Analysis', 'Position', [100 100 1400 600]);

nfft = 2^14;
f_axis_spec = (-nfft/2:nfft/2-1) * Fs / nfft / 1e9;  % GHz

% Compute spectra
X_in = fftshift(fft(amp_input_signal, nfft));
X_out = fftshift(fft(amp_output_signal, nfft));

% Normalize to peak
X_in_dB = 20*log10(abs(X_in)/max(abs(X_in)) + eps);
X_out_dB = 20*log10(abs(X_out)/max(abs(X_out)) + eps);

subplot(1,2,1);
plot(f_axis_spec, X_in_dB, 'b-', 'LineWidth', 1);
hold on;
plot(f_axis_spec, X_out_dB, 'r-', 'LineWidth', 1);
xlabel('Frequency (GHz)', 'FontSize', 12);
ylabel('Magnitude (dB)', 'FontSize', 12);
title('Full Spectrum: Input vs Output', 'FontSize', 14, 'FontWeight', 'bold');
legend('DAC Output (Amp Input)', 'Amplifier Output', 'Location', 'best');
xlim([-Fs/2e9 Fs/2e9]);
ylim([-80 5]);
grid on;

% Zoomed view around signal bandwidth
subplot(1,2,2);
signal_bw_ghz = Rs / 1e9 * 2;  % Approximate signal bandwidth
plot(f_axis_spec, X_in_dB, 'b-', 'LineWidth', 1.2);
hold on;
plot(f_axis_spec, X_out_dB, 'r-', 'LineWidth', 1.2);
xlabel('Frequency (GHz)', 'FontSize', 12);
ylabel('Magnitude (dB)', 'FontSize', 12);
title('Zoomed Spectrum (Signal Band)', 'FontSize', 14, 'FontWeight', 'bold');
legend('Input', 'Output (with IMD)', 'Location', 'best');
xlim([-signal_bw_ghz signal_bw_ghz]);
ylim([-60 5]);
grid on;

% Mark spectral regrowth regions
xline(-Rs/1e9, 'k--', 'Signal Edge', 'LabelVerticalAlignment', 'bottom');
xline(Rs/1e9, 'k--', 'Signal Edge', 'LabelVerticalAlignment', 'bottom');

sgtitle('Spectral Analysis: Nonlinear Distortion & Spectral Regrowth', 'FontSize', 14, 'FontWeight', 'bold');

%% ------------------------------------------------------------------------
% FIGURE: Time Domain Analysis
% ------------------------------------------------------------------------
figure('Name', 'Memory Amplifier: Time Domain', 'Position', [150 150 1400 700]);

% Select a time window (a few symbol periods)
samples_per_plot = min(10*SpS, length(amp_input_signal));
t_plot_ns = (0:samples_per_plot-1) / Fs * 1e9;  % nanoseconds

subplot(3,1,1);
plot(t_plot_ns, amp_input_signal(1:samples_per_plot), 'b-', 'LineWidth', 1);
xlabel('Time (ns)', 'FontSize', 11);
ylabel('Voltage (V)', 'FontSize', 11);
title('Amplifier Input (DAC Output)', 'FontSize', 12, 'FontWeight', 'bold');
grid on;

subplot(3,1,2);
plot(t_plot_ns, amp_output_signal(1:samples_per_plot), 'r-', 'LineWidth', 1);
xlabel('Time (ns)', 'FontSize', 11);
ylabel('Voltage (V)', 'FontSize', 11);
title(sprintf('Amplifier Output (Gain ≈ %.1f)', amp_params.gain), 'FontSize', 12, 'FontWeight', 'bold');
grid on;

subplot(3,1,3);
% Compute gain variation over time
instantaneous_gain = amp_output_signal ./ (amp_input_signal + eps);
% Smooth it
win_len = round(SpS/2);
if win_len < 1, win_len = 1; end
smoothed_gain = movmean(instantaneous_gain, win_len);
plot(t_plot_ns, smoothed_gain(1:samples_per_plot), 'm-', 'LineWidth', 1);
hold on;
yline(amp_params.gain, 'k--', sprintf('Nominal G=%.1f', amp_params.gain), 'LineWidth', 1.5);
xlabel('Time (ns)', 'FontSize', 11);
ylabel('Gain', 'FontSize', 11);
title('Instantaneous Gain (Memory Effect = Gain Variation)', 'FontSize', 12, 'FontWeight', 'bold');
ylim([amp_params.gain*0.5, amp_params.gain*1.5]);
grid on;

sgtitle('Time Domain: Memory Effects Cause Time-Varying Gain', 'FontSize', 14, 'FontWeight', 'bold');

%% ------------------------------------------------------------------------
% FIGURE: Gain Compression Curve
% ------------------------------------------------------------------------
figure('Name', 'Memory Amplifier: Gain Compression', 'Position', [200 200 1200 500]);

% Sort by input power for compression curve
input_power_dBm = 10*log10(input_mag.^2 / 50 * 1000 + eps);  % Assuming 50 ohm
output_power_dBm = 10*log10(output_mag.^2 / 50 * 1000 + eps);
gain_dB = output_power_dBm - input_power_dBm;

% Bin the data for cleaner visualization
num_bins = 50;
[~, edges, bin_idx] = histcounts(input_power_dBm, num_bins);
bin_centers = (edges(1:end-1) + edges(2:end)) / 2;

mean_gain = zeros(num_bins, 1);
std_gain = zeros(num_bins, 1);
for b = 1:num_bins
    mask = (bin_idx == b);
    if sum(mask) > 10
        mean_gain(b) = mean(gain_dB(mask));
        std_gain(b) = std(gain_dB(mask));
    else
        mean_gain(b) = NaN;
        std_gain(b) = NaN;
    end
end

subplot(1,2,1);
scatter(input_power_dBm(1:20:end), gain_dB(1:20:end), 5, 'b', 'filled', 'MarkerFaceAlpha', 0.2);
hold on;
errorbar(bin_centers, mean_gain, std_gain, 'r-', 'LineWidth', 2, 'CapSize', 3);
yline(20*log10(amp_params.gain), 'k--', sprintf('Small-Signal G = %.1f dB', 20*log10(amp_params.gain)), 'LineWidth', 1.5);
xlabel('Input Power (dBm)', 'FontSize', 12);
ylabel('Gain (dB)', 'FontSize', 12);
title('Gain vs Input Power', 'FontSize', 14, 'FontWeight', 'bold');
legend('Samples', 'Mean ± Std (Memory Spread)', 'Location', 'southwest');
grid on;

subplot(1,2,2);
plot(bin_centers, std_gain, 'mo-', 'LineWidth', 2, 'MarkerFaceColor', 'm', 'MarkerSize', 6);
xlabel('Input Power (dBm)', 'FontSize', 12);
ylabel('Gain Std Dev (dB)', 'FontSize', 12);
title('Gain Variation (Memory Effect Strength)', 'FontSize', 14, 'FontWeight', 'bold');
grid on;

% Annotate
text(mean(bin_centers), max(std_gain)*0.9, ...
    sprintf('Max Spread = %.2f dB\n(Memory Effect)', max(std_gain(~isnan(std_gain)))), ...
    'FontSize', 11, 'BackgroundColor', 'w', 'HorizontalAlignment', 'center');

sgtitle('Gain Compression Analysis with Memory Effects', 'FontSize', 14, 'FontWeight', 'bold');

%% ------------------------------------------------------------------------
% FIGURE: Memory vs Memoryless Comparison
% ------------------------------------------------------------------------
figure('Name', 'Memory vs Memoryless Comparison', 'Position', [250 250 1400 600]);

% Run memoryless version for comparison
amp_params_memless = amp_params;
amp_params_memless.enable_memory_effect = false;
amp_output_memless = apply_amplifier_stage_advanced(amp_input_signal, Fs, amp_params_memless);

output_mag_memless = abs(amp_output_memless);

subplot(1,3,1);
scatter(input_mag(1:20:end), output_mag_memless(1:20:end), 8, 'b', 'filled', 'MarkerFaceAlpha', 0.4);
xlabel('Input |V|', 'FontSize', 12);
ylabel('Output |V|', 'FontSize', 12);
title('Memoryless AM/AM', 'FontSize', 14, 'FontWeight', 'bold');
grid on;

subplot(1,3,2);
scatter(input_mag(1:20:end), output_mag(1:20:end), 8, 'r', 'filled', 'MarkerFaceAlpha', 0.4);
xlabel('Input |V|', 'FontSize', 12);
ylabel('Output |V|', 'FontSize', 12);
title('With Memory AM/AM', 'FontSize', 14, 'FontWeight', 'bold');
grid on;

subplot(1,3,3);
diff_signal = amp_output_signal - amp_output_memless;
histogram(diff_signal, 100, 'FaceColor', 'm', 'EdgeColor', 'none', 'FaceAlpha', 0.7);
xlabel('Difference (V)', 'FontSize', 12);
ylabel('Count', 'FontSize', 12);
title('Memory - Memoryless', 'FontSize', 14, 'FontWeight', 'bold');
grid on;

% Stats
rms_diff = sqrt(mean(diff_signal.^2));
text(mean(diff_signal), max(histcounts(diff_signal,100))*0.8, ...
    sprintf('RMS Diff = %.4f V\n(%.1f%% of output)', rms_diff, rms_diff/rms(amp_output_signal)*100), ...
    'FontSize', 11, 'BackgroundColor', 'w');

sgtitle('Comparison: Memoryless vs Memory Polynomial Model', 'FontSize', 14, 'FontWeight', 'bold');

%% ------------------------------------------------------------------------
% FIGURE: Eye Diagram Comparison at Amplifier Output
% ------------------------------------------------------------------------
figure('Name', 'Eye Diagram: Amplifier Output', 'Position', [300 300 1200 500]);

subplot(1,2,1);
% Reshape for eye diagram
samples_per_eye = 2 * SpS;
num_traces = floor(length(amp_output_memless) / samples_per_eye) - 1;
eye_data_memless = reshape(amp_output_memless(1:num_traces*samples_per_eye), samples_per_eye, num_traces);
t_eye = (0:samples_per_eye-1) / SpS;

plot(t_eye, eye_data_memless, 'b-', 'LineWidth', 0.3);
xlabel('Time (UI)', 'FontSize', 12);
ylabel('Voltage (V)', 'FontSize', 12);
title('Eye Diagram: Memoryless', 'FontSize', 14, 'FontWeight', 'bold');
grid on;

subplot(1,2,2);
eye_data_memory = reshape(amp_output_signal(1:num_traces*samples_per_eye), samples_per_eye, num_traces);
plot(t_eye, eye_data_memory, 'r-', 'LineWidth', 0.3);
xlabel('Time (UI)', 'FontSize', 12);
ylabel('Voltage (V)', 'FontSize', 12);
title('Eye Diagram: With Memory', 'FontSize', 14, 'FontWeight', 'bold');
grid on;

sgtitle('Eye Diagram Comparison at Driver Amplifier Output', 'FontSize', 14, 'FontWeight', 'bold');

%% ------------------------------------------------------------------------
% FIGURE: CCDF (Complementary Cumulative Distribution Function)
% ------------------------------------------------------------------------
figure('Name', 'PAPR/CCDF Analysis', 'Position', [350 350 1200 500]);

% Compute PAPR
papr_in = 10*log10(max(amp_input_signal.^2) / mean(amp_input_signal.^2));
papr_out_memless = 10*log10(max(amp_output_memless.^2) / mean(amp_output_memless.^2));
papr_out_memory = 10*log10(max(amp_output_signal.^2) / mean(amp_output_signal.^2));

% CCDF computation
power_in_norm = amp_input_signal.^2 / mean(amp_input_signal.^2);
power_out_memless_norm = amp_output_memless.^2 / mean(amp_output_memless.^2);
power_out_memory_norm = amp_output_signal.^2 / mean(amp_output_signal.^2);

papr_axis = 0:0.1:15;
ccdf_in = zeros(size(papr_axis));
ccdf_memless = zeros(size(papr_axis));
ccdf_memory = zeros(size(papr_axis));

for i = 1:length(papr_axis)
    threshold = 10^(papr_axis(i)/10);
    ccdf_in(i) = sum(power_in_norm > threshold) / length(power_in_norm);
    ccdf_memless(i) = sum(power_out_memless_norm > threshold) / length(power_out_memless_norm);
    ccdf_memory(i) = sum(power_out_memory_norm > threshold) / length(power_out_memory_norm);
end

subplot(1,2,1);
semilogy(papr_axis, ccdf_in, 'k-', 'LineWidth', 2, 'DisplayName', 'Input');
hold on;
semilogy(papr_axis, ccdf_memless, 'b--', 'LineWidth', 2, 'DisplayName', 'Memoryless');
semilogy(papr_axis, ccdf_memory, 'r-', 'LineWidth', 2, 'DisplayName', 'Memory');
xlabel('PAPR (dB)', 'FontSize', 12);
ylabel('Probability (PAPR > x)', 'FontSize', 12);
title('CCDF Comparison', 'FontSize', 14, 'FontWeight', 'bold');
legend('Location', 'southwest');
grid on;
ylim([1e-4 1]);

subplot(1,2,2);
bar_data = [papr_in, papr_out_memless, papr_out_memory];
bar(bar_data, 'FaceColor', 'flat');
colormap([0 0 0; 0 0 1; 1 0 0]);
set(gca, 'XTickLabel', {'Input', 'Memoryless', 'Memory'});
ylabel('PAPR (dB)', 'FontSize', 12);
title('Peak-to-Average Power Ratio', 'FontSize', 14, 'FontWeight', 'bold');
grid on;

for i = 1:3
    text(i, bar_data(i)+0.3, sprintf('%.2f dB', bar_data(i)), ...
        'HorizontalAlignment', 'center', 'FontSize', 11);
end

sgtitle('PAPR/CCDF Analysis: Effect of Memory on Signal Statistics', 'FontSize', 14, 'FontWeight', 'bold');

%% ------------------------------------------------------------------------
% FIGURE: Summary Dashboard
% ------------------------------------------------------------------------
figure('Name', 'Memory Amplifier Summary Dashboard', 'Position', [50 50 1600 900]);

% 1. AM/AM
subplot(2,3,1);
scatter(input_mag(1:30:end), output_mag(1:30:end), 5, 'r', 'filled', 'MarkerFaceAlpha', 0.4);
xlabel('|V_{in}|'); ylabel('|V_{out}|');
title('AM/AM (Memory)'); grid on;

% 2. AM/PM
subplot(2,3,2);
scatter(input_mag(1:30:end), phase_diff_deg(1:30:end), 5, 'b', 'filled', 'MarkerFaceAlpha', 0.4);
xlabel('|V_{in}|'); ylabel('Phase (deg)');
title('AM/PM (Memory)'); grid on;

% 3. Spectrum
subplot(2,3,3);
plot(f_axis_spec, X_out_dB, 'r-', 'LineWidth', 0.8);
xlabel('Freq (GHz)'); ylabel('dB');
title('Output Spectrum'); xlim([-signal_bw_ghz*2 signal_bw_ghz*2]); ylim([-60 5]); grid on;

% 4. Gain Compression
subplot(2,3,4);
errorbar(bin_centers, mean_gain, std_gain, 'b-', 'LineWidth', 1.5);
xlabel('P_{in} (dBm)'); ylabel('Gain (dB)');
title('Gain Compression'); grid on;

% 5. Time Domain
subplot(2,3,5);
t_short = (0:min(500,length(amp_output_signal)-1)) / Fs * 1e9;
plot(t_short, amp_input_signal(1:length(t_short)), 'b-', 'LineWidth', 0.8); hold on;
plot(t_short, amp_output_signal(1:length(t_short))/amp_params.gain, 'r-', 'LineWidth', 0.8);
xlabel('Time (ns)'); ylabel('Voltage');
title('Time Domain'); legend('In', 'Out/G'); grid on;

% 6. Parameters Text Box
subplot(2,3,6);
axis off;
param_text = {
    '=== AMPLIFIER PARAMETERS ==='
    ''
    sprintf('Gain: %.1f (%.1f dB)', amp_params.gain, 20*log10(amp_params.gain))
    sprintf('P1dB Input: %.3f V', amp_params.p1db_in)
    sprintf('IP3 Input: %.3f V', amp_params.ip3_in)
    sprintf('Noise Figure: %.1f dB', amp_params.nf_db)
    ''
    '=== MEMORY PARAMETERS ==='
    ''
    sprintf('Memory Enabled: %s', string(amp_params.enable_memory_effect))
    sprintf('Time Constant: %.0f ps', amp_params.memory_tau_sec*1e12)
    sprintf('Memory Strength: %.0f%%', amp_params.memory_strength*100)
    sprintf('K (Orders): %d (1,3,...,%d)', amp_params.memory_K_order, 2*amp_params.memory_K_order-1)
    sprintf('M (Branches): %d', amp_params.memory_M_branches)
    ''
    '=== MEASURED METRICS ==='
    ''
    sprintf('AM/AM Spread: %.4f V', spread_metric)
    sprintf('AM/PM Spread: %.2f deg', phase_spread)
    sprintf('PAPR (output): %.2f dB', papr_out_memory)
    sprintf('Memory Effect: %.1f%% of signal', rms_diff/rms(amp_output_signal)*100)
};
text(0.1, 0.95, param_text, 'FontSize', 10, 'FontName', 'FixedWidth', ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');

sgtitle(sprintf('Memory Polynomial Amplifier Dashboard | %s PAM-%d @ %.0f GBaud', ...
    upper(eq_params.type), M, Rs/1e9), 'FontSize', 16, 'FontWeight', 'bold');

%% ========================================================================
% Print Summary Statistics
% ========================================================================
fprintf('\n============ MEMORY AMPLIFIER METRICS ============\n');
fprintf('  Gain (nominal):      %.1f (%.1f dB)\n', amp_params.gain, 20*log10(amp_params.gain));
fprintf('  Memory Time Const:   %.0f ps\n', amp_params.memory_tau_sec*1e12);
fprintf('  Memory Strength:     %.0f%%\n', amp_params.memory_strength*100);
fprintf('  AM/AM Spread:        %.4f V (%.2f%% of peak)\n', spread_metric, spread_metric/max(output_mag)*100);
fprintf('  AM/PM Spread:        %.2f degrees\n', phase_spread);
fprintf('  PAPR (input):        %.2f dB\n', papr_in);
fprintf('  PAPR (output):       %.2f dB\n', papr_out_memory);
fprintf('  Memory Contribution: %.4f V RMS (%.2f%% of output)\n', rms_diff, rms_diff/rms(amp_output_signal)*100);
fprintf('==================================================\n');