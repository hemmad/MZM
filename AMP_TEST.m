%% TEST SCRIPT: Verify Amplifier Memory Effect

% script to show amplifier model has memory by showing that signals with
% the SAME current value but DIFFERENT histories produce DIFFERENT outputs.

clear; clc; close all;

%% Parameters
Fs = 100e9;              % 100 GHz sampling rate
N = 2000;                % Number of samples
t = (0:N-1) / Fs;        % Time vector

%% Creatingg Two Test Signals with Different Histories
% Both signals end with the SAME value (0.5V), but have different pasts

% Signal 1: LOW power history, then 0.5V
x1 = [0.1 * ones(1, N/2), 0.5 * ones(1, N/2)];

% Signal 2: HIGH power history, then 0.5V  
x2 = [0.9 * ones(1, N/2), 0.5 * ones(1, N/2)];

%% Amplifier Parameters
amp_params.gain = 10;
amp_params.p1db_in = 0.6;                    % P1dB at 0.6V input
amp_params.saturation_model = 'soft';
amp_params.nf_db = 5;
amp_params.bandwidth_3db = Fs/2;             % Full bandwidth (no filtering)

% Memory effect parameters
amp_params.enable_memory_effect = true;
amp_params.memory_tau_sec = 10e-9;           % 10 ns time constant (for visible effect)
amp_params.memory_strength = 0.3;            % 30% strength

%% Run Amplifier - WITH Memory
fprintf('=== Testing WITH Memory Effect ===\n');
y1_mem = apply_amplifier_stage_advanced(x1, Fs, amp_params);
y2_mem = apply_amplifier_stage_advanced(x2, Fs, amp_params);

%% Run Amplifier - WITHOUT Memory (for comparison)
amp_params_no_mem = amp_params;
amp_params_no_mem.enable_memory_effect = false;

fprintf('\n=== Testing WITHOUT Memory Effect ===\n');
y1_no_mem = apply_amplifier_stage_advanced(x1, Fs, amp_params_no_mem);
y2_no_mem = apply_amplifier_stage_advanced(x2, Fs, amp_params_no_mem);

%% Analysis: Check if outputs differ at transition point
transition_idx = N/2 + 100;  % Shortly after transition to 0.5V

fprintf('\n========== MEMORY TEST RESULTS ==========\n');
fprintf('At sample %d (after transition):\n', transition_idx);
fprintf('  Input x1 = %.3f V,  Input x2 = %.3f V  (SAME)\n', x1(transition_idx), x2(transition_idx));
fprintf('\n');

fprintf('WITH Memory:\n');
fprintf('  Output y1 = %.4f V\n', y1_mem(transition_idx));
fprintf('  Output y2 = %.4f V\n', y2_mem(transition_idx));
fprintf('  Difference = %.4f V  (%.2f%%)\n', ...
    abs(y1_mem(transition_idx) - y2_mem(transition_idx)), ...
    100*abs(y1_mem(transition_idx) - y2_mem(transition_idx))/abs(y1_mem(transition_idx)));

fprintf('\nWITHOUT Memory:\n');
fprintf('  Output y1 = %.4f V\n', y1_no_mem(transition_idx));
fprintf('  Output y2 = %.4f V\n', y2_no_mem(transition_idx));
fprintf('  Difference = %.4f V  (%.2f%%)\n', ...
    abs(y1_no_mem(transition_idx) - y2_no_mem(transition_idx)), ...
    100*abs(y1_no_mem(transition_idx) - y2_no_mem(transition_idx))/max(abs(y1_no_mem(transition_idx)), 1e-12));

fprintf('\n============ CONCLUSION ============\n');
if abs(y1_mem(transition_idx) - y2_mem(transition_idx)) > 1e-6
    fprintf('✓ WITH MEMORY: Outputs DIFFER → System HAS memory!\n');
else
    fprintf('✗ WITH MEMORY: Outputs are same → No memory effect visible\n');
end

if abs(y1_no_mem(transition_idx) - y2_no_mem(transition_idx)) < 1e-6
    fprintf('✓ WITHOUT MEMORY: Outputs are SAME → Memoryless as expected\n');
else
    fprintf('.');
end

%% Plot Results
figure('Name', 'Amplifier Memory Effect Test', 'Position', [100 100 1200 800]);

% Subplot 1: Input signals
subplot(3,2,1);
plot(t*1e9, x1, 'b-', 'LineWidth', 1.5); hold on;
plot(t*1e9, x2, 'r--', 'LineWidth', 1.5);
xlabel('Time (ns)'); ylabel('Input (V)');
title('Input Signals (Same endpoint, different history)');
legend('x1: Low→0.5V', 'x2: High→0.5V');
grid on; xlim([0 t(end)*1e9]);

% Subplot 2: Output WITH memory
subplot(3,2,3);
plot(t*1e9, y1_mem, 'b-', 'LineWidth', 1.5); hold on;
plot(t*1e9, y2_mem, 'r--', 'LineWidth', 1.5);
xlabel('Time (ns)'); ylabel('Output (V)');
title('Output WITH Memory Effect');
legend('y1 (from x1)', 'y2 (from x2)');
grid on; xlim([0 t(end)*1e9]);

% Subplot 3: Output WITHOUT memory
subplot(3,2,5);
plot(t*1e9, y1_no_mem, 'b-', 'LineWidth', 1.5); hold on;
plot(t*1e9, y2_no_mem, 'r--', 'LineWidth', 1.5);
xlabel('Time (ns)'); ylabel('Output (V)');
title('Output WITHOUT Memory Effect');
legend('y1 (from x1)', 'y2 (from x2)');
grid on; xlim([0 t(end)*1e9]);

% Subplot 4: Difference WITH memory
subplot(3,2,4);
plot(t*1e9, y1_mem - y2_mem, 'm-', 'LineWidth', 1.5);
xlabel('Time (ns)'); ylabel('Difference (V)');
title('Output Difference WITH Memory (y1 - y2)');
grid on; xlim([0 t(end)*1e9]);

% Subplot 5: Difference WITHOUT memory
subplot(3,2,6);
plot(t*1e9, y1_no_mem - y2_no_mem, 'm-', 'LineWidth', 1.5);
xlabel('Time (ns)'); ylabel('Difference (V)');
title('Output Difference WITHOUT Memory (y1 - y2)');
grid on; xlim([0 t(end)*1e9]);

% Subplot 6: Zoomed view around transition
subplot(3,2,2);
zoom_start = N/2 - 100;
zoom_end = N/2 + 300;
t_zoom = t(zoom_start:zoom_end) * 1e9;
plot(t_zoom, y1_mem(zoom_start:zoom_end), 'b-', 'LineWidth', 2); hold on;
plot(t_zoom, y2_mem(zoom_start:zoom_end), 'r--', 'LineWidth', 2);
xline(t(N/2)*1e9, 'k:', 'LineWidth', 1.5);
xlabel('Time (ns)'); ylabel('Output (V)');
title('Zoomed: Different settling WITH Memory');
legend('y1', 'y2', 'Transition');
grid on;

sgtitle('Memory Effect Verification Test', 'FontSize', 14, 'FontWeight', 'bold');

fprintf('\n=== Test Complete ===\n');