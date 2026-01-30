function reproduce_dac_paper_corrected()
% REPRODUCE_DAC_PAPER_CORRECTED 
% Recreates Figures 1, 4, and 6 from Varughese et al., JLT 2018.
% Uses 'simulate_dac_stage.m' with external filtering to match the paper's topology.

    clc; close all;
    fprintf('Reproducing Figures from Varughese et al. (2018)...\n');

    %% ====================================================================
    %  FIGURE 1: Theoretical ENoB vs Frequency (Correct)
    % ====================================================================
    fprintf('Generating Figure 1 (Theory)...\n');
    
    f_axis = linspace(0.1e9, 30e9, 100); 
    fB = 32e9;                  
    def.enob_dc = 6;            
    def.sigma_tj = 600e-15;     
    def.bw = 20e9;              
    def.order = 5;              
    
    figure('Name', 'Fig 1: ENoB Theory', 'Color', 'w', 'Position', [100, 100, 1200, 400]);
    
    % (a) Varying ENoB_DC
    subplot(1,3,1); hold on; grid on; box on;
    vals_a = [8, 7, 6, 5, 4];
    colors = lines(length(vals_a));
    for i = 1:length(vals_a)
        y = calc_theory_enob(f_axis, vals_a(i), def.sigma_tj, def.bw, def.order, fB);
        plot(f_axis/1e9, y, 'LineWidth', 2, 'Color', colors(i,:), 'DisplayName', sprintf('DC=%d', vals_a(i)));
    end
    title('(a) Varying ENoB_{DC}'); xlabel('Freq (GHz)'); ylabel('ENoB'); ylim([0 9]); xlim([0 30]);

    % (b) Varying Jitter
    subplot(1,3,2); hold on; grid on; box on;
    vals_b = [0, 200, 400, 600, 800] * 1e-15;
    for i = 1:length(vals_b)
        y = calc_theory_enob(f_axis, def.enob_dc, vals_b(i), def.bw, def.order, fB);
        plot(f_axis/1e9, y, 'LineWidth', 2, 'DisplayName', sprintf('\\sigma=%.0ffs', vals_b(i)*1e15));
    end
    title('(b) Varying Jitter'); xlabel('Freq (GHz)'); ylim([0 9]); xlim([0 30]);

    % (c) Varying Bandwidth
    subplot(1,3,3); hold on; grid on; box on;
    vals_c = [15, 20, 25, 30] * 1e9;
    for i = 1:length(vals_c)
        y = calc_theory_enob(f_axis, def.enob_dc, def.sigma_tj, vals_c(i), def.order, fB);
        plot(f_axis/1e9, y, 'LineWidth', 2, 'DisplayName', sprintf('BW=%dG', vals_c(i)/1e9));
    end
    title('(c) Varying Bandwidth'); xlabel('Freq (GHz)'); ylim([0 9]); xlim([0 30]);


    %% ====================================================================
    %  FIGURE 4: Jitter Validation (Corrected Methodology)
    % ====================================================================
    fprintf('Generating Figure 4 (Validation)...\n');
    
    % Frequencies and Parameters
    freqs_fig4 = [4e9, 8e9, 16e9]; 
    markers = {'s', 'o', '^'};
    Fs_sim = 64e9;
    
    % x-axis is 10*log10(f * sigma). We generate sigma based on this range.
    x_db_vals = linspace(-40, -10, 15);
    
    figure('Name', 'Figure 4: Jitter Validation', 'Color', 'w');
    hold on; grid on; box on;
    plot([-45, -5], [-45, -5], 'k-', 'LineWidth', 1, 'DisplayName', 'Ideal');
    
    for i = 1:length(freqs_fig4)
        f_in = freqs_fig4(i);
        input_db = [];
        meas_db = [];
        
        for val = x_db_vals
            % Back-calculate required sigma
            sigma_tj = 10^(val/10) / f_in;
            
            % Setup DAC: High Bits (to isolate jitter), Infinite BW (no filtering yet)
            dparams.bits = 14; 
            dparams.v_min = -1; dparams.v_max = 1;
            dparams.bw = Fs_sim/2; % Bypass internal filter
            dparams.jitter_rms = sigma_tj;
            
            % Generate Signal
            N = 4096;
            num_cycles = round(f_in * N / Fs_sim);
            f_coherent = num_cycles * Fs_sim / N; 
            t = (0:N-1)/Fs_sim;
            sig_in = sin(2*pi*f_coherent*t);
            
            % Run Simulation
            dac_out = simulate_dac_stage(sig_in, Fs_sim, dparams);
            
            % Measure Jitter Noise Power
            spec = abs(fft(dac_out)/N).^2;
            p_sig = max(spec);
            p_total = var(dac_out);
            p_noise = p_total - p_sig;
            
            if p_noise < 1e-20, p_noise = 1e-20; end
            
            % Convert Noise Power back to Jitter Sigma
            % P_noise approx = P_sig * (2*pi*f*sigma)^2
            sigma_meas = sqrt(p_noise / p_sig) / (2*pi*f_coherent);
            
            meas_val = 10*log10(f_coherent * sigma_meas);
            
            input_db(end+1) = val;
            meas_db(end+1) = meas_val;
        end
        
        scatter(input_db, meas_db, 60, 'filled', markers{i}, ...
            'DisplayName', sprintf('%.0f GHz', f_in/1e9));
    end
    
    xlabel('Input RMS Jitter (dB) [10log_{10}(f \cdot \sigma_{tj})]');
    ylabel('Measured RMS Jitter (dB)');
    title('Fig 4: Jitter Model Validation');
    legend('Location', 'northwest');
    xlim([-42, -8]); ylim([-42, -8]);


    %% ====================================================================
    %  FIGURE 6: Simulation vs Theory (Corrected Topology)
    % ====================================================================
    fprintf('Generating Figure 6 (Sim vs Theory)...\n');
    
    Fs_f6 = 92e9; 
    p6.enob_dc = 6.5;
    p6.bw = 22e9;
    p6.order = 5; % Paper "10th order" usually means supergaussian N=5
    fB_f6 = Fs_f6/2;
    
    f_theory = linspace(1e9, 25e9, 100);
    f_sim = [1, 5, 10, 15, 18, 20, 22, 24] * 1e9;
    
    figure('Name', 'Figure 6: Theory vs Simulation', 'Color', 'w', 'Position', [150, 150, 500, 700]);
    
    % --- Subplot (a): 800 fs vs 1 fs ---
    subplot(2,1,1); hold on; grid on; box on;
    
    % Theory
    y_th_800 = calc_theory_enob(f_theory, p6.enob_dc, 800e-15, p6.bw, p6.order, fB_f6);
    y_th_1   = calc_theory_enob(f_theory, p6.enob_dc, 1e-15,   p6.bw, p6.order, fB_f6);
    plot(f_theory/1e9, y_th_800, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Theory (800 fs)');
    plot(f_theory/1e9, y_th_1,   'r--', 'LineWidth', 1.5, 'DisplayName', 'Theory (1 fs)');
    
    % Simulation (Using external filter method)
    y_sim_800 = run_sim_external_filter(f_sim, Fs_f6, p6.enob_dc, 800e-15, p6.bw, p6.order);
    y_sim_1   = run_sim_external_filter(f_sim, Fs_f6, p6.enob_dc, 1e-15,   p6.bw, p6.order);
    
    plot(f_sim/1e9, y_sim_800, 'bo', 'MarkerFaceColor', 'b', 'DisplayName', 'Sim (800 fs)');
    plot(f_sim/1e9, y_sim_1,   'r^', 'MarkerFaceColor', 'r', 'DisplayName', 'Sim (1 fs)');
    
    title('Fig 6(a): Validation (\sigma_{tj} = 800fs, 1fs)');
    xlabel('Frequency (GHz)'); ylabel('ENoB');
    ylim([0, 8]); xlim([0, 25]); legend('Location', 'southwest');
    
    % --- Subplot (b): 400 fs vs 1 fs ---
    subplot(2,1,2); hold on; grid on; box on;
    
    % Theory
    y_th_400 = calc_theory_enob(f_theory, p6.enob_dc, 400e-15, p6.bw, p6.order, fB_f6);
    plot(f_theory/1e9, y_th_400, 'g-', 'LineWidth', 1.5, 'DisplayName', 'Theory (400 fs)');
    plot(f_theory/1e9, y_th_1,   'r--', 'LineWidth', 1.5, 'DisplayName', 'Theory (1 fs)');
    
    % Simulation
    y_sim_400 = run_sim_external_filter(f_sim, Fs_f6, p6.enob_dc, 400e-15, p6.bw, p6.order);
    
    plot(f_sim/1e9, y_sim_400, 'go', 'MarkerFaceColor', 'g', 'DisplayName', 'Sim (400 fs)');
    plot(f_sim/1e9, y_sim_1,   'r^', 'MarkerFaceColor', 'r', 'DisplayName', 'Sim (1 fs)');
    
    title('Fig 6(b): Validation (\sigma_{tj} = 400fs, 1fs)');
    xlabel('Frequency (GHz)'); ylabel('ENoB');
    ylim([0, 8]); xlim([0, 25]); legend('Location', 'southwest');

    fprintf('Done.\n');
end

%% ========================================================================
%  HELPER: Theoretical Equation (Eq. 3)
% ========================================================================
function enob = calc_theory_enob(f, enob_dc, sigma, bw, order, fB)
    % 1. Jitter Term
    term_jitter = -0.5 * log2(1 + 6 * ((2.^enob_dc) .* pi .* f .* sigma).^2);

    % 2. Filter Term
    H_mag_sq = exp( -log(2) * (f ./ bw).^(2*order) ); 
    term_filter = log2(sqrt(H_mag_sq));

    % 3. Processing Gain Term
    fv = linspace(0, fB, 2000);
    Hv_sq = exp( -log(2) * (fv ./ bw).^(2*order) );
    pg_factor = trapz(fv, Hv_sq) / fB;
    term_pg = -0.5 * log2(pg_factor);

    enob = enob_dc + term_jitter + term_filter + term_pg;
    enob(enob<0) = 0;
end

%% ========================================================================
%  HELPER: Simulation with EXTERNAL Filtering
% ========================================================================
function enob_vals = run_sim_external_filter(freqs, Fs, bits, jitter, bw, order)
    enob_vals = zeros(size(freqs));
    
    % DAC Params: Disable internal filtering (bw = Fs/2)
    dparams.bits = bits;
    dparams.jitter_rms = jitter;
    dparams.bw = Fs/2; % Critical fix: Bypass internal filter to filter noise later
    dparams.v_min = -1; 
    dparams.v_max = 1;
    
    for k = 1:length(freqs)
        f = freqs(k);
        N = 2^15;
        
        n_cyc = round(f * N / Fs);
        f_co = n_cyc * Fs / N;
        t = (0:N-1)/Fs;
        sig = sin(2*pi*f_co*t);
        
        % 1. Get Noisy Signal (Quant + Jitter) from DAC function
        dac_out_raw = simulate_dac_stage(sig, Fs, dparams);
        
        % 2. Apply Super-Gaussian Filter EXTERNALLY
        % This filters the noise added by simulate_dac_stage
        f_axis = ((-N/2):(N/2-1)) * (Fs/N);
        H = exp( -0.5 * log(2) * (abs(f_axis) ./ bw).^(2*order) );
        
        spec = fftshift(fft(dac_out_raw));
        spec_filtered = spec .* H(:)'; % Apply filter
        dac_final = real(ifft(ifftshift(spec_filtered)));
        
        % 3. Calculate SINAD/ENoB
        spec_mag_sq = abs(fft(dac_final)/N).^2;
        [p_sig, ~] = max(spec_mag_sq(1:N/2));
        p_tot = var(dac_final);
        p_noise = p_tot - p_sig;
        
        if p_noise < 1e-20, p_noise = 1e-20; end
        sinad_db = 10*log10(p_sig / p_noise);
        
        enob_vals(k) = (sinad_db - 1.76) / 6.02;
    end
end