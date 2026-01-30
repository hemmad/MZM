function plot_amplifier_noise_spectrum(Fs, N_samples, amp_params)
    % Visualizes the noise characteristics of the comprehensive amplifier model.
    % Plots the input NF profile and the resulting output noise power spectral density (PSD).
    %
    % Fs: Sampling frequency (Hz)
    % N_samples: Total number of samples in the simulation signal
    % amp_params: The same amplifier parameter structure used in the simulation
    
    figure('Name', 'Amplifier Noise Spectrum Analysis', 'Position', [100, 100, 900, 700]);
    
    % --- Setup common variables ---
    kB = 1.38064852e-23;
    T0 = 290;
    
    % Add default parameter checks to make the function robust
    if ~isfield(amp_params, 'bandwidth_3db'), amp_params.bandwidth_3db = Fs/2; end
    if ~isfield(amp_params, 'bandwidth_shape'), amp_params.bandwidth_shape = 'butterworth'; end
    if ~isfield(amp_params, 'filter_order'), amp_params.filter_order = 3; end
    if ~isfield(amp_params, 'gain'), amp_params.gain = 1; end % Add gain default too
    
    % --- Create frequency axis for plotting (one-sided, in GHz) ---
    f_axis_full = (0:N_samples-1) * Fs / N_samples;
    f_axis_ghz = f_axis_full(1 : floor(N_samples/2) + 1) / 1e9;
    
    % --- 1. Define the amplifier's filter transfer function H(f) ---
    b = 1; a = 1; % Default to all-pass
    if amp_params.bandwidth_3db < Fs/2
        nyquist_freq = Fs / 2;
        Wn = amp_params.bandwidth_3db / nyquist_freq;
        switch lower(amp_params.bandwidth_shape)
            case 'butterworth', [b, a] = butter(amp_params.filter_order, Wn);
            case 'bessel'
                Wc_analog = (2*Fs) * tan(pi * amp_params.bandwidth_3db / Fs);
                [b_analog, a_analog] = besself(amp_params.filter_order, Wc_analog);
                [b, a] = bilinear(b_analog, a_analog, Fs);
            case 'chebyshev', [b, a] = cheby1(amp_params.filter_order, 0.1, Wn);
            otherwise, [b, a] = butter(amp_params.filter_order, Wn);
        end
    end
    [H, ~] = freqz(b, a, f_axis_full(1:length(f_axis_ghz)), Fs);
    H_gain_sq = abs(H(:).').^2;

    % --- 2. Calculate the noise properties ---
    use_freq_dependent_nf = isfield(amp_params, 'nf_freq_vector') && ...
                            isfield(amp_params, 'nf_db_vector') && ...
                            ~isempty(amp_params.nf_freq_vector);
    
    if use_freq_dependent_nf
        % --- A. Frequency-Dependent NF Model ---
        nf_db_interp = interp1(amp_params.nf_freq_vector, amp_params.nf_db_vector, f_axis_ghz * 1e9, 'linear', 'extrap');
        NF_linear_vs_freq = 10.^(nf_db_interp / 10);
        
        output_noise_density_freq = (kB * T0 + kB * T0 * (NF_linear_vs_freq - 1)) * amp_params.gain^2;
        final_noise_psd_V2_per_Hz = output_noise_density_freq .* H_gain_sq;
        
        % Plotting for Frequency-Dependent Case
        subplot(2, 1, 1);
        plot(amp_params.nf_freq_vector / 1e9, amp_params.nf_db_vector, 'o-', 'LineWidth', 2, 'MarkerFaceColor', 'b');
        hold on;
        plot(f_axis_ghz, nf_db_interp, 'r--', 'LineWidth', 1.5);
        grid on;
        title('Amplifier Noise Figure (NF) vs. Frequency');
        xlabel('Frequency (GHz)'); ylabel('Noise Figure (dB)');
        legend('Defined NF Points', 'Interpolated Profile', 'Location', 'northwest');
        xlim([0, Fs/2e9]);
        
    else
        % --- B. Lumped NF Model ---
        NF_linear = 10^(amp_params.nf_db / 10);
        output_noise_density = (kB * T0 + kB * T0 * (NF_linear - 1)) * amp_params.gain^2;
        final_noise_psd_V2_per_Hz = output_noise_density * H_gain_sq;
        
        % Plotting for Lumped Case
        subplot(2, 1, 1);
        plot(f_axis_ghz, ones(size(f_axis_ghz)) * amp_params.nf_db, 'b-', 'LineWidth', 2);
        grid on;
        title('Amplifier Noise Figure (NF) vs. Frequency');
        xlabel('Frequency (GHz)'); ylabel('Noise Figure (dB)');
        legend(sprintf('Lumped NF = %.1f dB', amp_params.nf_db), 'Location', 'northwest');
        xlim([0, Fs/2e9]);
        ylim_min = min(amp_params.nf_db-1, 0);
        ylim([ylim_min, amp_params.nf_db+3]);
    end
    
    % --- Subplot 2: The Final Output Noise Power Spectral Density (PSD) ---
    subplot(2, 1, 2);
    plot(f_axis_ghz, 10*log10(final_noise_psd_V2_per_Hz), 'm-', 'LineWidth', 2);
    hold on;
    
    yl = ylim;
    plot([amp_params.bandwidth_3db/1e9, amp_params.bandwidth_3db/1e9], yl, 'k--', 'LineWidth', 1.5);
    
    grid on;
    title('Resulting Output Noise Power Spectral Density (PSD)');
    xlabel('Frequency (GHz)');
    ylabel('Noise PSD (dBV^2/Hz)');
    legend('Final Noise PSD at Output', sprintf('Amplifier 3dB BW (%.1f GHz)', amp_params.bandwidth_3db/1e9), 'Location', 'southwest');
    xlim([0, Fs/2e9]);
    if any(isfinite(final_noise_psd_V2_per_Hz)) && any(final_noise_psd_V2_per_Hz > 0)
        psd_db_finite = 10*log10(final_noise_psd_V2_per_Hz(final_noise_psd_V2_per_Hz > 0));
        ylim([min(psd_db_finite) - 5, max(psd_db_finite) + 5]);
    end
end
