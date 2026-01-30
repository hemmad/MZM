function [v_segments_at_mzm_input, diag] = apply_pre_mzm_impairments( ...
    v_paths_ideal, Fs, path_params, amp_params, mzm_params, dsp_params)
% Applies pre-MZM (electrical-domain) impairments only.
% Stage-5 boundary: delays/skew, hybrid crosstalk, EMI, and driver–MZM loading.
% Stage-6 boundary: electro-optic conversion is handled in apply_mzm_traveling_wave.

    if nargin < 6
        error('apply_pre_mzm_impairments requires v_paths_ideal, Fs, path_params, amp_params, mzm_params, dsp_params.');
    end

    diag = struct();
    [N_seg, N_samples] = size(v_paths_ideal);

    if dsp_params.enable_xtalk_cancellation
        cancellation_filters = calculate_xtalk_cancellation_filters( ...
            path_params, amp_params, mzm_params, Fs, N_samples, N_seg, ...
            dsp_params.cancellation_filter_length);
        v_paths_before_impairments = apply_xtalk_cancellation(v_paths_ideal, cancellation_filters);
    else
        v_paths_before_impairments = v_paths_ideal;
    end
    diag.v_paths_before_impairments = v_paths_before_impairments;

    if ~isfield(path_params, 'delays_samples')
        error('path_params.delays_samples must be set before apply_pre_mzm_impairments.');
    end

    v_paths_delayed = zeros(size(v_paths_before_impairments));
    for k = 1:N_seg
        delay_k = path_params.delays_samples(k);
        if delay_k > 0
            v_paths_delayed(k, :) = [zeros(1, delay_k), v_paths_before_impairments(k, 1:end-delay_k)];
        else
            v_paths_delayed(k, :) = v_paths_before_impairments(k, :);
        end
    end
    diag.v_paths_delayed = v_paths_delayed;

    v_paths_with_xtalk = apply_hybrid_xtalk_advanced3(v_paths_delayed, Fs, path_params);
    diag.v_paths_with_xtalk = v_paths_with_xtalk;

    v_paths = v_paths_with_xtalk;
    if isfield(path_params, 'emi_enable') && path_params.emi_enable
        emi = path_params.emi_amplitude_frac_swing * mzm_params.target_Vpi * ...
            sin(2*pi*path_params.emi_freq*(0:N_samples-1)/Fs);
        v_paths = v_paths + emi;
        diag.emi = emi;
    end

    v_segments_at_mzm_input = apply_driver_mzm_interaction(v_paths, Fs, amp_params, mzm_params);
    diag.v_paths_at_mzm_input = v_segments_at_mzm_input;
end
