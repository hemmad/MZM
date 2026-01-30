function report = assess_mzm_segment_length(mzm_params, Rs)
% Assess segment-length consistency versus baud rate and velocity mismatch.
% Prints guidance and returns a report struct for logging or debugging.

    if nargin < 2
        error('assess_mzm_segment_length requires mzm_params and Rs.');
    end

    c0 = 299792458;
    Tsym = 1 / Rs;
    L_seg = mzm_params.L_seg_lengths(:).';
    n_rf = mzm_params.n_rf;
    n_opt = mzm_params.n_opt;

    delta_t_seg = abs(n_rf - n_opt) .* L_seg ./ c0;
    mismatch_frac = delta_t_seg ./ Tsym;

    max_allowed_frac = 0.1; % 10% of symbol period as a conservative guideline
    max_mismatch = max(mismatch_frac);

    report = struct();
    report.delta_t_seg = delta_t_seg;
    report.mismatch_frac = mismatch_frac;
    report.max_mismatch_frac = max_mismatch;
    report.max_allowed_frac = max_allowed_frac;

    fprintf('Segment length check:\n');
    fprintf('  Baud rate: %.2f GBd\n', Rs/1e9);
    fprintf('  Symbol period: %.3f ps\n', Tsym*1e12);
    fprintf('  Max RF/optical mismatch per segment: %.3f ps (%.2f%% of Tsym)\n', ...
        max(delta_t_seg)*1e12, max_mismatch*100);

    if max_mismatch > max_allowed_frac
        warning(['Segment RF/optical delay per segment exceeds %.0f%% of Tsym. ', ...
                 'Consider shortening segments or reducing baud rate.'], max_allowed_frac*100);
    end

    if isfield(mzm_params, 'rf_loss_db_per_cm_at_ghz') && isfield(mzm_params, 'rf_loss_ref_freq')
        f_nyq = Rs / 2;
        rf_loss_db_per_cm = mzm_params.rf_loss_db_per_cm_at_ghz * (f_nyq / mzm_params.rf_loss_ref_freq);
        rf_loss_db_per_seg = rf_loss_db_per_cm .* (L_seg * 100);
        report.rf_loss_db_per_seg = rf_loss_db_per_seg;
        report.rf_loss_db_per_cm = rf_loss_db_per_cm;

        fprintf('  RF loss @ Nyquist (%.1f GHz): %.2f dB/cm\n', f_nyq/1e9, rf_loss_db_per_cm);
        fprintf('  RF loss per segment: [%.2f ... %.2f] dB\n', min(rf_loss_db_per_seg), max(rf_loss_db_per_seg));

        if max(rf_loss_db_per_seg) > 3
            warning('RF loss per segment exceeds 3 dB at Nyquist. Consider shorter segments or lower loss.');
        end
    end
end
