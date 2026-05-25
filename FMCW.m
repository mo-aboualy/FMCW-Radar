clc; clear; close all;
%% 1. SYSTEM CONSTANTS AND PARAMETERS
c_light = 3e8;              
bandwidth = 1e9;            
t_chirp = 8e-6;           
PRI = 8e-6;         % equals to t_chirp means no idle time       
f_carrier = 76.5e9;         
f_min = f_carrier - bandwidth/2; 
slope = bandwidth / t_chirp;       
f_sampling = 1e9;  % sampling frequency of the ADC       
t_sampling = 1 / f_sampling;               
num_chirps = 128;           
num_samples_per_chirp = floor(t_chirp / t_sampling);
num_samples_total = num_samples_per_chirp * num_chirps;
time_vector = zeros(1, num_samples_total);
%% 2. GENERATE THE TRANSMITTED SIGNAL (Tx)
x_tx = zeros(1, num_samples_total);  % vector to hold the generated signal
f_inst_tx = zeros(1, num_samples_total);
for n = 1:num_chirps
    idx = (n-1)*num_samples_per_chirp + (1:num_samples_per_chirp);  % index to point which chirp are we in
    t_in_sweep = (0:num_samples_per_chirp-1) * t_sampling;   % time in the chirp ( fast time )
    t_global = (n-1)*PRI + t_in_sweep;  % time across the samples
    time_vector(idx) = t_global; % time axis in graphs
    
    phase_tx = 2*pi * (f_min * t_in_sweep + 0.5 * slope * t_in_sweep.^2);  % phase of the generated signal
    x_tx(idx) = exp(1j * phase_tx); 
    f_inst_tx(idx) = f_min + slope * t_in_sweep;
end
% LIST OF CASES: 'Ideal' then SNR levels
SNR_LIST = [NaN, 5, 10, -0.2]; % desired SNR values to be added to reflected signal
for snr_idx = 1:length(SNR_LIST)
    SNR_dB = SNR_LIST(snr_idx);
   fig_offset = (snr_idx - 1) * 5; % the value to be added to figure number 
    
    if isnan(SNR_dB)
        case_title = 'Ideal (Clean)';
    else
        case_title = ['SNR ', num2str(SNR_dB), ' dB'];
    end
    %% 3. TARGET SCENARIO AND RECEIVED SIGNAL (Rx)
    R_TARGETS = [100.0, 180.0];    % Range of the targets 
    V_TARGETS = [10.0, -5.0];    %velocity of the two targets  
    y_rx_total = zeros(1, num_samples_total);  %vector to hold the recieved signal
    f_inst_rx = zeros(1, num_samples_total);  %vector to hold the recieved frequency
    
    for l = 1:length(R_TARGETS)
        tau = 2 * R_TARGETS(l) / c_light;   %time shift
        fd = 2 * V_TARGETS(l) * f_carrier / c_light;  %doppler frequency
        for n = 1:num_chirps
            idx = (n-1)*num_samples_per_chirp + (1:num_samples_per_chirp);
            t_in_sweep = (0:num_samples_per_chirp-1) * t_sampling;
            phase_rx = 2*pi * (f_min * (t_in_sweep - tau) + 0.5 * slope * (t_in_sweep - tau).^2) - 2*pi*fd*(n-1)*PRI;  %phase of recieved signal
            y_rx_total(idx) = y_rx_total(idx) + exp(1j * phase_rx); % accumalation of the received signal for the two targets
            if l == 2 
                f_inst_rx(idx) = f_min + slope * (t_in_sweep - tau);  %frequency recieved of the second target
            end
        end
    end
    % --- Noise Application ---
    if isnan(SNR_dB)  %clean signal
        y_rx_noisy = y_rx_total; 
    else
        p_signal = mean(abs(y_rx_total).^2);
        p_noise = p_signal / (10^(SNR_dB/10));
        y_rx_noisy = y_rx_total + sqrt(p_noise/2)*(randn(size(y_rx_total)) + 1j*randn(size(y_rx_total)));  %adding the noise
    end
    %% 4. PROCESSING
    z_beat = x_tx .* conj(y_rx_noisy); %mixer resulting signal
    z_beat_matrix = reshape(z_beat, num_samples_per_chirp, num_chirps); %reshaping the 1d vector into 2d the rows are the fast axis and the columns are the slow axis
    n_fft = 4096; %to increase frequency resolution in fft step
    range_fft_matrix = fft(z_beat_matrix .* hamming(num_samples_per_chirp), n_fft, 1); %fft across the fast axis to get the range
    range_fft_data = abs(range_fft_matrix(1:n_fft/2, :)); % concentrating on the amplitude of the positive frequncies not the phase
    range_fft_avg = mean(range_fft_data, 2); %taking mean to smooth the data
    r_ax = ((0:n_fft/2-1) * (f_sampling/n_fft) * c_light) / (2 * slope); %making the range axis
    [pks, locs] = findpeaks(range_fft_avg, 'MinPeakHeight', max(range_fft_avg)*0.1);  %find peaks after fft
    %% 5. FIGURE 1: Tx SIGNAL CHARACTERISTICS
    figure(1 + fig_offset);
    subplot(3,1,1);
    plot(time_vector(1:4*num_samples_per_chirp)*1e6, f_inst_tx(1:4*num_samples_per_chirp)/1e9, 'b', 'LineWidth', 2);
    grid on; ylabel('Freq (GHz)'); title([case_title, ': Transmitted Freq']); xlim([0,24])%showing first 3 chirps
    subplot(3,1,2);
    plot(time_vector(1:4*num_samples_per_chirp)*1e6, real(x_tx(1:4*num_samples_per_chirp)), 'b');
    grid on; ylabel('Amp'); title('Transmitted Signal (Time)'); xlim([0,2])
    subplot(3,1,3);
    plot(time_vector*1e9, real(x_tx), 'r');
    xlim([0,600]) %limit time to 600 nanoseconds to see the detailed waveform
    grid on; xlabel('Time (ns)'); ylabel('Amp'); title('Detailed Waveform (Zoom)');
    %% 6. FIGURE 2: Tx vs Rx COMPARISON & Noisy Rx
    figure(2 + fig_offset);
    subplot(2,1,1);
    plot(time_vector*1e6, f_inst_tx/1e9, 'b', 'LineWidth', 2); hold on;
    plot(time_vector*1e6, f_inst_rx/1e9, 'r--', 'LineWidth', 1.5);
    grid on; ylabel('Freq (GHz)'); title([case_title, ': Tx vs Rx Frequency']);
    legend('Tx', 'Rx'); xlim([0, 2*PRI*1e6]);
    subplot(2,1,2);
    plot(time_vector(1:num_samples_per_chirp)*1e6, real(y_rx_noisy(1:num_samples_per_chirp)), 'm');
    grid on; xlabel('Time (\mus)'); ylabel('Amp'); title([case_title, ' : Received Signal (Time Domain)']); ylim([-4,4]);
    %% 7. FIGURE 3: TARGET DETECTION (Range FFT)
    figure(3 + fig_offset);
    plot(r_ax, 20*log10(range_fft_avg/max(range_fft_avg)), 'LineWidth', 1.5); hold on;
    plot(r_ax(locs), 20*log10(pks/max(range_fft_avg)), 'rv', 'MarkerFaceColor', 'r');
    grid on; xlabel('Range (m)'); ylabel('dB'); title([case_title, ': Detection']); xlim([0 250]);
    for i = 1:length(locs)
        if r_ax(locs(i)) <= 250 
            text(r_ax(locs(i))+5, 20*log10(pks(i)/max(range_fft_avg)), sprintf('%.1f m', r_ax(locs(i))));
        end
    end
    %% 8. FIGURE 4: RANGE-DOPPLER MAP
    n_fft_doppler = 1024; % for velocity resolution in fft process
    rd_map = fftshift(fft2(z_beat_matrix .* (hamming(num_samples_per_chirp)*hamming(num_chirps)'), n_fft, n_fft_doppler), 2); %2d fft process
    rd_map_mag = abs(rd_map(1:n_fft/2, :)); %we took the magnitude of the result and the positive half
    v_max = c_light / (4 * f_carrier * PRI); % Maximum unambiguous velocity
    v_ax = linspace(-v_max, v_max, n_fft_doppler); %making velocity axis
    
    % --- FIND ESTIMATED PEAKS FOR MARKING ---
    [~, sorted_indices] = sort(rd_map_mag(:), 'descend'); %ranking the pixels from strongest(targets) to the lowest
    [row1, col1] = ind2sub(size(rd_map_mag), sorted_indices(1)); %convert the list into matrix rows for range and columns for velocity
    v_est1 = v_ax(col1); r_est1 = r_ax(row1); %convert matrix coordinates into m/s and m
    for k = 2:length(sorted_indices)  %loop among the pixels to find the second target
        [row2, col2] = ind2sub(size(rd_map_mag), sorted_indices(k)); %find the coordinates for the second strongest pixel
        if abs(row2 - row1) > 5 || abs(col2 - col1) > 5  %check that the second target is away with 5 pixels from the first one
            v_est2 = v_ax(col2); r_est2 = r_ax(row2);  %saving the coordinates of the second target
            break;
        end
    end

    figure(4 + fig_offset);
    imagesc(v_ax, r_ax, 20*log10(rd_map_mag + 1e-6));
    axis xy; colormap(jet); colorbar; grid on;  %flips the axis to make the zero at bottom and making the color scale
    xlabel('Velocity (m/s)'); ylabel('Range (m)'); title([case_title, ': Range-Doppler Map']);
    ylim([0 250]); xlim([-v_max v_max]);
    clim([max(20*log10(rd_map_mag(:)))-50, max(20*log10(rd_map_mag(:)))]);
    hold on;
    % Marking with Estimated Values
    plot(v_est1, r_est1, 'wx', 'MarkerSize', 12, 'LineWidth', 2); 
    text(v_est1+0.5, r_est1+0.5, sprintf('%.1f m/s , %.1f m', v_est1,r_est1),'Color', 'white', 'FontWeight', 'bold');
    plot(v_est2, r_est2, 'wx', 'MarkerSize', 12, 'LineWidth', 2); 
    text(v_est2+0.5, r_est2+0.5, sprintf('%.1f m/s , %.1f m', v_est2,r_est2), 'Color', 'white', 'FontWeight', 'bold');
    hold off;
    %% 9. FIGURE 5: DOPPLER SPECTRUM DETECTION (dB Scale)
     figure(5 + fig_offset);
    
    % --- Target 1 Velocity Detection (dB) ---
    subplot(2,1,1);
    doppler_slice1 = rd_map_mag(row2, :); %extracting the velocity slice of target 1
    doppler_slice1_db = 20*log10(doppler_slice1 / max(doppler_slice1)); %convert the scale into dB
    [v_pks1, v_locs1] = findpeaks(doppler_slice1_db, 'MinPeakHeight', -15); %find the peaks (velocity) of the target
    
    plot(v_ax, doppler_slice1_db, 'b', 'LineWidth', 1.5); hold on;
    plot(v_ax(v_locs1), v_pks1, 'rv', 'MarkerFaceColor', 'r');
    
    grid on; xlabel('Velocity (m/s)'); ylabel('Magnitude (dB)');
    title([case_title, ': Doppler Spectrum (dB) - Target 1']);
    legend('Doppler Spectrum', 'Detected Peak');
    ylim([-60 5]);
    
    % --- Target 2 Velocity Detection (dB) ---
    subplot(2,1,2);
    doppler_slice2 = rd_map_mag(row1, :); %extracting the velocity slice of target 1
    doppler_slice2_db = 20*log10(doppler_slice2 / max(doppler_slice2)); %convert the scale into dB
    [v_pks2, v_locs2] = findpeaks(doppler_slice2_db, 'MinPeakHeight', -15); %find the peaks (velocity) of the target
    
    plot(v_ax, doppler_slice2_db, 'g', 'LineWidth', 1.5); hold on;
    plot(v_ax(v_locs2), v_pks2, 'rv', 'MarkerFaceColor', 'r');
    
    grid on; xlabel('Velocity (m/s)'); ylabel('Magnitude (dB)');
    title([case_title, ': Doppler Spectrum (dB) - Target 2']);
    legend('Doppler Spectrum', 'Detected Peak');
    ylim([-60 5]);
    %% 10. COMMAND WINDOW OUTPUT
    est_vels = sort([v_est1, v_est2], 'descend');
    v_error = abs(V_TARGETS - est_vels);
    fprintf('\n--- %s ---\n', case_title);
    fprintf('Target # | true range | True Vel | Est Vel | Error | Movement Status\n');
   for i = 1:2
        if est_vels(i) < 0
            status = 'Approaching';
        else
            status = 'Going away';
        end
        fprintf('   %d     | %7.2f    | %7.2f  | %7.2f | %6.4f | %s\n', ...
                i, R_TARGETS(i), V_TARGETS(i), est_vels(i), v_error(i), status);
    end
    fprintf('--------------------------------------------------------------------------\n');

end