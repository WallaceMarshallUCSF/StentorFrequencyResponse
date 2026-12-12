function [ result_matrix ] = simulate_frequency_response_hill_function(min_frequency, frequency_multiplier, number_frequencies,  corner, filter_exponent, Ka, Hill_coefficient)

% program to test the idea that an integral order filter followed by a Hill
% function nonlinearity could produce a fractional order filter as
% suggested by reviewer 1

% parameters

% frequency sweep:
% min frequency default 0.0002
% frequency_multiplier default 1.1
% number_frequencies default 100

% corner, filter exponent - corner freuqency and exponent for a Butterworth
% filter where the exponent is 2x the number of poles
% assume DC gain is 1
% corner is in log10 units for consistency with other simulation programs 

% Ka and Hill_coefficient define a hill function with a maximum of 1

% this sample call gives a -30 dB/decade roll-off
% simulate_frequency_response_hill_function(0.0002, 1.1, 95,  -2.0, 2, 1.0, 1.5)

corner_freq = 10^corner



contraction_results = zeros(number_frequencies);
filter_results = zeros(number_frequencies);
frequencies_tested = zeros(number_frequencies);

result_matrix = zeros(number_frequencies, 2);



for freq_counter = 1:number_frequencies
    frequency = (min_frequency) * frequency_multiplier^(freq_counter - 1);
    if (mod(freq_counter,10) == 0) 
        disp(['frequency ', num2str(frequency) ]);
    end
    frequencies_tested(freq_counter) = frequency; % for generating final plots
    
    
    filter_output = 1/sqrt( 1 + (frequency/corner_freq)^filter_exponent);
    
    system_output = filter_output^Hill_coefficient/(Ka^Hill_coefficient + filter_output^Hill_coefficient);
    
    filter_results(freq_counter) = filter_output;
    contraction_results(freq_counter) = system_output;
    
    
    
    
     
end % freq_counter


max_contractions = max(contraction_results(:,1))


% generate Bode plot
gain_normalized_log_results = 20*log10(contraction_results/max_contractions);  % in dB
gain_normalized_filter_results = 20*log10(filter_results);  % in dB
log_frequencies = log10(frequencies_tested);

result_matrix(:,1) = log_frequencies(:,1);
result_matrix(:,2) = gain_normalized_log_results(:,1);

figure;
plot(log_frequencies(:,1), gain_normalized_filter_results(:,1), 'Color','b', 'LineWidth', 4 );

figure;
plot(log_frequencies(:,1), gain_normalized_log_results(:,1), 'Color','b', 'LineWidth', 4 );


pnome = polyfit(    result_matrix((round(2*number_frequencies/3)):number_frequencies, 1), result_matrix((round(2*number_frequencies/3)):number_frequencies, 2), 1)
rolloff_slope = pnome(1)
intercept = pnome(2)
corner = -1*intercept/rolloff_slope


