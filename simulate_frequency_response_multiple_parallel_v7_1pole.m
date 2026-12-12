function [ receptor_matrix ] = simulate_frequency_response_multiple_parallel_v7_1pole(num_cells, num_iterations, timestep, min_frequency, frequency_multiplier, number_frequencies, p_response, p_inactivate, p_recycle, base_kappa, base_dvalue,fraction_switch, base_gain, kappa_factor, dvalue_factor, fraction_switch_factor, gain_factor, verbose)

% modified to only simulate ONE pole
% modified from v7 to only simulate 2 poles

% modified from version 7 (skipping 8-10 which took a different approach)
% to comibne the refracxtory period model with the camkII ladder model.
% we assume that the probability of a response triggering the next refractory period is given by the same
% force-dependent io model used in our receptor inactivation model


% modified from version 6 to have the output of camkii ladder act to
% modulate the interaction of the receptor with its downstream targets,
% without directly altering hte sensitivity of the channel itself.

% simulate_frequency_response_multiple_parallel_v7(1,100000, 0.1, 0.0001, 1.09, 120,    1.0, 0.1, 0.002,       0.0, 0.005, 0.1, 1.0,   2.0, 2.0, 1.0, 0.7,    1)

% hits exactxly 30 slope:
% simulate_frequency_response_multiple_parallel_v7(1,100000, 0.1, 0.0001, 1.09, 120,    1.0, 0.1, 0.002,       0.0, 0.005, 0.1, 1.0,   2.0, 2.0, 1.0, 0.625,    1)
% but those values end up not putting all the poles in between 0.005 and 1
% second periods.  the frequencyrange goes too high so not all poles are
% used.


% these values also hit exactly 30, but now all the poles are distributed
% in the desired frequency range from 0.005 to 1 Hz.
% simulate_frequency_response_multiple_parallel_v7(1,100000, 0.1, 0.0001, 1.09, 120,    1.0, 0.1, 0.002,       0.0, 0.005, 0.1, 1.0,   1.65, 1.65, 1.0, 0.74,    1)

% if we want to adjust this, its simply a question of changing the dvalue
% factor to get all the poles in the
% desired range, and then adjusting the gain factor so that the slope hits
% -30.

% we can see why these values work.  its because the gain factor has to be
% the reciprocal of the square root of the frequency factor in order to get
% -10, it was just the reciprocal of the frequency factor that would
% acually give 20 db.  


% used for Figure 5 of the stentor frequency response paper:
%simulate_frequency_response_multiple_parallel_v7(1,100000, 0.1, 0.0001, 1.09, 120,    1.0, 0.1, 0.002,       0.0, 0.005, 0.1, 1.0,   1.65, 1.65, 1.0, 0.78,    1).  
% note that in the text we report beta, which is the reciprocal of the
% dvalue factor.



% note that v7 does not use the parameter kappa at all, so really we ought
% to delete it from the parameter list.  anyway that is why all the runs
% set base kappa to zero.

% **** if we want to test the effect of force I think we need to change the
% probabilty that both stages respond to the input so we need to change
% p_response and fraction_switch



% modified from v5 to swithc around the "stages" so that the camkII ladder
% modulates the sensitivity of the receptor.

% modified from v4 to include an input "stage" where there is a receptor
% that is activated by the stimulus, has a probability of becoming
% inactivated, after which it can be recycled.  this recpetor, when it is
% activated, also stimulates the 12 phosphoryalton events as in the v4
% simulation, where the fraction that switches is proportional to the
% fraction of receptors that are activated, times the fracction switch
% parameter from the v4 model.

% the problem is that none of the ways I ahve tried to feed the output from
% the first stage (reeptor activation) into the second (camkII ladder) seem
% to give the right response, it either saturates or fails in other ways.
% 

% new parameters
%  p_response - fraction of available receptors activeted by stimulus
%  p_inactivate - fraction of activated receptors that become inactive
%  p_recycle - fraction of inactive receptors recycled per unit time

% modified from v3 to change the representation of kinase function to make
% the phosphorylated form of the kinase the active form, but then have its
% activity inhibit the final output molecule.   the reason for setting it
% up this way is that in order to have different gains for the different
% species, the species need to be different, and that is true for the
% phosphorylated forms but not for the unphosphorylated form assuming it is
% a homododecamer.  

% parameters that give 10 dB/decade.
% simulate_frequency_response_multiple_parallel_v4(1,100000, 0.1, 0.0001, 1.1, 110,    0.0, 0.005, 0.2, 1.0,   2.0, 2.0, 1.0, 0.7,    1)


% modified from v2 to creqate the output as a weighted sum of the
% fracitonal occupancy of the p state for each species, with each fraction
% weighted by the gain for that species.

% run that has no forward phosphorylation rate excpet what is driven by the
% input.  this hits a slope of -15
% simulate_frequency_response_multiple_parallel_v3(1,100000, 0.1, 0.0001, 1.1, 110,    0.0, 0.005, 0.2, 1.0,   2.0, 2.0, 1.0, 0.5,    1)


% hits almost exactly 10 dB/decade!!
% simulate_frequency_response_multiple_parallel_v3(1,100000, 0.1, 0.0001, 1.1, 110,    0.0, 0.005, 0.2, 1.0,   2.0, 2.0, 1.0, 0.7,    1)
% although honestly I'm not sure why, it seems we need to have a different
% scale factor for the time constants as for the gain.  maybe there is a
% facgtor of pi or somethign???   *** maybe its because using the same
% scale factor would give you 20 dB/decade

% simulate_frequency_response_multiple_parallel_v3(1,100000, 0.1, 0.0001, 1.1, 110,    0.0, 0.005, 0.2, 1.0,   2.0, 2.0, 1.0, 0.7,    1)


% so to summarize this model:  there are 12 separate proteins, eahc of
% which can be phosphorylated when a stimulus is given, and then they decay
% back to dephosphorylated state with some rate constant given by the
% parameter dvalue.   each species has a different dvalue with the values
% forming a geometric series.  each species also contributes to the final
% output via a gain, and these gains also form a geometric series.  




% modified from v1 to have a gain factor that causes the effecctive gain of
% each protein specie sto decrease by a set factor compared to the previous
% one.   where gain determines how strongly each protein species affects
% the observed output.

% modified from three parallel to have 12 species.
% now instead of specifying the rate constants for eadch one, we give a
% base rate constant and a multiplier factor for each.

% modifeid from two parallel to have a third species

% modified from simtulate frequency response basic test to now include two
% types of molecules operating in parallel, both of which get pushed into
% an active state by the input and which then decay back, with different
% time constants.

% we now provide two different magnitudes which reflect the different
% abilities of the stimulus to trigger the two molecules

% modifid from simulate frequency response camkii ladder to take a step
% back and just simulate single phosphorylation forward and reverse
% reaction to just make sure I understand how to generate poles and zeros
% from a biochemical reaction

% base kappa and base dvalues give the rates
% I eliminated the alpha and beta constants
% otherwise all the other parameters are the same

% fraction switch is how input goes int


% modified from v1 to synthesize the rate constants using the charef method
% using arbitrary geometric constants alpha and beta.

% the values of kappa start at base kappa for 0 phosphates and then each
% successive value is increased by multiplying by alpha.  
% the values of d start at base_dvalue and then increase by multiplygin by
% beta.   for the standard Charef solution we want alpha = 1.714 and beta =
% 1.341 but actually we can play with these.

% the corner frequency should I think be set by the reciproal of the first
% decay constant i.e. dvalue(1) so base_dvalue should be 0.005 s^-1.  


% modified from simulate_frequency_response_refractory to implement a new
% model based on a camkII ladder circuit, where we keep track of the number
% of kinases having between 0 and 12 phophorylations, with anything except
% 0 contributing to the output.   forward (phosphorylation) and reverse
% (dephosphorylatino) rates are determiend by Charef method to give a
% corner at 0.005 Hz and 30dB/decade rolloff out to 1 Hz.   

% magnitude is the size of the input signal in arbitrary units that we will
% try to eventually align with our experiental values. 

%  whenever a pulse comes in,
% the forward rate constants kn are set to kappan*magnitude where the
% kappas are what we get from the Charef design.  

% the differential equations are solved using Euler method with the given
% timestep.   num_iterations is how many timesteps are simulated per run.

% the units of timestep are the same as 1/frequency i.e. timesetp is
% seconds and ffrequency is Hz.

% example that doesn't really work but at least it gives a linear roll off
% simulate_frequency_response_camkII_ladder_v1(1,100000, 0.01, 0.0002, 1.1, 90, 1, 10000.0,  1)






% example call that matches cutoff frequency for the actual data, this is
% what we will use in the supplemental figure
% simulate_frequency_response_refractory_model_v1a(10,10000, 0.0002, 1.1, 100, 0.9, 0.0, 200.0, 1)
% the high initial contraction matches what we see in our data so thats
% reasonable to use.  

% program to simulate model for frequency response based on a fixed
% refratory period.

% we assume that stimuli are applied at some frequency, and then cells can
% contractx with probability p_response_normal. in the simplest version of the model, 
% this probability is 1. 

%  once a cell has
% contracted, it goes into a refractory state which responds with a
% probability p_response_refractory, presumably lower than
% p_response_normal and actually 0 in the simplest version of the model. 

% every time the cell contracts, its internal clock is reset to zero
% if the clock exceeds refractory period before contracting, the cell
% reverts to the normal sensitive condition.

% the simulation runs for a fixed number of stimuli given by num_iterations

% the simulation is run for several frequncies which are specified by
% giving a base frequency, a multiplier, and a number of frequencies to
% test.  for example we could start with 0.001 Hz and then do multiples of
% 10 that woudl give us 0.001Hz, 0.01 Hz, 0,1Hz, etc.

% num_cells  -   how many cells in the simulation
% num_iterations - how many stimuli to apply for each simulation
% min_frequency - base frequency
% frequency_multiplier - how much to multiply frequency for each new
% frequency
% number_frequencies - how many frequencies to test
% p_response_normal
% p_response_refractory
% refractory_period


% example with a refractory period matching the corner seen in the actual
% data and using a finer sampling of frequencies, which shows a step-like
% response near the corner which makes sense
% simulate_frequency_response_refractory_model_v1(10,10000, 0.0002, 1.1, 100, 0.9, 0.0, 500.0, 1)

% example with zero response probability during refractory period
% shows a flat passband, sharp corner, and linear roll-off
% simulate_frequency_response_refractory_model_v1(10,10000, 0.001, 2, 12, 0.9, 0.0, 60.0, 1)

% example with non-zero response probability during refractory period
% simulate_frequency_response_refractory_model_v1(10,10000, 0.001, 2, 12, 0.9, 0.1, 60.0, 1)
% results in a levelling off at very high freq

output_results = zeros(number_frequencies);
frequencies_tested = zeros(number_frequencies);
receptor_results = zeros(number_frequencies); % store final receptor activation

result_matrix = zeros(number_frequencies, 2);
receptor_matrix = zeros(number_frequencies, 2); % store results from receptor output

% rate constant base values for Charef ladder

kappavalues = zeros(12);  % store forward rate constants
dvalues = zeros(12);  % index 1 corresponds to n=0 etc
kvalues = zeros(12);
gain_values = zeros(12);
fraction_switch_values = zeros(12);



for n=1:1
    kappavalues(n) = base_kappa*(kappa_factor^(12*(n-1))  );
    dvalues(n) = base_dvalue*(dvalue_factor^(12*(n-1)) );
    fraction_switch_values(n) = fraction_switch*(fraction_switch_factor^(12*(n-1)));
    gain_values(n) = base_gain*(gain_factor^(12*(n-1)));
    disp(['pole number ', num2str(n), '   frequency ', num2str(dvalues(n)),'   gain ', num2str(gain_values(n))]);
end
%kappavalues(13) = 0;  % can't phosphorylate it any further

%kappa = kappavalues

max_active_sum = 0;
for n=1:1
    max_active_sum = max_active_sum + gain_values(n);
    % this is the active sum (see below) if all species were fully populated in the q
    % state indicating that they are phosphorylated
end




%kappavalues(1)=0.0246;
%kappavalues(2)=0.0421;
%kappavalues(3)=0.0722;
%kappavalues(4)=0.1238;
%kappavalues(5)=0.2122;
%kappavalues(6)=0.3637;
%kappavalues(7)=0.6234;
%kappavalues(8)=1.0685;
%kappavalues(9)=1.8314;
%kappavalues(10)=3.1391;
%kappavalues(11)=5.3804;
%kappavalues(12)=9.2220;
%kappavalues(13) = 0;


%dvalues(1)=0;
%dvalues(2)=0.0538;
%dvalues(3)=0.0921;
%dvalues(4)=0.1578;
%dvalues(5)=0.2704;
%dvalues(6)=0.4635;
%dvalues(7)=0.7944;
%dvalues(8)=1.3616;
%dvalues(9)=2.3338;
%dvalues(10)=4.0001;
%dvalues(11)=6.8562;
%dvalues(12)=11.7515;
%dvalues(13)=20.1421;


for freq_counter = 1:number_frequencies
    frequency = (min_frequency) * frequency_multiplier^(freq_counter - 1);
    frequencies_tested(freq_counter) = frequency;
    
    
    
    steps_per_pulse = round(1/(timestep*frequency));
    
    output_sum = 0;
    receptor_output_sum = 0; % output from second stage
    num_outputs = 0;
    
    
    
    
    for i = 1:num_cells % how many separate simulations to do
 
                   
         t=0; % reset time        
         p = zeros(1,1);  % reset state of kinase to have only the first state populated
         q = zeros(1,1);  % will store the populations of molecules in each of the states
         % note that the first state is when there is zero, so P0 has to be
         % represetned by p(1)
         for n=1:1
             p(n) = 100.0;
         end
         
         % define the state of the receptor population
         % as they become stimulated, some fraction will become
         % inactivated and therefore leave the active pool.
         % we do not specify how inactivation occurs i.e via
         % internalization or some other kind of mechanism.  but in this
         % simulation we do assume that the receptor inactivation is
         % independent of hte subsequent state of the camkII
         % phosphoatylion forms, which do not feed back onto the receptor
         % but instead govern the final contractile response.  for example
         % by modifying the voltage gated ion channel that triggeres the
         % action potential.
         active_pool = 1.0; % initial state of the receptors
                             % in units of total pool size so 1.0 means the
                             % whole pool in the cell is active
                             % we assume pool size is constant in all cases
         

        for j=1:num_iterations
            
            % if a new pulse is arriving check to see what the response is,
            % which is just defined as the output of the ladder at the
            % moment jus before a pulse arrives since that is what will
            % determine if the cell contracts or not
            % but only do the calculation once the system will have had
            % time to reach steady state
            %if (mod(j,steps_per_pulse) == 0) && (j > num_iterations*0.75)
            %%    output_sum = output_sum + p(1); % I think to make a lpf we have to take the first bucket as output
             %   num_outputs = num_outputs + 1;
            %end
            
            
            
                
            if (mod(j,steps_per_pulse) == 0) 
                active_sum = 0;
                inactive_sum = 0;
                
                for n=1:1
                    active_sum = active_sum + gain_values(n)*(q(n)/(p(n) + q(n)));
                    
                end
                
                % in this version we asume that inactivation is not
                % modulated by camkII, only the output from the receptors
                % that are active.
                receptor_fraction_triggered = p_response*active_pool;
                inactivation_quantity = p_inactivate*receptor_fraction_triggered;
                active_pool = active_pool - inactivation_quantity;
                if active_pool < 0 % should never happen
                    active_pool = 0
                end
                
                % store outputs at steady state 
                % this is where we apply the modulatino from camkII onto
                % the receptor output 
                % essentially we are asuming that phosphorylation gates the
                % interaction between the acive recetpors and their
                % downstream targets, rahter than altering the ability of
                % the receptor to be activated in the first place.  one
                % could probably make other types of assumptions like this
                % and see what happens....
                if (j > num_iterations*0.75)
                output_sum = output_sum + (max_active_sum - active_sum)/max_active_sum;
                receptor_output_sum = receptor_output_sum + receptor_fraction_triggered*(max_active_sum - active_sum)/max_active_sum;
                num_outputs = num_outputs + 1;
                end
                
                
                
                % now calculate state changes for kinase subunits
                for n=1:1
                    
                    p(n) = p(n) - fraction_switch_values(n)*p(n);
                    q(n) = q(n) + fraction_switch_values(n)*p(n);
     
                end
                                                                
                
            end  % operations to do when an impulse arrives
            
            
  
            
           
            
                
            % now iterate forward one timestep (whether or not an impulse
            % arrives)
            
            % dynamics of receptor pools
            % assume that all inactivated receptors have equal probability
            % of becoming recycled
            active_pool = active_pool + p_recycle*(1.0 - active_pool)*timestep;
            if active_pool > 1.0  % should never happen
                active_pool = 1.0
            end
            if active_pool < 0.0  % should never happen
                active_pool = 0
            end
            
            
            % dynamics of phosphorylated kinase subunits
            deltap = zeros(1);
            deltaq = zeros(1);
            
            for n=1:1
                deltap(n) = -1*kvalues(n)*p(n) + dvalues(n)*q(n) ;
                deltaq(n) = kvalues(n)*p(n) - dvalues(n)*q(n);
            end
            
 
            
            
            
            
   
            
            for n=1:1
                p(n) = p(n) + deltap(n)*timestep;
                q(n) = q(n) + deltaq(n)*timestep;
                if p(n) < 0
                    p(n) = 0;
                end
                if q(n) < 0
                    q(n) = 0;
                end
                if p(n) > 100
                    p(n) = 100;
                    q(n) = 0;
                end
                if q(n) > 100
                    q(n) = 100;
                    p(n) = 0;
                end
            end
            
            
  
        end  % num_iterations
        
    end  % num_cells
    
    output_state = p;  % for display purposes
    
    output_value = output_sum / num_outputs; % for display purposes
    
    output_results(freq_counter) = output_sum / num_outputs;
    
    receptor_results(freq_counter) = receptor_output_sum / num_outputs; 
     
end % freq_counter


max_output = max(output_results(:,1))
max_receptor = max(receptor_results(:,1))

% generate Bode plot
gain_normalized_log_results = 20*log10(output_results/max_output);  % in dB
gain_normalized_receptor_results = 20*log10(receptor_results/max_receptor);  % in dB
%gain_normalized_log_results = 20*log10(output_results);  % in dB
log_frequencies = log10(frequencies_tested);

result_matrix(:,1) = log_frequencies(:,1);
result_matrix(:,2) = gain_normalized_log_results(:,1);

receptor_matrix(:,1) = log_frequencies(:,1);
receptor_matrix(:,2) = gain_normalized_receptor_results(:,1);



if verbose == 1
    
    figure;
    plot(log_frequencies(:,1), gain_normalized_log_results(:,1), 'Color','b', 'LineWidth', 4 );
    title('output from first stage camkII ladder');
    
        figure;
    plot(log_frequencies(:,1), gain_normalized_receptor_results(:,1), 'Color','b', 'LineWidth', 4 );
    title('final out put from second stage');

    
    
end



pnome = polyfit(    result_matrix((round(3*number_frequencies/4)):number_frequencies, 1), result_matrix((round(3*number_frequencies/4)):number_frequencies, 2), 1)
fit_slope = pnome(1)


pnome = polyfit(    receptor_matrix((round(3*number_frequencies/4)):number_frequencies, 1), receptor_matrix((round(3*number_frequencies/4)):number_frequencies, 2), 1)
receptor_fit_slope = pnome(1)
intercept = pnome(2)
corner = -1*intercept/receptor_fit_slope






