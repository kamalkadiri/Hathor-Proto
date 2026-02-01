function [samples, predicted_data, data_misfit] = LocalMHTransition(dobs, G, C_d, C_p_1, C_p_2, mu_1, mu_2, coefficients, radius, n_sampling)

% Local Metropolis-Hastings algorithm

% Input: dobs   ------ Observed data
%        G      ------ Kernel matrix
%        C_d    ------ data covariance matrix
%        C_p    ------ Prior model covariance matrix
%        mu     ------ Mean of prior PDF
%        radius ------ Search radius
%        n_sampling ------ Maximum sampling times

% Output: samples        ------ A matrix (M by n_sampling)
%         predicted data ------ A matrix (N by n_sampling)
%         data misfit    ------ A matrix (1 by n_sampling)
%
%-----------------------------------------------------------
% Author: Xiaolong Wei, 11/14/2021 at University of Houston.
%-----------------------------------------------------------

[N, M] = size(G);

% Empty matrics
samples = zeros(M, n_sampling); 
predicted_data = zeros(N, n_sampling); 
data_misfit = zeros(1, n_sampling);

C_d_inv = inv(C_d);
C_p_inv_1 = inv(C_p_1);
C_p_inv_2 = inv(C_p_2);

m1 = mvnrnd(mu_1, C_p_1, 1)'; % Sample from 1st PDF
m2 = mvnrnd(mu_2, C_p_2, 1)'; % Sample from 2nd PDF

m = [m1, m2];

sample_current = zeros(M, 1);

% Mix
for j=1:M
    sample_current(j) = randsample(m(j, :),1,true,coefficients);
end

dpre = G * sample_current;

% Compute initial probability
L_log = -0.5 * (dobs - dpre).' * C_d_inv * (dobs - dpre);
P_log_1 = -0.5 * sample_current.' * C_p_inv_1 * sample_current;
P_log_2 = -0.5 * sample_current.' * C_p_inv_2 * sample_current;

p_current = L_log + P_log_1 + P_log_2;

% Store the initial values
samples(:, 1) = sample_current;
predicted_data(:, 1) = dpre;
data_misfit(1) = -1 * L_log; 

accept = 1;

for i = 2 : n_sampling
    
    delta_m = normrnd(0, 1, [M ,1]);
    
%     m1 = normrnd(0, 1, [M ,1]); 
%     m2 = normrnd(-0.1, 1, [M ,1]);
% 
%     m = [m1, m2];
% 
%     delta_m = zeros(M, 1);
% 
%     % Mix
%     for j=1:M
%         delta_m(j) = randsample(m(j, :),1,true,coefficients);
%     end
    
    sample_candidate = sample_current + radius * delta_m;

%     m1 = mvnrnd(mu_1, C_p_1, 1)'; % Sample from 1st PDF
%     m2 = mvnrnd(mu_2, C_p_2, 1)'; % Sample from 2nd PDF
% 
%     m = [m1, m2];
% 
%     sample_candidate = zeros(M, 1);
% 
%     % Mix
%     for j=1:M
%         sample_candidate(j) = randsample(m(j, :),1,true,coefficients);
%     end

    dpre = G * sample_candidate;
    
    L_log = -0.5 * (dobs - dpre).' * C_d_inv * (dobs - dpre);
    P_log_1 = -0.5 * sample_candidate.' * C_p_inv_1 * sample_candidate;
    P_log_2 = -0.5 * sample_candidate.' * C_p_inv_2 * sample_candidate;
    
    p_candidate = L_log + P_log_1 + P_log_2;
    
    ratio =  p_candidate - p_current;
    
    if ratio > log(unifrnd(0, 1))
        
       samples(:, i) = sample_candidate;
       data_misfit(i) = -1 * L_log;
       predicted_data(:, i) = dpre;
       
       sample_current = sample_candidate;
       p_current = p_candidate;
       accept = accept + 1;
       
    else
        
       samples(:, i) = samples(:, i-1);
       data_misfit(i) = data_misfit(i-1);
       predicted_data(:, i) = predicted_data(:, i-1);
       
    end
    
end

disp(['Acceptance ratio: ', num2str(accept / n_sampling)]);

end