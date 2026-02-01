function [samples, predicted_data, data_misfit] = LocalMHTransition(dobs, G, C_d, C_p, mu, Par, radius, n_sampling)

% Local Metropolis-Hastings algorithm

% Input: dobs   ------ Observed data
%        G      ------ Kernel matrix
%        C_d    ------ data covariance matrix
%        C_p    ------ Prior model covariance matrix
%        mu     ------ Mean of prior PDF
%        Par      ------ Struct of transition pdf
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
C_p_inv = inv(C_p);

% C_t1_inv = inv(spdiags(ones(M, 1) * Par.sigma_1^2, 0, M, M));
% C_t2_inv = inv(spdiags(ones(M, 1) * Par.sigma_2^2, 0, M, M));

sample_current = mvnrnd(mu, C_p, 1)';
dpre = G * sample_current;

% Compute initial probability
L_log = -0.5 * (dobs - dpre).' * C_d_inv * (dobs - dpre);
P_log = -0.5 * sample_current.' * C_p_inv * sample_current;
% T1_log = -0.5 * (sample_current - ones(M, 1)*Par.mu_1).' * C_t1_inv * (sample_current - ones(M, 1)*Par.mu_1);
% T2_log = -0.5 * (sample_current - ones(M, 1)*Par.mu_2).' * C_t2_inv * (sample_current - ones(M, 1)*Par.mu_2);
T1 = mvnpdf(sample_current, ones(M, 1)*Par.mu_1, eye(M)*Par.sigma_1);
T2 = mvnpdf(sample_current, ones(M, 1)*Par.mu_2, eye(M)*Par.sigma_2);
T_log = log(0.5*T1 + 0.5*T2)

p_current = L_log + P_log + T_log;

% Store the initial values
samples(:, 1) = sample_current;
predicted_data(:, 1) = dpre;
data_misfit(1) = -1 * L_log; 

accept = 1;

for i = 2 : n_sampling
    
    delta_m = normrnd(0, 1, [M ,1]);
    sample_candidate = sample_current + radius * delta_m;
    dpre = G * sample_candidate;
    
%     T1_log = -0.5 * (sample_candidate - ones(M, 1)*Par.mu_1).' * C_t1_inv * (sample_candidate - ones(M, 1)*Par.mu_1);
%     T2_log = -0.5 * (sample_candidate - ones(M, 1)*Par.mu_2).' * C_t2_inv * (sample_candidate - ones(M, 1)*Par.mu_2);
%     T_log = T1_log + T2_log;
    T1 = mvnpdf(sample_candidate, ones(M, 1)*Par.mu_1, eye(M)*Par.sigma_1);
    T2 = mvnpdf(sample_candidate, ones(M, 1)*Par.mu_2, eye(M)*Par.sigma_2);
    T_log = log(0.5*T1 + 0.5*T2);
    
    L_log = -0.5 * (dobs - dpre).' * C_d_inv * (dobs - dpre);
    P_log = -0.5 * sample_candidate.' * C_p_inv * sample_candidate;
    
    p_candidate = L_log + P_log + T_log;
    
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