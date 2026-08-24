%% Question-3

function Q3()
disp('>>> ENTERED Q3')


%% ================= PARAMETERS =================
K = 4;
Pmax = 10 * ones(K,1);

rng(1);

%% ================= CHANNEL + NOISE =================
G = rand(K,K);
sigma = 0.1 * ones(K,1);

%% ================= BISECTION =================
t_low = 0;
t_high = 100;

tolerance = 1e-3;
max_iter = 50;

best_p = ones(K,1);

for iter = 1:max_iter
    
    t = (t_low + t_high)/2;
    
    cvx_begin gp quiet
        variable p(K)
        
        minimize(1)
        
        subject to
            for i = 1:K
                
                interference = 0;
                for j = 1:K
                    if j ~= i
                        interference = interference + G(i,j)*p(j);
                    end
                end
                
                (interference + sigma(i)^2) <= (G(i,i)/t)*p(i);
            end
            
            p >= 1e-6;     % IMPORTANT (GP requires positivity)
            p <= Pmax;     % FIXED
    cvx_end
    
    if strcmp(cvx_status, 'Solved')
        t_low = t;
        best_p = p;
    else
        t_high = t;
    end
    
    if abs(t_high - t_low) < tolerance
        break;
    end
end

t_opt = t_low;

fprintf('Optimal minimum SINR: %.4f\n', t_opt);

%% ================= SINR =================
gamma = zeros(K,1);

for i = 1:K
    interference = sum(G(i,:).*best_p') - G(i,i)*best_p(i);
    gamma(i) = (G(i,i)*best_p(i)) / (interference + sigma(i)^2);
end

%% ================= OUTPUT =================
fprintf('\nOptimal Power:\n');
disp(best_p)

fprintf('SINR values:\n');
disp(gamma)

fprintf('Min SINR = %.4f\n', min(gamma));
fprintf('Max SINR = %.4f\n', max(gamma));