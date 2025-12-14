%% ========= CONSTANTS =========
G = 6.67430e-11;        % Gravitational constant [m^3/kg/s^2]
c = 2.99792458e8;
hbar = 1.0545718e-34;
m_ev_inv = 1/(c*hbar);
kg_ev = 5.61e35 ; % converting kg in ev

%% ========= Sun Radius in ev^-1 =========
R_sun = 6.957e8 * m_ev_inv;  
M_sun = 1.989e30 * kg_ev;       % Solar mass [ev] 
G_n = G / (hbar * c^3 * kg_ev);   % G in natural units [ev^-2] 

%% ========= UV cutoff =========
Lambda_1 = 1/(1.6*R_sun);

%% ========= SPECIFIED MASSES =========
log_mFP_list = [ -40 -30 -20 -10 0 1];
mFP_list = 10.^log_mFP_list;   % masses in eV
Nm = length(mFP_list);

%% ========= Vainshtein Radius =========
Rv = (2 * G_n * M_sun ./ (mFP_list.^2)).^(1/3);  % element-wise

%% ========= α AND b GRIDS =========
alpha_list = logspace(-6, 1, 80);
b_array    = logspace(-3 ,40, 120);

Na = length(alpha_list);
Nb = length(b_array);

%% ========= STORAGE =========
gamma_class_mat = zeros(Nm, Na, Nb);
gamma_eik_mat   = zeros(Nm, Na, Nb);

%% ========= COMPUTATION =========
for i = 1:Nm
    mFP = mFP_list(i);
    for j = 1:Na
        alpha = alpha_list(j);
        for k = 1:Nb
            b = b_array(k);

            gamma_class_mat(i,j,k) = gamma_classical(alpha, mFP, b);
            gamma_eik_mat(i,j,k)   = gamma_eikonal(Lambda_1, alpha, mFP, b);
        end
    end
end

%% ========= PLOTTING =========
figure;
for i = 1:Nm

    rel_diff = squeeze( abs( (gamma_class_mat(i,:,:)-gamma_eik_mat(i,:,:)) ./ ...
                             gamma_class_mat(i,:,:) ) );

    subplot(2,3,i)
    imagesc(log10(b_array), log10(alpha_list), log10(rel_diff));
    set(gca,'YDir','normal')

    xlabel('$\log_{10}(b)\; [\mathrm{eV^{-1}}]$','Interpreter','latex')
    ylabel('$\log_{10}(\alpha)$','Interpreter','latex')

    colormap turbo
    colorbar
    caxis([-10 0])

    % ===== Draw Vainshtein Radius =====
    hold on
    xline(log10(Rv(i)), 'w--', 'LineWidth', 2);
    hold off

    title(['m_{FP} = 10^{' num2str(log_mFP_list(i)) '} eV'])
end

%% ========= FUNCTIONS =========

function gamma = gamma_classical(alpha, m_FP, b)
    num = 3+ 2* alpha^2 * exp(-m_FP * b);
    den = 3 + 4 * alpha^2 * exp(-m_FP * b);
    gamma = num / den;
end

function gamma = gamma_eikonal(Lambda, alpha, m_FP, b)
    prefactor = 1; 
    eps = 1e-7 * Lambda;

    y_g = integral(@(q) besselj(0, b*q) ./ q, ...
                   eps, Lambda, 'ArrayValued', true, 'RelTol', 1e-10);

    y_m = 4 * alpha^4 * prefactor * ...
          integral(@(q) (besselj(0, b*q).* q) ./ (q.^2 + m_FP^2), ...
                   eps, Lambda, 'ArrayValued', true, 'RelTol', 1e-10);

    gamma =  1+2*(y_m / y_g);
end
