clear; close; clc;
for sweeping_index = 1:12  % 扫描参数用，用后即可删除
    disp(['扫描参数组：',sprintf('%d', sweeping_index),'/',sprintf('%d', 12)]);
    run('init_MEMS_parameters.m');    
    %% 其余暂定参数
    L_S = [0,1;-1,-ksi];
    tau_1_tilde = 0.05;
    g_1_tilde = 0.0;
    g_2_tilde = 0.0;
    intensity = 0.1;

    %% 扫描参数用，用后即可删除
    switch sweeping_index
        case 1
            tau_1_tilde = 0.05;
            intensity = 0;
        case 2
            tau_1_tilde = 0.1;
            intensity = 0;
        case 3
            tau_1_tilde = 0.2;
            intensity = 0;
        case 4
            tau_1_tilde = 0.05;
            intensity = 0.01;
        case 5
            tau_1_tilde = 0.1;
            intensity = 0.01;
        case 6
            tau_1_tilde = 0.2;
            intensity = 0.01;
        case 7
            tau_1_tilde = 0.05;
            intensity = 0.1;
        case 8
            tau_1_tilde = 0.1;
            intensity = 0.1;
        case 9
            tau_1_tilde = 0.2;
            intensity = 0.1;
        case 10
            tau_1_tilde = 0.05;
            intensity = 0.5;
        case 11
            tau_1_tilde = 0.1;
            intensity = 0.5;
        case 12
            tau_1_tilde = 0.2;
            intensity = 0.5;
    end
    %% 时间区间的确定与噪声的生成
    dim = 2;
    m = 2;
    N_koorn = 4;
    step = 0.001;
    tmax = 100;
    T = 0:step:tmax;
    t = -tau_1_tilde:step:0;
    stoch_process = bmotion(T);
    W = zeros(2,length(T));
    W(2,:)=intensity.*stoch_process;
    W_koorn = noise_2_koorn_noise(N_koorn,dim,W);

    %% Koornwinder初始化
    [koorn_poly_all,vec_koorn] = init_koorn(dim,N_koorn,t);

    %% 计算

    noise_indicator = 1;
    x_0_1_min = -0.2; x_0_1_max = 0.2;
    x_0_2_min = -0.2; x_0_2_max = 0.2;
    h_iter_init_1 = 0.2; h_iter_init_2 = 0.2;


    g_1_tilde_min = -1; g_1_tilde_max = 1;
    g_2_tilde_min = -0.15; g_2_tilde_max = 0.15;
    h_iter_para_1 = 0.1; h_iter_para_2 = 0.02;


    ind_1_max = length(x_0_1_min:h_iter_init_1:x_0_1_max);
    ind_2_max = length(x_0_2_min:h_iter_init_2:x_0_2_max);
    iter_num_all_init = ind_1_max*ind_2_max;

    ind_g1_max = length(g_1_tilde_min:h_iter_para_1:g_1_tilde_max);
    ind_g2_max = length(g_2_tilde_min:h_iter_para_2:g_2_tilde_max);
    iter_num_all_para = ind_g1_max*ind_g2_max;


    % u_origin_all = zeros(dim,length(T),iter_num_all);
    % u_koorn_2_origin_all = zeros(dim,length(T),iter_num_all);
    % u_koorn_all = zeros(dim*N_koorn,length(T),iter_num_all);

    t1_cell = cell(1,iter_num_all_init); u_origin_cell = cell(1,iter_num_all_init); x0_cell = cell(1,iter_num_all_init);
    t2_cell = cell(1,iter_num_all_init); u_koorn_cell = cell(1,iter_num_all_init); x0_koorn_cell = cell(1,iter_num_all_init);
    u_koorn_2_origin_cell = cell(1,iter_num_all_init);

    sparsify_ratio = 1000; sparsify_length = length(1:sparsify_ratio:length(T));

    u_origin_all = zeros(dim,sparsify_length,iter_num_all_init);
    u_koorn_2_origin_all = zeros(dim,sparsify_length,iter_num_all_init);
    u_koorn_all = zeros(dim*N_koorn,sparsify_length,iter_num_all_init);

    g_1_tilde_cell = cell(1,iter_num_all_init);
    g_2_tilde_cell = cell(1,iter_num_all_init);

    pull_in_ind_ori_cell = cell(1,iter_num_all_init);
    pull_in_ind_koorn_cell = cell(1,iter_num_all_init);

    for i = 1:iter_num_all_init
        pull_in_ind_ori_cell{i} = 0;
        pull_in_ind_koorn_cell{i} = 0;
    end

    parfor i = 1:iter_num_all_para
        [ind_1_para,ind_2_para] = recover_ind(i,ind_g1_max,ind_g2_max);
        g_1_tilde_cell{i} = g_1_tilde_min + (ind_1_para - 1) * h_iter_para_1;
        g_2_tilde_cell{i} = g_2_tilde_min + (ind_2_para - 1) * h_iter_para_2;
    end

    pull_in_parameter_space_ori = zeros(ind_g1_max,ind_g2_max);
    pull_in_parameter_space_koorn = zeros(ind_g1_max,ind_g2_max);

    for para_iterated = 1:iter_num_all_para
        parfor i = 1:iter_num_all_init
            [ind_1_init,ind_2_init] = recover_ind(i,ind_1_max,ind_2_max);
            x0_cell{i} = [0.*t+(x_0_1_min + (ind_1_init - 1) * h_iter_init_1); 0.*t+(x_0_2_min + (ind_2_init - 1) * h_iter_init_2)];
            x0_koorn_cell{i} = vec_re_koorn_approx(t,x0_cell{i},dim,N_koorn,'assigned_all',koorn_poly_all);
        end

        [ind_1_para,ind_2_para] = recover_ind(para_iterated,ind_g1_max,ind_g2_max);
        g_1_tilde = g_1_tilde_cell{para_iterated};
        g_2_tilde = g_2_tilde_cell{para_iterated};
        disp(['迭代循环数：',sprintf('%d', para_iterated),'/',sprintf('%d', iter_num_all_para)]);

        time_iterated_max = 6;
        for time_iterated = 1:time_iterated_max
            T = (time_iterated-1)*tmax:step:time_iterated*tmax;
            disp(['时间迭代段：',sprintf('%d', time_iterated),'/',sprintf('%d', time_iterated_max)]);
            parfor_progress(iter_num_all_init); % Initialize
            parfor i = 1:iter_num_all_init
                tic;
                stoch_process = bmotion(T);
                W = zeros(dim,length(T));
                W(2,:)=intensity.*stoch_process;
                W_koorn = noise_2_koorn_noise(N_koorn,dim,W);

                L_S=[0,1;-1,-ksi];
                B = [0,0;g_1_tilde,g_2_tilde];
                C=[0,0;0,0];
                GN = generate_gammaN(dim,N_koorn,tau_1_tilde,L_S,B,C);
                [t1_cell{i},u_origin_cell{i},x0_cell{i},pull_in_ind_ori] = Euler_dde_MEMS_rectified(x0_cell{i},T,W,tau_1_tilde,@(a1,a2,a3)L_S*a2+B*a3+[0;-gamma*a2(1)^3]+gyroscope_excitation_period(E,beta,Omega,rho,a2,a1),@(a5,a6) 1);
                [t2_cell{i},u_koorn_cell{i},x0_koorn_cell{i},pull_in_ind_koorn] = EulerMaruyama_MEMS_rectified(x0_koorn_cell{i},T,W_koorn, @(T,y) GN*y+vec_field_2_koorn_vec_field(N_koorn,dim,@(t,a,b,c,p) (gyroscope_nonlinear(p(1),a)+gyroscope_excitation_period(p(2),p(3),p(4),p(5),a,t)),y,T,tau_1_tilde,[gamma,E,beta,Omega,rho],'assigned_all',vec_koorn) ,@(T,y) eye(dim*N_koorn));
                u_koorn_2_origin_cell{i} = gk_sol_to_origin(dim,u_koorn_cell{i});

                % 记录数据
                pull_in_ind_ori_cell{i} = max(pull_in_ind_ori,pull_in_ind_ori_cell{i});
                pull_in_ind_koorn_cell{i} = max(pull_in_ind_koorn,pull_in_ind_koorn_cell{i});

                parfor_progress; % Count

            end
            parfor_progress(0); % Clean up

            for i = 1:iter_num_all_init
                u_origin_all(:,:,i) = timeseries_sparsify(u_origin_cell{i}, 2, sparsify_ratio);
                u_koorn_2_origin_all(:,:,i) = timeseries_sparsify(u_koorn_2_origin_cell{i}, 2, sparsify_ratio);
                u_koorn_all(:,:,i) = timeseries_sparsify(u_koorn_cell{i}, 2, sparsify_ratio);
            end

            figure(4)
            hold on
            plot((time_iterated-1)*tmax:1000*step:time_iterated*tmax,u_origin_all(:,:,1),'r')
            plot((time_iterated-1)*tmax:1000*step:time_iterated*tmax,u_koorn_2_origin_all(:,:,1),'b')
            drawnow

        end

        figure(4)
        clf
        for i = 1:iter_num_all_init
            pull_in_ind_ori_all(i) = pull_in_ind_ori_cell{i};
            pull_in_ind_ori_cell{i} = 0;
            pull_in_ind_koorn_all(i) = pull_in_ind_koorn_cell{i};
            pull_in_ind_koorn_cell{i} = 0;
        end
        pull_in_parameter_space_ori(ind_1_para,ind_2_para) = 1/iter_num_all_init*sum(sum(pull_in_ind_ori_all));
        pull_in_parameter_space_koorn(ind_1_para,ind_2_para) = 1/iter_num_all_init*sum(sum(pull_in_ind_koorn_all));

        %作图
        figure(5)
        clf
        subplot(1,3,1)
        imagesc(pull_in_parameter_space_ori)
        % title('Original system')
        xlabel('$\tilde{g_2}$','Interpreter','latex');
        ylabel('$\tilde{g_1}$','Interpreter','latex');
        xticks(1:ind_g2_max/5:ind_g2_max);
        yticks(1:ind_g1_max/10:ind_g1_max);
        xticklabels(arrayfun(@(x) sprintf('%.2f', (x-1)*ind_g2_max/5*h_iter_para_2 + g_2_tilde_min), 1:ind_g2_max, 'UniformOutput', false));
        yticklabels(arrayfun(@(y) sprintf('%.2f', (y-1)*ind_g1_max/10*h_iter_para_1 + g_1_tilde_min), 1:ind_g1_max, 'UniformOutput', false));


        subplot(1,3,2)
        imagesc(pull_in_parameter_space_koorn)
        % title('GK reduced system')
        title('Pull-in ratio under position and velocity feedback control, delay $\tau = 0.1$','Interpreter','latex')
        xlabel('$\tilde{g_2}$','Interpreter','latex');
        ylabel('$\tilde{g_1}$','Interpreter','latex');
        xticks(1:ind_g2_max/5:ind_g2_max);
        yticks(1:ind_g1_max/10:ind_g1_max);
        xticklabels(arrayfun(@(x) sprintf('%.2f', (x-1)*ind_g2_max/5*h_iter_para_2 + g_2_tilde_min), 1:ind_g2_max, 'UniformOutput', false));
        yticklabels(arrayfun(@(y) sprintf('%.2f', (y-1)*ind_g1_max/10*h_iter_para_1 + g_1_tilde_min), 1:ind_g1_max, 'UniformOutput', false));

        subplot(1,3,3)
        imagesc(abs(pull_in_parameter_space_ori-pull_in_parameter_space_koorn))
        % title('Difference of original and reduced system')
        xlabel('$\tilde{g_2}$','Interpreter','latex');
        ylabel('$\tilde{g_1}$','Interpreter','latex');
        xticks(1:ind_g2_max/5:ind_g2_max);
        yticks(1:ind_g1_max/10:ind_g1_max);
        xticklabels(arrayfun(@(x) sprintf('%.2f', (x-1)*ind_g2_max/5*h_iter_para_2 + g_2_tilde_min), 1:ind_g2_max, 'UniformOutput', false));
        yticklabels(arrayfun(@(y) sprintf('%.2f', (y-1)*ind_g1_max/10*h_iter_para_1 + g_1_tilde_min), 1:ind_g1_max, 'UniformOutput', false));




    end





    % 文件存储
    % for i = 1:iter_num_all
    %     u_origin_all(:,:,i) = u_origin_all_cell{i};
    %     u_koorn_2_origin_all(:,:,i) = u_koorn_2_origin_all_cell{i};
    %     u_koorn_all(:,:,i) =  u_koorn_all_cell{i};
    % end
    % currentTime = datestr(now, 'yyyymmddHHMMSS');
    % filenamePrefix = 'MEMS_data';
    % filename = strcat('E:\',filenamePrefix, '_', currentTime,'.mat');
    % save(filename,"u_origin_all","u_koorn_2_origin_all","u_koorn_all");

currentTime = datestr(now, 'yyyymmddHHMMSS');
filenamePrefix = 'MEMS_data';
filename = strcat('E:\',filenamePrefix,num2str(sweeping_index), '_', currentTime,'.mat');
save(filename,"pull_in_parameter_space_ori","pull_in_parameter_space_koorn");
clear; close; clc;
end

%% 常用函数
function dX = gyroscope_linear(ksi,X)
dX = [0,1;-1,-ksi]*X;
end

function dX = gyroscope_linear_delay(g_1_tilde,g_2_tilde,X)
dX = [0,0;g_1_tilde,g_2_tilde]*X;
end

function dX = gyroscope_nonlinear(gamma,X)
dX = [0;-gamma*X(1)^3];
end

function dX = gyroscope_excitation_period(E,beta,Omega,rho,X,tau)
dX = [0;E*beta*cos(Omega*tau)+E*rho*(1+beta*cos(Omega*tau))^2/(1-X(1))^2-E*rho*(1-beta*cos(Omega*tau))^2/(1+X(1))^2];
end

function dX = gyroscope_excitation_stoch(tspan,ksi,X,tau)
dX = [0;ksi_tilde(tspan,ksi,tau)];
end

function f = ksi_tilde(tspan,ksi,tau)
f = interp1(tspan,ksi,tau,"linear");
end

function [ind_1,ind_2] = recover_ind(num,ind_1_max,ind_2_max)
ind_2 = rem(num,ind_2_max);
if round(ind_2) == 0
    ind_2 = ind_2_max;
end
ind_1 = round((num-ind_2)/ind_2_max) + 1;
end