clear; close; clc;
%% 原始参数


%%  间接参数与补充参数


%% 其余暂定参数
L_S = [-10,10,0;28,-1,0;0,0,-8/3];
tau_1_tilde = 1;
intensity = 0;


%% 时间区间的确定与噪声的生成
dim = 3;
m = 3;
N_koorn = 12;
step = 0.001;
tmax = 50;
tspan = 0:step:tmax;
t = -tau_1_tilde:step:0;
T = 0:step:tmax;
stoch_process = bmotion(tspan);
stoch_process_deri = 1/step*diff(stoch_process);
stoch_process_deri = [stoch_process_deri , stoch_process_deri(end)];
F_ori(3,:)=intensity.*stoch_process;
W(3,1,:) = F_ori(3,:)';
F = noise_2_koorn_noise(N_koorn,dim,F_ori);

%% 哈人的奇妙噪声
noise_num = 3;
level = 2;
index = generate_random_index(level,noise_num,5);
for k = 1:noise_num
    noise_seq(k,:) = bmotion(tspan);
end
out = multi_OU_integral(level,noise_num,noise_seq,tspan,index);
out = trapz(tspan,out)^(-1)*out;
out_deri = 1/step*diff(out);
out_deri = [out_deri , out_deri(end)];
%% 哈姆的周期噪声
periodic_excit = 0.1.*cos(100*pi.*tspan);
periodic_excit_deri = 1/step*diff(periodic_excit);
periodic_excit_deri = [periodic_excit_deri , periodic_excit_deri(end)];
%% 阿米诺斯音频
[music_1, fs_1] = audioread('d.mp3');
[music_2, fs_2] = audioread('e.mp3');
[music_3, fs_3] = audioread('f.mp3');
music_excit = zeros(3,tmax/step+1);
music_excit(1,length(music_excit(1,:))-length(music_1)+1:length(music_excit(1,:))) = music_1';
music_excit(2,1:length(music_2)) = music_2';
music_excit(3,1:length(music_3)) = music_3';
music_excit_deri = 1/step*diff(music_excit,1,2);
music_excit_deri = [music_excit_deri , music_excit_deri(:,end)];
%% 噪声演示
figure(1)
subplot(2,6,1)
plot(tspan,stoch_process);
subplot(2,6,7)
plot(tspan,stoch_process_deri);
subplot(2,6,2)
plot(tspan,out);
subplot(2,6,8)
plot(tspan,out_deri);
subplot(2,6,3)
plot(tspan,periodic_excit);
subplot(2,6,9)
plot(tspan,periodic_excit_deri);
subplot(2,6,4)
plot(tspan,music_excit(1,:));
subplot(2,6,10)
plot(tspan,music_excit_deri(1,:));
subplot(2,6,5)
plot(tspan,music_excit(2,:));
subplot(2,6,11)
plot(tspan,music_excit_deri(2,:));
subplot(2,6,6)
plot(tspan,music_excit(3,:));
subplot(2,6,12)
plot(tspan,music_excit_deri(3,:));
drawnow
%% Koornwinder初始化
koorn_poly_all = zeros(N_koorn,length(t));
for n = 0:N_koorn-1
    koorn_poly_all(n+1,:) = rescaled_koornwinder(tau_1_tilde,n,t);
end

vec_koorn = zeros(dim,N_koorn*dim,2);
for n = 1:N_koorn*dim
    vec_koorn(:,n,1) = vec_koornwinder(dim,n,1);
    vec_koorn(:,n,2) = vec_koornwinder(dim,n,-1);
end



%% 计算
noise_indicator = 4;
for intensity = 100:0.0001:200

    if noise_indicator == 1
        F_ori(3,:)=intensity.*stoch_process;
    else
        if noise_indicator == 2
            F_ori(3,:)=intensity.*out;
        else
            if noise_indicator == 3
                F_ori(3,:)=periodic_excit;
            else
                if noise_indicator == 4
                    F_ori(1,:)=music_excit(1,:);
                    F_ori(2,:)=music_excit(2,:);
                    F_ori(3,:)=music_excit(3,:);
                else
                    error('哈比下，选个噪声啊');
                end
            end
        end
    end
    W(1,1,:) = F_ori(1,:)';
    W(2,1,:) = F_ori(2,:)';
    W(3,1,:) = F_ori(3,:)';
    F = noise_2_koorn_noise(N_koorn,dim,F_ori);

    L=L_S;
    B=zeros(3);
    C=zeros(3);
    GN = generate_gammaN(dim,N_koorn,tau_1_tilde,L,B,C);
    x0_1 = 0.1; x0_2 = 0.1; x0_3 = 0.1;
    x_0=[t*0+x0_1;t*0+x0_2;t*0+x0_3];
    y_0=vec_re_koorn_approx(t,x_0,dim,N_koorn,'assigned_all',koorn_poly_all); %设定初值

    [t_origin,u_origin] = Euler_dde2(@(a0) [x0_1;x0_2;x0_3],tspan,W,tau_1_tilde,@(a1,a2,a3)L_S*a1+B*a2+[0;-a1(1)*a1(3);a1(1)*a1(2)],@(a5,a6) 1);
    [t_koorn,u_koorn] = EulerMaruyama(y_0,T,F,dim*N_koorn,m, @(T,y,F) GN*y+vec_field_2_koorn_vec_field(N_koorn,dim,@(a,b,c,t,p) [0;-a(1)*a(3);a(1)*a(2)],y,T,tau_1_tilde,[],'assigned_all',vec_koorn) ,@(T,y) eye(dim*N_koorn));
    %对一般dde求解：dx=f(x(t),x(t-tau))dt+g(x(t))dW(t)
    u_koorn_2_origin = gk_sol_to_origin(dim,u_koorn);
    

    figure(2)
    for current_dim = 1:dim
        subplot(dim+1,max(N_koorn,dim+1),current_dim)
        plot(t_origin,u_origin(current_dim,:),'k',t_koorn,u_koorn_2_origin(current_dim,:),'r');
        hold on;
        % plot(t_origin, u_origin(current_dim,:), 'kx', 'MarkerIndices', 1:1/step:length(t_origin));
        plot(t_origin, u_origin(current_dim,:), 'k');
        % plot(t_koorn, u_koorn_2_origin(current_dim,:), 'ro', 'MarkerIndices', 1+0.5/step:1/step:length(t_koorn));
        plot(t_koorn, u_koorn_2_origin(current_dim,:), 'r');

        hold off;
        xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel (['$x_{',num2str(current_dim),'}$'],'fontsize',13,'Interpreter','latex');
        grid on
    end
    subplot(dim+1,max(N_koorn,dim+1),dim+1)
    plot3(u_origin(1,:),u_origin(2,:),u_origin(3,:),'k',u_koorn_2_origin(1,:),u_koorn_2_origin(2,:),u_koorn_2_origin(3,:),'r') ;
    xlabel ('$x_1$','fontsize',13,'Interpreter','latex') ; ylabel ('$x_2$','fontsize',13,'Interpreter','latex'); zlabel ('$x_3$','fontsize',13,'Interpreter','latex');
    grid on
    for draw_num = 1:N_koorn
        for current_dim = 1:dim
            subplot(dim+1,max(N_koorn,dim+1),current_dim*max(N_koorn,dim+1)+draw_num)
            plot(t_koorn,u_koorn(current_dim+(draw_num-1)*dim,:),'b')
            xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel (['$y_{',num2str(current_dim+(draw_num-1)*dim),'}$'],'fontsize',13,'Interpreter','latex');
            grid on
        end
    end
    drawnow
end



%% 常用函数
function dX = lorenz(X)
dX = [-10,10,0;28,-1,0;0,0,-8/3]*[X(1);X(2);X(3)] + [0;-X(1)*X(3);X(1)*X(2)];
end


function f = ksi_tilde(tspan,ksi,tau)
f = interp1(tspan,ksi,tau,"linear");
end