clear;close;clc;
tau = 1;
h = 0.001;
t = -tau:h:0;
N_max = 30;
Y = zeros(N_max,length(t));
for n = 0:N_max-1
    Y(n+1,:) = rescaled_koornwinder(tau,n,t);
end
for n = 0:N_max-1
    Y_normalized(n+1,:) = K_norm(n)^(-1)*Y(n+1,:);
end

% for i = 0:N_max-1
%     for j = 0:N_max-1
%         A(i+1,j+1) = K_norm(j)^(-1)*in_pr_koorn(t,Y_normalized(i+1,:),j);
%     end
% end
t_full = -tau:h:h;
t_2 = -tau+h:h:h;
x_full = bmotion(t_full);
x = x_full(1:length(t_full)-1);
x_2 = x_full(2:length(t_full));
for i = 0:N_max-1
    a(i+1) =  K_norm(i)^(-2)*in_pr_koorn(t,x,i);
    a_2(i+1) =  K_norm(i)^(-2)*in_pr_koorn(t,x_2,i);
end

S = zeros(N_max,length(t));
S_2 = zeros(N_max,length(t));
S(1,:) = a(1)*Y(1,:);
S_2(1,:) = a_2(1)*Y(1,:);
for i = 2:N_max
    S(i,:) = S(i-1,:)+a(i)*Y(i,:);
    S_2(i,:) = S_2(i-1,:)+a_2(i)*Y(i,:);
end

for k = 1:N_max
    plot(t_full,x_full);
    hold on;
    plot(t,S(k,:));
    plot(t_2,S_2(k,:));
    hold off;
    pause(0.5);
end


