% load('MEMS_data_20241112.mat')

max_ind = 5;
ratio = sqrt(2);
difference = 1;
start = 6;
ind_difference = linspace(start, start+(max_ind-1)*difference, max_ind);
ind_geo_prog = geometricProgression(start, start*ratio^(max_ind-1), max_ind);
ind_chosen = round(ind_difference);

[koorn_poly_all,vec_koorn] = init_koorn(1,ind_chosen(end),t);

gradientColors = gradient_color_linear([0, 0, 255],[242, 147, 46],max_ind);

func_origin = 20*t+sin(40*1.5*pi*t+pi);
func_origin2 = 1+bmotion(t);
for k = 1:max_ind
    func_koorn_tmp = re_koorn_approx(t,func_origin,ind_chosen(k),'assigned_all',koorn_poly_all);
    func_koorn2_tmp = re_koorn_approx(t,func_origin2,ind_chosen(k),'assigned_all',koorn_poly_all);
    func_reduce(k,:) = koorn_coeff_2_FDE_func(t,func_koorn_tmp,1,ind_chosen(k),'assigned_all',koorn_poly_all);
    func_reduce2(k,:) = koorn_coeff_2_FDE_func(t,func_koorn2_tmp,1,ind_chosen(k),'assigned_all',koorn_poly_all);
end
figure(1)
subplot(1,2,1)
hold on
for k = 1:max_ind
    plot(t,func_reduce(k,:),'color',gradientColors(k, :));
    plot(t(end),func_reduce(k,end),'Marker', '*','color',gradientColors(k, :));
end
plot(t,func_origin,'r');
plot(t(end),func_origin(end),'Marker', '*','color',1/255*[255,0,0]);
axis padded
legend('Reduction Order = 6','Reduction Order = 6','Reduction Order = 7','Reduction Order = 7',...
    'Reduction Order = 8','Reduction Order = 8','Reduction Order = 9','Reduction Order = 9',...
    'Reduction Order = 10','Reduction Order = 10','Original Function','Original Function',...
    'Orientation', 'horizontal', 'NumColumns', 2,'Interpreter','latex');
hold off
zp = BaseZoom();
zp.run;

subplot(1,2,2)
hold on
for k = 1:max_ind
    plot(t,func_reduce2(k,:),'color',gradientColors(k, :));
    plot(t(end),func_reduce2(k,end),'Marker', '*','color',gradientColors(k, :));
end
plot(t,func_origin2,'r');
plot(t(end),func_origin2(end),'Marker', '*','color',1/255*[255,0,0]);
axis padded
legend('Reduction Order = 6','Reduction Order = 6','Reduction Order = 7','Reduction Order = 7',...
    'Reduction Order = 8','Reduction Order = 8','Reduction Order = 9','Reduction Order = 9',...
    'Reduction Order = 10','Reduction Order = 10','Original Function','Original Function',...
    'Orientation', 'horizontal', 'NumColumns', 2,'Interpreter','latex');
hold off
zp = BaseZoom();
zp.run;

error_approx = zeros(4,5);
for k = 1:5
    error_approx(1,k) = max(abs(func_reduce(k,:)-func_origin));
    error_approx(2,k) = abs(1/(t(end)-t(1))*trapz(t,abs(func_reduce(k,:)-func_origin)));
    error_approx(3,k) = abs(1/(t(end)-t(1))*trapz(t,func_reduce(k,:)-func_origin));
    error_approx(4,k) = abs(func_reduce(k,end)-func_origin(end));
end


error_approx2 = zeros(4,5);
for k = 1:5
    error_approx2(1,k) = max(abs(func_reduce2(k,:)-func_origin2));
    error_approx2(2,k) = abs(1/(t(end)-t(1))*trapz(t,abs(func_reduce2(k,:)-func_origin2)));
    error_approx2(3,k) = abs(1/(t(end)-t(1))*trapz(t,func_reduce2(k,:)-func_origin2));
    error_approx2(4,k) = abs(func_reduce2(k,end)-func_origin2(end));
end



function g = geometricProgression(start, ending, num)
    ratio = (ending/start)^(1/(num-1));
    g = start * ratio.^(0:num-1);
end